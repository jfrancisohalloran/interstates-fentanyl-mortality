"""Validation of arrival dates against state series (section 28). Descriptive.

Series; each unit's arrival is its first year with any fentanyl report or death, and its first
year with at least 3:
  PA  State Police fentanyl seizures, by county, 2013 on (data/raw/pa_psp_seizures/, 61_pull_pa_psp.py)
  VA  DFS illicit-synthetic-opioid submissions, by court district, 2010 on (data/raw/va_dfs/,
      62_pull_virginia.py). The reports map districts only as rate classes, so a district has a
      first year with any submission (class above 0, legible readings only) but no "at least 3".
  VA  OCME fentanyl deaths, by locality of injury, 2007 on (data/raw/va_ocme/, 62_pull_virginia.py);
      full years only, Bedford City merged into Bedford County as in WONDER
  FL  Medical Examiners Commission fentanyl deaths, cause or present, by ME district
      (data/raw/fl_me_reports/, 63_pull_florida_me.py)
A unit is left-censored when its first year is its first year of data.
Compared with (1) the state's section 14 arrival year (arrival_dqs.csv, arr_share1) and
(2) section 26's mortality onset: the first year at or after the state's arrival in which the
county's synthetic-opioid death rate, suppressed cells at 1, reaches 10 per 100,000. A
multi-county unit's onset is the first year any member county reaches it. Onset without the
"at or after arrival" condition is a labelled sensitivity.
Statistics, over units with both dates: Spearman correlation, median gap (series minus
comparison) and share within one year; units missing either date are counted. statewide_first is
the first year the state total reaches 1 or 3 (Virginia DFS: the printed statewide fentanyl
submissions, latest edition).
Also: Pennsylvania first detection and mortality onset by DHE-route presence (section 22).
Writes out/validation_arrival.csv, out/validation_statewide.csv and out/validation_dhe_pa.csv
(statistics only) and data/validation_units.csv (unit dates, not for sharing, since onset comes from
WONDER).
Usage (repo root):  python -I code/64_arrival_validation.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

R = Path(__file__).resolve().parents[1]
RAW, OUT = R / "data" / "raw", R / "out"
ST = {"FL": 12, "PA": 42, "VA": 51}
arr = pd.read_csv(OUT / "arrival_dqs.csv").set_index("state").arr_share1
study = pd.read_csv(OUT / "county_base.csv", usecols=["fips"]).fips

# section 26 onset by county (58_mech_models.R: rate_lo, threshold 10)
def wonder(file, yrs):
    w = pd.read_csv(R / "data" / file, sep="\t", dtype=str)
    w = w[w.population != "Missing"].astype({"fips": int, "year": int})
    w = w[w.year.isin(yrs) & w.fips.isin(study) & (w.fips // 1000).isin(ST.values())]
    pop = pd.to_numeric(w.population, errors="coerce")   # "Not Available" -> NaN, dropped by pop > 0
    d = pd.to_numeric(w.deaths, errors="coerce").where(w.deaths != "Suppressed", 1)
    return w.assign(pop=pop, rate_lo=d / pop * 1e5)[["fips", "year", "pop", "rate_lo"]]
w = pd.concat([wonder("wonder_mcd_synth_t404.tsv", range(2010, 2018)),
               wonder("wonder_sr_synth_2018_2024.tsv", range(2018, 2025))])
w = w[w["pop"] > 0]
w["arrival"] = (w.fips // 1000).map({v: arr[k] for k, v in ST.items()})
hit = w[w.rate_lo >= 10]
cty = pd.DataFrame({"onset": hit[hit.year >= hit.arrival].groupby("fips").year.min(),
                    "onset_any": hit.groupby("fips").year.min()}).reindex(sorted(w.fips.unique()))
cty["pop2013"] = w[w.year == 2013].set_index("fips")["pop"]

def first_years(df, unit, value):
    g = df.groupby([unit, "year"])[value].sum().reset_index()
    return pd.DataFrame({"first_any": g[g[value] >= 1].groupby(unit).year.min(),
                         "first_3": g[g[value] >= 3].groupby(unit).year.min()}).reindex(sorted(df[unit].unique()))

def county_units(u, start):
    return u.join(cty[["onset", "onset_any"]]).assign(members=u.index.astype(str), start=start)

def unit_onset(xw, unit, fips):   # first year any member county reaches onset
    m = xw[[unit, fips]].drop_duplicates().merge(cty[["onset", "onset_any"]], left_on=fips, right_index=True, how="left")
    return m.groupby(unit).agg(onset=("onset", "min"), onset_any=("onset_any", "min"),
                               members=(fips, lambda s: " ".join(str(int(v)) for v in sorted(s))))

def pa():
    p = pd.read_csv(RAW / "pa_psp_seizures" / "pa_psp_first_fentanyl.csv", dtype={"county_fips": str})
    u = p.assign(fips=p.county_fips.astype(int)).set_index("fips")[["first_year_any", "first_year_3"]]
    q = pd.read_csv(RAW / "pa_psp_seizures" / "pa_psp_county_quarter.csv", dtype={"county_fips": str})
    q = q[(q.drug == "Fentanyl") & q.county_fips.notna()]
    return "PA", county_units(u.set_axis(["first_any", "first_3"], axis=1), q.year.min()), q.groupby("year").incidents.sum()

def va_dfs():
    d = pd.read_csv(RAW / "va_dfs" / "va_dfs_fentanyl_district_year.csv", dtype={"court_district": str})
    d = d[(d.drug == "illicit_synthetic_opioids") & d.confidence.isin(["ok", "low"])]
    x = pd.read_csv(RAW / "va_dfs" / "va_court_district_localities.csv", dtype={"court_district": str})
    u = first_years(d, "court_district", "any_submissions").assign(first_3=np.nan)
    u = u.join(unit_onset(x, "court_district", "fips"), how="left").assign(start=d.groupby("court_district").year.min())
    s = pd.read_csv(RAW / "va_dfs" / "va_dfs_statewide_year.csv")
    s = s[s.substance == "fentanyl"].sort_values("source_edition").groupby("year").submissions.last()
    return "VA", u, s

def va_ocme():
    o = pd.read_csv(RAW / "va_ocme" / "va_ocme_fentanyl_locality_year.csv")
    o = o[o.period == "full year"]
    c = o[o.fips.notna()].assign(fips=lambda x: x.fips.astype(int).replace({51515: 51019}))
    return "VA", county_units(first_years(c, "fips", "fentanyl_deaths"), o.year.min()), o.groupby("year").fentanyl_deaths.sum()

def fl():   # annual reports; Osceola was District 9 through 2015 and District 25 after, so 25 is kept in 9
    f = pd.read_csv(RAW / "fl_me_reports" / "fl_me_fentanyl_district_year.csv", dtype={"me_district": str})
    f = f[f.edition_type == "annual"].rename(columns={"data_year": "year"}).replace({"me_district": {"25": "9"}})
    f["fentanyl"] = f.fentanyl_cause + f.fentanyl_present
    x = pd.read_csv(RAW / "fl_me_reports" / "fl_me_district_counties.csv", dtype={"me_district": str}).replace({"me_district": {"25": "9"}})
    u = first_years(f, "me_district", "fentanyl").join(unit_onset(x, "me_district", "county_fips"), how="left")
    s = pd.read_csv(RAW / "fl_me_reports" / "fl_me_fentanyl_statewide.csv")
    s = s[(s.edition_type == "annual") & (s.version == "current") & (s.drug == "fentanyl")].groupby("data_year").summary_total.first()
    return "FL", u.assign(start=f.year.min()), s.rename_axis("year")

U = {}
for name, load in {"PA State Police seizures (county)": pa, "VA DFS submissions (court district)": va_dfs,
                   "VA OCME deaths (locality)": va_ocme, "FL ME deaths, cause or present (district)": fl}.items():
    try:
        U[name] = load()
    except FileNotFoundError as e:
        print("SKIPPED", name, "- missing", Path(e.filename).name)

rows, units, tots = [], [], []
for name, (st, u, tot) in U.items():
    units.append(u.reset_index(names="unit").assign(series=name))
    tots.append(tot.rename("total").reset_index().assign(series=name, state=st))
    for thr in ("first_any", "first_3"):
        s = u[thr]
        if s.isna().all():
            continue   # Virginia DFS rate maps: no counts, so no "at least 3"
        base = dict(series=name, state=st, threshold="any" if thr == "first_any" else "3 or more", units=len(u),
                    series_dated=int(s.notna().sum()), left_censored=int((s == u.start).sum()), series_start=int(u.start.min()),
                    statewide_first=tot[tot >= (1 if thr == "first_any" else 3)].index.min(), state_arrival=int(arr[st]))
        g = s.dropna() - arr[st]
        rows.append(base | dict(against="state arrival (section 14)", n_both=len(g), spearman=np.nan,
                                median_gap=g.median(), mean_gap=g.mean(), share_within1=(g.abs() <= 1).mean()))
        for c, lab in (("onset", "mortality onset (section 26)"), ("onset_any", "mortality onset, no arrival condition")):
            b = u[[thr, c]].dropna(); g = b[thr] - b[c]
            ok = len(b) > 2 and b[thr].nunique() > 1 and b[c].nunique() > 1
            rho = stats.spearmanr(b[thr], b[c]) if ok else None
            rows.append(base | dict(against=lab, n_both=len(b), onset_missing=int(u[c].isna().sum()),
                                    spearman=rho.statistic if ok else np.nan, spearman_p=rho.pvalue if ok else np.nan,
                                    median_gap=g.median(), mean_gap=g.mean(), share_within1=(g.abs() <= 1).mean()))
res = pd.DataFrame(rows)
res.to_csv(OUT / "validation_arrival.csv", index=False)
pd.concat(tots).to_csv(OUT / "validation_statewide.csv", index=False)
pd.concat(units).to_csv(R / "data" / "validation_units.csv", index=False)

# Pennsylvania first detection by DHE-route presence; mortality onset as the comparison
pa_u = U["PA State Police seizures (county)"][1].join(cty["pop2013"]).join(
    pd.read_csv(OUT / "dhe_corridors.csv", usecols=["fips", "presence"]).set_index("fips"))
pa_u["dhe"] = (pa_u.presence == "dhe").astype(int)
ex = []
for c in ("first_any", "first_3", "onset", "onset_any"):
    z = pa_u[[c, "dhe", "pop2013"]].dropna()
    X = np.column_stack([np.ones(len(z)), z.dhe, np.log(z.pop2013)])
    b, *_ = np.linalg.lstsq(X, z[c].to_numpy(float), rcond=None)
    e = z[c].to_numpy(float) - X @ b
    XtXi = np.linalg.inv(X.T @ X)
    V = XtXi @ (X.T * e**2) @ X @ XtXi * len(z) / (len(z) - X.shape[1])   # HC1
    ex.append(dict(outcome=c, n_dhe=int(z.dhe.sum()), n_other=int((1 - z.dhe).sum()),
                   undated_dhe=int(pa_u.loc[pa_u.dhe == 1, c].isna().sum()), undated_other=int(pa_u.loc[pa_u.dhe == 0, c].isna().sum()),
                   median_dhe=z.loc[z.dhe == 1, c].median(), median_other=z.loc[z.dhe == 0, c].median(),
                   mean_diff=z.loc[z.dhe == 1, c].mean() - z.loc[z.dhe == 0, c].mean(),
                   mannwhitney_p=stats.mannwhitneyu(z.loc[z.dhe == 1, c], z.loc[z.dhe == 0, c]).pvalue,
                   adj_diff=b[1], adj_se=np.sqrt(V[1, 1]), adj_note="OLS on DHE presence + log 2013 population, HC1"))
ex = pd.DataFrame(ex)
ex.to_csv(OUT / "validation_dhe_pa.csv", index=False)

pd.set_option("display.width", 250, "display.max_columns", 30)
print("state arrival (section 14):", {k: int(arr[k]) for k in ST})
print("counties reaching onset:", {k: int(cty.loc[cty.index // 1000 == v, "onset"].notna().sum()) for k, v in ST.items()})
for t in tots:
    print(t.series.iloc[0], "statewide:", dict(zip(t.year.astype(int), t.total.round().astype(int))))
print(res.round(3).to_string(index=False))
print("\nPennsylvania by DHE-route presence:\n", ex.round(3).to_string(index=False))
