"""The mail-order analogue signature (SCOPING_theory_tests.md, after test 4). Chinese vendors sold fentanyl analogues
(furanyl-, acryl-, cyclopropyl-, methoxyacetyl-, butyryl- and valerylfentanyl, carfentanil, U-47700 and others) by mail
until the U.S. scheduled the whole class (February 2018) and China followed (May 2019); Mexican trafficking moved fentanyl
itself. If mail-order supply seeded the early market, analogue cases should (a) sit away from the interstates (mail goes
anywhere; trafficked fentanyl follows the corridors) and (b) come early in each place's own wave, not only in the
2016-2017 calendar window when they were for sale. If analogues instead moved through the same local distribution as
fentanyl, neither holds.

Cases: every fentanyl-class case (cause of death or drugs naming fentanyl, an analogue or U-47700) in 2015-2018 in the
record-level sources whose waves fall in the analogue window: medical examiner deaths in Cook, Allegheny, Cuyahoga and
Milwaukee counties and San Diego (by residence ZIP; Allegheny by incident ZIP, as its current file has no residence ZIP;
Milwaukee by death ZIP) and Connecticut (by residence town), and
Indiana State Police lab cases (by offense county; Marion County, with its own lab, left out). Places, interstate density
(dens_z, SD units within the source), population and distance from the centre: data/unsup/places.csv (96_unsup_panels.py).
A case is a "novel analogue" case when it names one of the mail-era analogues above. Acetylfentanyl and
para-fluorofentanyl are left out of the flag (both turn up in trafficked fentanyl, as a by-product from 2015 on and as a
cut from 2020); a variant adds acetylfentanyl. Marion County's deaths name acetylfentanyl only, and Pima, Sacramento and
Santa Clara took off after the window; Florida's district counts add 4-ANPP, a marker of fentanyl synthesis, to analogues.
All are left out.

Model, per source: a logit of the flag on the place's interstate density, log population and local maturity (log of 1 +
the place's fentanyl-class cases in earlier months, counted from 2012), with source-quarter effects (calendar time;
quarters without a novel case dropped), cluster-robust by place. Mail-order seeding: interstate < 0, maturity < 0.
Variant: distance from the centre (log, SD units within the source; ZIP and town sources) in place of interstate density.
Pooled by inverse variance. p by permutation: interstate density (or distance) shuffled across places within each source,
and flags shuffled among cases within each source-quarter (NPERM each, pooled statistic refitted).

State level: NFLIS Table 3 (public data, 2014-2018): novel-analogue reports out of fentanyl-class reports (fentanyl and
its analogues; precursors left out) by state and year; binomial GLM with year effects on the state's interstate density
(population-weighted mean of frame.csv's interstate, SD units across states), log population and event time (years since
the state's half-year arrival date), cluster-robust by state; also with census-region x year effects. p for interstate
density by shuffling it across states.
Writes out/halfyear/analogue_signature.csv (estimates), analogue_share_by_year.csv (shares by source and year) and
data/unsup/analogue_cases.csv (the case flags, without records' other fields).
Mode slopes, for interpretation: each source's Poisson slopes on interstate density of novel-analogue cases and of the
other fentanyl-class cases per resident, 2015-2018 (log population held; places with no cases count as zero), their
difference from the stacked model (cluster-robust by place), pooled; and Indiana's logit with lab effects added (the
state police lab that worked the case: labs may differ in what they identify). Writes out/halfyear/analogue_slopes.csv.
Also each state's first year (2014-2022) with novel analogues at 5% or more of its fentanyl-class reports (and at least
5 reports), against its arrival year, and the year its novel share peaked: out/halfyear/analogue_state_timing.csv.
Usage (repo root):  python -I code/124_analogue_signature.py [NPERM]
                    python -I code/124_analogue_signature.py slopes
"""
import io
import sys
import zipfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
RAW, UN, OUT = ROOT / "data" / "raw", ROOT / "data" / "unsup", ROOT / "out" / "halfyear"
NOVEL = (r"furan[yi]l|acr[yi]l ?-?fentan|cyclopropyl|methoxyacet|butyr[yi]l|butyr ?-?fentan|fibf|valeryl|carfent|ocfent|methyl ?-?fentan"
         r"|u-?\s?47700|fentan\w* analog|analog\w* of fentan")
ACETYL = r"(?<!methoxy)(?<!methoxy-)acetyl ?-?fentan"
FCLASS = r"fentan|u-?\s?47700"
REGIONS = {"Northeast": [9, 23, 25, 33, 44, 50, 34, 36, 42], "Midwest": [17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46],
           "South": [10, 11, 12, 13, 24, 37, 45, 51, 54, 1, 21, 28, 47, 5, 22, 40, 48], "West": [4, 8, 16, 30, 32, 35, 49, 56, 2, 6, 15, 41, 53]}
r = lambda f, **k: pd.read_csv(f, dtype=str, keep_default_na=False, encoding_errors="replace", **k)
num = lambda s: pd.to_numeric(s, errors="coerce")
z5 = lambda s: num(s.astype(str).str.extract(r"(\d{5})")[0]).astype("Int64").astype(str).str.zfill(5)
ym = lambda y, m: num(y).astype("Int64").astype(str) + "-" + num(m).astype("Int64").astype(str).str.zfill(2)


def flags(src, place, month, text, extra_fclass=None):
    t = text.str.lower()
    f = t.str.contains(FCLASS) if extra_fclass is None else t.str.contains(FCLASS) | extra_fclass
    return pd.DataFrame({"source": src, "place": place, "month": month, "fclass": f,
                         "novel": t.str.contains(NOVEL), "acetyl": t.str.contains(ACETYL)})


def ct_towns(ct):
    """93_me_panel.py's matching: residence town by name, else by the residence point; residents only."""
    towns = gpd.read_file(f"zip://{RAW / 'geo_me' / 'tl_2020_09_cousub.zip'}").rename(columns={"GEOID": "place"}).to_crs("EPSG:5070")
    name2town = {n.upper(): p for n, p in zip(towns.NAME, towns.place)}
    city = ct["Residence City"].str.upper().str.strip().where(ct["Residence State"].str.upper().isin(["CT", ""]), "")
    place = city.map(name2town)
    pt = ct["ResidenceCityGeo"].str.extract(r"\(\s*(-?[\d.]+)\s*,\s*(-?[\d.]+)\s*\)").astype(float)
    need = place.isna() & (city != "") & pt[0].notna()
    geo = gpd.GeoDataFrame(geometry=gpd.points_from_xy(pt.loc[need, 1], pt.loc[need, 0]), index=pt.index[need], crs="EPSG:4326").to_crs("EPSG:5070")
    hit = gpd.sjoin(geo, towns[["place", "geometry"]], how="left", predicate="within")
    place.loc[hit.index] = hit.place.groupby(level=0).first()
    return place


def cases():
    out = []
    ck = r(RAW / "me_cook" / "cook_me_opioid_cases.csv")
    out.append(flags("Cook", ck.residence_zip.str.strip().str[:5], ck.death_date.str[:7],
                     ck[["primarycause", "primarycause_linea", "primarycause_lineb", "primarycause_linec", "secondarycause"]].agg(" ".join, axis=1)))
    al = r(RAW / "me_allegheny" / "allegheny_fatal_accidental_overdoses.csv")
    out.append(flags("Allegheny", z5(al.incident_zip), al.death_date_and_time.str[:7], al[[f"combined_od{i}" for i in range(1, 11)]].agg(" ".join, axis=1)))
    cu = r(RAW / "me_cuyahoga" / "cuyahoga_drug_deaths_stripped.csv")
    out.append(flags("Cuyahoga", z5(cu.zip), ym(cu.death_date_year, cu.death_date_month), cu.cause_of_death + " " + cu.cod_othdrugname_all))
    mw = r(RAW / "me_milwaukee" / "milwaukee_deaths_stripped.csv")
    out.append(flags("Milwaukee", z5(mw.deathzip), ym(mw.death_year, mw.death_month_num), mw.causea + " " + mw.causeb + " " + mw.causeother,
                     num(mw.fentanyl).fillna(0) > 0))
    sd = r(RAW / "me_sandiego" / "sandiego_me_drug_deaths.csv")
    out.append(flags("SanDiego", z5(sd.res_zip).where(sd.res_zip.str.strip() != ""), sd.death_date.str[:7], sd.cod_string + " " + sd.contributing_conditions))
    ct = r(RAW / "me_ct" / "ct_accidental_drug_deaths_2012_2024.csv")
    out.append(flags("CT", ct_towns(ct), pd.to_datetime(ct.Date, format="%m/%d/%Y", errors="coerce").dt.strftime("%Y-%m"),
                     ct["Cause of Death"] + " " + ct["Other Significant Conditions "] + " " + ct.get("Other", ""),
                     (ct.Fentanyl == "Y") | (ct["Fentanyl Analogue"] == "Y")))
    il = r(RAW / "in_isp_lab" / "drug_submissions_to_indiana_state_police_laboratories.csv")
    il = il[(il.STATE == "IN") & num(il.COUNTY_FIPS).notna() & (il.COUNTY_FIPS != "97")]
    il = il.assign(t=pd.to_datetime(il.SUBMIT_DATE, format="%m/%d/%Y"), d=il.DRUG.str.lower())
    cs = il.groupby("LAB_NUMBER_HASHED").agg(cf=("COUNTY_FIPS", "first"), t=("t", "min"), d=("d", " | ".join), lab=("LAB_WORKED_HASHED", "first"))
    out.append(flags("INlab", (18000 + num(cs.cf).astype(int)).astype(str), cs.t.dt.strftime("%Y-%m"), cs.d).assign(lab=cs.lab.to_numpy()))
    c = pd.concat(out, ignore_index=True).dropna(subset=["place", "month"])
    c = c[c.month.str.match(r"^\d{4}-\d{2}$") & (c.month >= "2012-01") & c.fclass]
    P = pd.read_csv(UN / "places.csv", dtype={"place": str})
    c = c.merge(P[["source", "place", "dens_z", "pop", "dist_km"]], on=["source", "place"])
    c = c.sort_values(["source", "place", "month"]).reset_index(drop=True)
    first = c.groupby(["source", "place", "month"]).cumcount()   # cases earlier in the same month don't count
    c["prior"] = c.groupby(["source", "place"]).cumcount() - first
    c["quarter"] = c.month.str[:4] + "Q" + ((c.month.str[5:7].astype(int) - 1) // 3 + 1).astype(str)
    return c


def fit(d, flag, expo):
    """Logit of the flag on the exposure, log population and maturity, quarter effects; cluster-robust by place."""
    try:
        return fit1(d, flag, expo)
    except (np.linalg.LinAlgError, ValueError):
        return dict(b_expo=np.nan, se_expo=np.nan, b_mat=np.nan, se_mat=np.nan, cases=len(d), flagged=int(d[flag].sum()), places=int(d.place.nunique()))


def fit1(d, flag, expo, fe=("quarter",)):
    d = d[d.groupby("quarter")[flag].transform("any")]
    q = pd.concat([pd.get_dummies(d[f], prefix=f, drop_first=True, dtype=float) for f in fe], axis=1)
    X = np.column_stack([np.ones(len(d)), d[expo], np.log(d["pop"]), np.log1p(d.prior), q.to_numpy()])
    g = pd.factorize(d.place)[0]
    m = sm.Logit(d[flag].astype(float).to_numpy(), X).fit(disp=0, maxiter=200, cov_type="cluster", cov_kwds={"groups": g})
    return dict(b_expo=m.params[1], se_expo=m.bse[1], b_mat=m.params[3], se_mat=m.bse[3], cases=len(d), flagged=int(d[flag].sum()),
                places=int(d.place.nunique()))


def pooled(rows):
    x = pd.DataFrame(rows); out = {}
    x = x[np.isfinite(x.se_expo) & np.isfinite(x.se_mat)]
    for k in ("expo", "mat"):
        w = 1 / x[f"se_{k}"] ** 2; out[f"b_{k}"] = (w * x[f"b_{k}"]).sum() / w.sum(); out[f"se_{k}"] = 1 / np.sqrt(w.sum())
    return out


def place_level(c, srcs, flag, expo, nperm, rng):
    real, rows = {}, []
    for s in srcs:
        d = c[c.source == s]
        real[s] = fit(d, flag, expo); rows.append(dict(source=s, flag=flag, exposure=expo, **real[s]))
    pr = pooled(list(real.values()))
    perm_e, perm_m = [], []
    for _ in range(nperm):   # exposure shuffled across places within source
        fx = []
        for s in srcs:
            d = c[c.source == s]; pl = d.place.unique()
            m = dict(zip(pl, rng.permutation(d.drop_duplicates("place").set_index("place").loc[pl, expo].to_numpy())))
            fx.append(fit(d.assign(**{expo: d.place.map(m)}), flag, expo))
        perm_e.append(pooled(fx)["b_expo"])
    for _ in range(nperm):   # flags shuffled among cases within source-quarter
        fx = [fit(c[c.source == s].assign(**{flag: c[c.source == s].groupby("quarter")[flag].transform(lambda v: rng.permutation(v.to_numpy()))}),
                  flag, expo) for s in srcs]
        perm_m.append(pooled(fx))
    pe, pm = np.array(perm_e), pd.DataFrame(perm_m)
    rows.append(dict(source="pooled", flag=flag, exposure=expo, **pr, cases=sum(v["cases"] for v in real.values()),
                     flagged=sum(v["flagged"] for v in real.values()), places=sum(v["places"] for v in real.values()),
                     p_expo_lower_shuffle_places=(1 + np.sum(pe <= pr["b_expo"])) / (1 + nperm),
                     p_expo_lower_shuffle_flags=(1 + np.sum(pm.b_expo <= pr["b_expo"])) / (1 + nperm),
                     p_mat_lower_shuffle_flags=(1 + np.sum(pm.b_mat <= pr["b_mat"])) / (1 + nperm)))
    return rows


def table3(years=range(2014, 2019)):
    """NFLIS Table 3 rows (state, drug, reports), parsed as in 114_test1_measures.py."""
    rows = []
    for y in years:
        z = zipfile.ZipFile(RAW / "nflis_public" / f"nflis_{y}_public_data.zip")
        name = next((n for n in z.namelist() if n.lower().endswith(("table3.csv", "table3.xlsx"))), None)
        if name.endswith(".csv"):
            grid = pd.read_csv(io.StringIO(z.read(name).decode("latin-1")), header=None, dtype=str, keep_default_na=False,
                               on_bad_lines="skip", names=range(40), engine="python")
        else:
            grid = pd.read_excel(io.BytesIO(z.read(name)), header=None, dtype=str).fillna("")
        head = None
        for _, row in grid.iterrows():
            v = [str(x).strip() for x in row.tolist()]
            if v[0].lower() in ("drug", "substance", "state"):
                head = v; continue
            if head is None or not v[0] or v[0].lower().startswith(("table", "counts", "note", "source", "*")):
                continue
            for st, x in zip(head[1:], v[1:]):
                if st and st.lower() not in ("total", "nan") and x not in ("", "nan"):
                    n = pd.to_numeric(x.replace(",", ""), errors="coerce")
                    if np.isfinite(n):
                        rows.append(dict(year=y, state=st, drug=v[0], n=n))
    d = pd.DataFrame(rows).drop_duplicates(["year", "state", "drug"])
    dl = d.drug.str.lower()
    d["kind"] = np.select([dl.str.strip() == "fentanyl", dl.str.contains("anpp|npp|precursor|despropionyl|norfentanyl|anilino"), dl.str.contains(NOVEL), dl.str.contains(ACETYL)],
                          ["fentanyl", "precursor", "novel", "acetyl"], "other analogue")
    return d


def state_level(nperm, rng):
    d = table3()
    s = d[d.kind != "precursor"].pivot_table(index=["state", "year"], columns="kind", values="n", aggfunc="sum").fillna(0).reset_index()
    s["total"] = s[["fentanyl", "novel", "acetyl", "other analogue"]].sum(1)
    cen = pd.read_csv(RAW / "cenpop2010.txt", dtype={"STATEFP": str, "COUNTYFP": str}, encoding="latin-1")
    s["st"] = s.state.str.strip().map(dict(zip(cen.STNAME, cen.STATEFP.astype(int))))
    fr = pd.read_csv(ROOT / "data" / "swan_mech" / "frame.csv", usecols=["fips", "st", "interstate"]).drop_duplicates("fips")
    pop = cen.assign(fips=(cen.STATEFP + cen.COUNTYFP).astype(int)).set_index("fips").POPULATION
    fr["pop"] = fr.fips.map(pop)
    sv = fr.dropna().groupby("st").apply(lambda g: pd.Series({"inter": np.average(g.interstate, weights=g["pop"]), "pop": g["pop"].sum()}), include_groups=False)
    sv["inter_z"] = (sv.inter - sv.inter.mean()) / sv.inter.std()
    A = pd.read_csv(ROOT / "data" / "swan_mech" / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist
    s = s[s.st.isin(sv.index) & (s.total > 0)].merge(sv, left_on="st", right_index=True)
    s["event"] = s.year + .5 - s.st.map(A)
    s["region"] = s.st.map({f: k for k, fs in REGIONS.items() for f in fs})
    rows = []
    for name, fe in (("year effects", s.year.astype(str)), ("region x year effects", s.region.astype(str) + "_" + s.year.astype(str))):
        D = pd.get_dummies(fe, drop_first=True, dtype=float)
        X = np.column_stack([np.ones(len(s)), s.inter_z, np.log(s["pop"]), s.event, D.to_numpy()])
        Y = np.column_stack([s.novel, s.total - s.novel])
        m = sm.GLM(Y, X, family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(s.st)[0]})
        pe = []
        for _ in range(nperm):
            mp = dict(zip(sv.index, rng.permutation(sv.inter_z.to_numpy())))
            Xp = X.copy(); Xp[:, 1] = s.st.map(mp).to_numpy()
            pe.append(sm.GLM(Y, Xp, family=sm.families.Binomial()).fit().params[1])
        rows.append(dict(source="NFLIS states", flag="novel", exposure=f"state interstate density; {name}", b_expo=m.params[1], se_expo=m.bse[1],
                         b_mat=m.params[3], se_mat=m.bse[3], cases=int(s.total.sum()), flagged=int(s.novel.sum()), places=int(s.st.nunique()),
                         p_expo_lower_shuffle_places=(1 + np.sum(np.array(pe) <= m.params[1])) / (1 + nperm)))
    share = s.groupby("year")[["novel", "acetyl", "other analogue", "fentanyl", "total"]].sum()
    return rows, share


def slopes():
    w = cases(); w = w[w.month.between("2015-01", "2018-12")]
    P = pd.read_csv(UN / "places.csv", dtype={"place": str})
    rows = []
    for s, g in w.groupby("source"):
        p = P[(P.source == s) & (P["pop"] > 0)].set_index("place")
        n = g.groupby("place").agg(novel=("novel", "sum"), all=("novel", "size")).reindex(p.index, fill_value=0)
        n["other"] = n["all"] - n.novel
        lp, dz = np.log(p["pop"].to_numpy()), p.dens_z.to_numpy()
        res = {}
        for k in ("novel", "other"):
            m = sm.GLM(n[k].to_numpy(), np.column_stack([np.ones(len(p)), dz, lp]), family=sm.families.Poisson(), offset=lp).fit(cov_type="HC1")
            res[k] = (m.params[1], m.bse[1])
        t = np.r_[np.ones(len(p)), np.zeros(len(p))]; D, L = np.r_[dz, dz], np.r_[lp, lp]
        m = sm.GLM(np.r_[n.novel, n.other], np.column_stack([np.ones(len(t)), t, D, t * D, L, t * L]), family=sm.families.Poisson(),
                   offset=L).fit(cov_type="cluster", cov_kwds={"groups": np.r_[np.arange(len(p)), np.arange(len(p))]})
        rows.append(dict(source=s, places=len(p), novel=int(n.novel.sum()), other=int(n.other.sum()), b_novel=res["novel"][0],
                         se_novel=res["novel"][1], b_other=res["other"][0], se_other=res["other"][1], b_diff=m.params[3], se_diff=m.bse[3]))
    r = pd.DataFrame(rows); pool = dict(source="pooled", places=r.places.sum(), novel=r.novel.sum(), other=r.other.sum())
    for k in ("novel", "other", "diff"):
        wt = 1 / r[f"se_{k}"] ** 2; pool[f"b_{k}"] = (wt * r[f"b_{k}"]).sum() / wt.sum(); pool[f"se_{k}"] = 1 / np.sqrt(wt.sum())
    rows = [pd.DataFrame([pool])]
    for name, fe in (("INlab case logit, quarter effects", ("quarter",)), ("INlab case logit, quarter and lab effects", ("quarter", "lab"))):
        f = fit1(w[w.source == "INlab"], "novel", "dens_z", fe)
        rows.append(pd.DataFrame([dict(source=name, places=f["places"], novel=f["flagged"], other=f["cases"] - f["flagged"],
                                       b_diff=f["b_expo"], se_diff=f["se_expo"])]))
    return pd.concat([r] + rows, ignore_index=True)


def state_timing():
    d = table3(range(2014, 2023))
    s = d[d.kind != "precursor"].pivot_table(index=["state", "year"], columns="kind", values="n", aggfunc="sum").fillna(0).reset_index()
    s["total"] = s[["fentanyl", "novel", "acetyl", "other analogue"]].sum(1); s["share"] = s.novel / s.total
    cen = pd.read_csv(RAW / "cenpop2010.txt", dtype={"STATEFP": str, "COUNTYFP": str}, encoding="latin-1")
    s["st"] = s.state.str.strip().map(dict(zip(cen.STNAME, cen.STATEFP.astype(int))))
    A = pd.read_csv(ROOT / "data" / "swan_mech" / "arrival_halfyear.csv").set_index("st_fips")[["state", "arr_p1_persist"]]
    t = A.assign(arrival_year=np.floor(A.arr_p1_persist).astype(int),
                 first_novel_5pct=s[(s.share >= .05) & (s.novel >= 5)].groupby("st").year.min(),
                 peak_novel_share_year=s[s.year <= 2019].loc[lambda x: x.groupby("st").share.idxmax()].set_index("st").year)
    t["order"] = np.select([t.first_novel_5pct.isna(), t.first_novel_5pct < t.arrival_year, t.first_novel_5pct == t.arrival_year],
                           ["never", "analogues before arrival year", "same year"], "analogues after arrival year")
    return t.reset_index()


if __name__ == "__main__" and sys.argv[1:2] == ["slopes"]:
    r = slopes()
    r.to_csv(OUT / "analogue_slopes.csv", index=False)
    print(r.round(3).to_string(index=False))
    t = state_timing()
    t.to_csv(OUT / "analogue_state_timing.csv", index=False)
    print(t.order.value_counts().to_string()); print(pd.crosstab(t.arrival_year, t.order).to_string())
    print("peak year of the novel share:", t.peak_novel_share_year.value_counts().sort_index().to_dict())
    sys.exit()

if __name__ == "__main__":
    nperm = int(sys.argv[1]) if len(sys.argv) > 1 else 999
    rng = np.random.default_rng(20261105)
    c = cases()
    c[["source", "place", "month", "novel", "acetyl", "prior"]].to_csv(UN / "analogue_cases.csv", index=False)
    yr = c.assign(year=c.month.str[:4].astype(int)).query("2014 <= year <= 2019")
    sh = yr.groupby(["source", "year"]).agg(cases=("novel", "size"), novel=("novel", "sum"), acetyl=("acetyl", "sum")).reset_index()
    sh["novel_share"] = sh.novel / sh.cases
    w = c[c.month.between("2015-01", "2018-12")].copy()
    w["far"] = np.log1p(w.dist_km); w["far"] = w.groupby("source").far.transform(lambda v: (v - v.mean()) / v.std())
    w["any_analogue"] = w.novel | w.acetyl
    SRC = ["Cook", "Allegheny", "Cuyahoga", "Milwaukee", "SanDiego", "CT", "INlab"]
    rows = place_level(w, SRC, "novel", "dens_z", nperm, rng)
    rows += place_level(w, [s for s in SRC if s != "INlab"], "novel", "far", nperm, rng)
    rows += place_level(w, SRC, "any_analogue", "dens_z", nperm, rng)
    st_rows, st_share = state_level(nperm, rng)
    res = pd.DataFrame(rows + st_rows)
    for k in ("expo", "mat"):
        res[f"z_{k}"] = res[f"b_{k}"] / res[f"se_{k}"]; res[f"or_{k}"] = np.exp(res[f"b_{k}"])
    res.to_csv(OUT / "analogue_signature.csv", index=False)
    sh = pd.concat([sh, st_share.reset_index().assign(source="NFLIS states", cases=lambda d: d.total, novel_share=lambda d: d.novel / d.total)
                    [["source", "year", "cases", "novel", "acetyl", "novel_share"]]], ignore_index=True)
    sh.to_csv(OUT / "analogue_share_by_year.csv", index=False)
    pd.set_option("display.width", 250)
    print(sh.pivot(index="source", columns="year", values="novel_share").round(3).to_string())
    print(res.drop(columns=[c for c in res.columns if c.startswith("se_")]).round(3).to_string(index=False))
