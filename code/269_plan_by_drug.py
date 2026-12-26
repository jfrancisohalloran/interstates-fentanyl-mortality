"""Which drugs carry the routes' extra? In the states whose county series name the drug, 2021-2023 deaths involving each drug,
on the 1947 plan with code/267's controls (log population, log prior drug deaths without fentanyl, Table 1's controls, log
1950 population and growth since 1950), Poisson with robust SEs, pooled by inverse variance across states: methamphetamine or
psychostimulants: Tennessee (psychostimulants), Kentucky (methamphetamine, residence), Maryland (methamphetamine, to 2023);
cocaine: Tennessee, Maryland; heroin: Tennessee, Maryland, Wisconsin; fentanyl: the same five states as code/267, for
reference. Counts are of deaths involving the drug, so they overlap: most methamphetamine deaths in these years also involve
fentanyl.
Predictions: if the routes carried the new synthetic supply of these years, the plan is above zero for
fentanyl and methamphetamine and near zero for heroin and cocaine, the older supplies; if the routes' counties are more
vulnerable to any drug, all four are about equal.
Usage (repo root):  python -I code/269_plan_by_drug.py data/pop1950/cencounts.csv
Writes out/halfyear/plan_by_drug.csv.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "state_od"


def mod(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "code" / file)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


ss = mod("ss", "103_unsup_shift_scale.py")
bl = mod("bl", "105_unsup_baseline.py")
num = lambda s: pd.to_numeric(s, errors="coerce")
# per state: {drug: Series indexed (place, year)}
S = {}
tn = pd.read_excel(RAW / "tn" / "FatalOD-Downloadable-Data.xlsx", sheet_name="Fatal_Data_2013_2024")
tn = tn[(tn["Geography Type"] == "County") & tn.Demographics.isna() & (tn["Value Type"] == "Count")]
c = pd.read_csv(ROOT / "data" / "raw" / "cenpop2010.txt", dtype={"STATEFP": str, "COUNTYFP": str}, encoding="latin-1")
c = c[c.STATEFP == "47"]; nm = dict(zip(c.COUNAME.str.upper().str.replace(r"[^A-Z]", "", regex=True), (c.STATEFP + c.COUNTYFP).astype(int).astype(str)))
tn = tn.assign(place=tn.Geography.str.upper().str.replace(r"[^A-Z]", "", regex=True).map(nm), v=num(tn.Value))
w = tn.pivot_table(index=["place", "Year"], columns="Indicator", values="v", aggfunc="sum").rename_axis(index=["place", "year"])
col = lambda key: [k for k in w.columns if k.startswith(key)][0]
S["TN"] = {"methamphetamine": w[col("Drug Overdose Deaths Involving Psychostimulants")], "cocaine": w[col("Drug Overdose Deaths Involving Cocaine")],
           "heroin": w[col("Drug Overdose Deaths Involving Heroin")], "fentanyl": w[col("Drug Overdose Deaths Involving Fentanyl")]}
ky = pd.read_csv(RAW / "ky" / "ky_county_year.csv", dtype={"fips": str}).assign(v=lambda d: (d.lo + d.hi) / 2)
ky = ky[ky.place_basis == "residence"].assign(place=lambda d: d.fips.astype(int).astype(str))
ky = ky.pivot_table(index=["place", "year"], columns="measure", values="v", aggfunc="sum")
S["KY"] = {"methamphetamine": ky["methamphetamine"], "fentanyl": ky["fentanyl"]}
md = pd.read_csv(RAW / "md" / "md_place_year.csv", dtype={"fips": str})
md = md[md.fips.notna()].assign(place=lambda d: d.fips.astype(int).astype(str)).pivot_table(index=["place", "year"], columns="measure", values="lo", aggfunc="sum")
S["MD"] = {k: md[k] for k in ("methamphetamine", "cocaine", "heroin", "fentanyl")}
wi = pd.read_csv(RAW / "wi" / "wi_county_year.csv", dtype={"fips": str}).assign(v=lambda d: (d.lo + d.hi) / 2, place=lambda d: d.fips.astype(int).astype(str))
wi = wi.pivot_table(index=["place", "year"], columns="measure", values="v", aggfunc="sum")
S["WI"] = {"heroin": wi["heroin"]}

FR = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "frame.csv", usecols=["fips", "econ_distress", "rx_log", "ntl", "urban", "density"])
FR = FR.drop_duplicates("fips").assign(place=lambda d: d.fips.astype(str)).set_index("place").drop(columns="fips")
PL = pd.read_csv(ROOT / "out" / "plan1947.csv").assign(place=lambda d: d.fips.astype(str)).set_index("place").plan47
cc = pd.read_csv(sys.argv[1], dtype={"fips": str})
cc = cc[~cc.fips.str.endswith("000") & ~cc.fips.str.contains(r"\.")]
P50 = pd.to_numeric(cc.set_index(cc.fips.astype(int).astype(str)).pop1950, errors="coerce")
LATE = [2021, 2022, 2023]
sh = ss.load_real(ss.shells(2023))
rows = []
for s, drugs in S.items():
    z = sh[s]; p = z["p"].reset_index(drop=True)
    keep = (p.place.map(PL).notna() & p.place.map(P50).gt(0)).to_numpy()
    E = z["E"][keep]; t = np.floor(z["t"]).astype(int); p = p[keep].reset_index(drop=True)
    v = p.place.map(PL).to_numpy(float); plan = (v - v.mean()) / v.std()
    l50 = np.log(p.place.map(P50).to_numpy(float))   # growth since 1950 is log population less this, so with both in the model it is held constant too
    nf = bl.before[s].unstack()
    pre = [y for y in range(2005, 2024) if y + 1 <= p.arrival.iloc[0]]
    b = nf.reindex(index=p.place, columns=pre); yrs = b.notna().any().sum()
    prior = np.log1p(b.fillna(0).sum(axis=1).to_numpy() / (p["pop"].to_numpy() / 1e5 * max(yrs, 1)))
    off = np.log(E[:, np.isin(t, LATE)].sum(1))
    X = np.column_stack([np.ones(len(p)), plan, np.log(p["pop"]), prior, FR.reindex(p.place).to_numpy(float), l50])
    for drug, ser in drugs.items():
        u = ser.unstack()
        have = [y for y in LATE if y in u.columns]
        if len(have) < 3:
            print(s, drug, "has", have); continue
        y = u.reindex(index=p.place, columns=LATE)
        ok = np.isfinite(X).all(1) & y.notna().all(axis=1).to_numpy()
        yy = y.fillna(0).sum(axis=1).to_numpy()
        m = sm.GLM(yy[ok], X[ok], family=sm.families.Poisson(), offset=off[ok]).fit(cov_type="HC0")
        rows.append(dict(source=s, drug=drug, b=m.params[1], se=m.bse[1], n=int(m.nobs), deaths=int(round(yy[ok].sum()))))
r = pd.DataFrame(rows)
for drug in r.drug.unique():
    x = r[r.drug == drug]; w_ = 1 / x.se ** 2
    rows.append(dict(source="pooled: " + "+".join(x.source), drug=drug, b=(w_ * x.b).sum() / w_.sum(), se=1 / np.sqrt(w_.sum()), n=int(x.n.sum()), deaths=int(x.deaths.sum())))
r = pd.DataFrame(rows).assign(z=lambda d: d.b / d.se)
r.to_csv(ROOT / "out" / "halfyear" / "plan_by_drug.csv", index=False)
print(r.round(3).to_string(index=False))
