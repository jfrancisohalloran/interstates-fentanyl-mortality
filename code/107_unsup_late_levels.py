"""Section 35: deeper, beyond earlier drug deaths, place by place. Within each source, a Poisson regression of each place's
fentanyl deaths in 2021-2023, when every place is on the plateau, on its interstate density (SD units within the source),
controlling for log population and for its log rate of drug deaths without fentanyl before the arrival date (the
before-measures of 105_unsup_baseline.py; Virginia's are WONDER's 2010-2013 overdose deaths, suppressed years at 5).
Exposure: population x 3 years; robust SEs. Indiana's labs: a binomial regression of each county's fentanyl cases in
2018-2020 out of its cases, controlling for its heroin share of cases before 2015. Each model is also fitted without the
prior-deaths control, and with more controls: for counties, Table 1's (frame.csv's economic distress, log opioid prescribing,
night lights, urbanicity and population density); for towns and ZIP areas, log distance from the centre (or from the nearest
big town); and, for counties, the same plus the placebo road (other limited-access highways, 122_county_roads.py). Pooled by
inverse variance: counties and towns across a state (TN, VA, CT), and ZIP areas within a county (Cook, San Diego, Milwaukee).
Writes out/halfyear/unsup_late_levels.csv.
Usage (repo root):  python -I code/107_unsup_late_levels.py
With LEVELS_ORDERS=1 set, a fifth control set, "more", enters the
remaining controls without prior deaths, so the reduction from no controls can be read with prior deaths entered first or last;
the output is out/halfyear/unsup_late_levels_orders.csv.
With INDEX_2010=<index_2010.csv> set, economic distress comes from the 2008-2012 index instead of 2000's (code/201's check),
and the output is out/halfyear/unsup_late_levels_index2010.csv.
With PLAN_1947=<cencounts.csv> set (code/263's national test repeated without suppression), the
exposure is the 1947 interstate plan (out/plan1947.csv's plan47, standardised within the source) in place of today's density,
for the county sources only, and a further control set adds log 1950 population and growth since 1950 to "prior+more"; the
output is out/halfyear/unsup_late_levels_plan1947.csv.
With COUNTY_RACE=<county_race_2010.csv> set (code/280), only the six states with counties are fitted, and a further control
set adds the 2010 shares of Black and of Hispanic residents to "prior+more"; the output is out/halfyear/unsup_late_levels_race.csv.
"""
import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]


def mod(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "code" / file)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


ss = mod("ss", "103_unsup_shift_scale.py")
bl = mod("bl", "105_unsup_baseline.py")
wo = pd.read_csv(ROOT / "data" / "wonder_ucd_od_county_year.tsv", sep="\t", dtype=str)
wo = wo[wo.fips.str.startswith("51") & wo.year.astype(int).between(2010, 2013)]
wo = wo.assign(place=wo.fips.astype(int).replace({51515: 51019}).astype(str),
               d=pd.to_numeric(wo.deaths, errors="coerce").fillna(5), y=wo.year.astype(int))
bl.before["VA"] = wo.groupby(["place", "y"]).d.sum().rename_axis(["place", "year"])
FR = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "frame.csv", usecols=["fips", "econ_distress", "rx_log", "ntl", "urban", "density"])
FR = FR.drop_duplicates("fips").assign(place=lambda d: d.fips.astype(str)).set_index("place").drop(columns="fips")
IDX = os.environ.get("INDEX_2010")
ORDERS = os.environ.get("LEVELS_ORDERS") == "1"
LATE = [int(y) for y in os.environ.get("LATE_YEARS", "2021,2022,2023").split(",")]   # LATE_YEARS=2021,2022: a check without 2023
if IDX:   # distress measured in 2008-2012 (code/201)
    ix = pd.read_csv(IDX, dtype={"fips": str}).assign(place=lambda d: d.fips.astype(int).astype(str)).set_index("place").index_2010
    FR["econ_distress"] = ix.reindex(FR.index)
    print(f"distress from {IDX}: {FR.econ_distress.notna().sum()} of {len(FR)} counties")
HW = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "county_roads.csv").assign(place=lambda d: d.fips.astype(str)).set_index("place").highway
SETS = {"counties and towns across a state": ["TN", "VA", "CT", "WI", "KY", "MN", "MD"], "ZIP areas within a county": ["Cook", "SanDiego", "Milwaukee"]}

PLAN = os.environ.get("PLAN_1947")
RACE = os.environ.get("COUNTY_RACE")
if RACE:
    RC = pd.read_csv(RACE).assign(place=lambda d: d.fips.astype(int).astype(str)).set_index("place")[["black", "hispanic"]]
    SETS = {"counties across a state": ["TN", "VA", "WI", "KY", "MN", "MD"]}
if PLAN:
    PL = pd.read_csv(ROOT / "out" / "plan1947.csv").assign(place=lambda d: d.fips.astype(str)).set_index("place").plan47
    cc = pd.read_csv(PLAN, dtype={"fips": str})
    cc = cc[~cc.fips.str.endswith("000") & ~cc.fips.str.contains(r"\.")]
    P50 = pd.to_numeric(cc.set_index(cc.fips.astype(int).astype(str)).pop1950, errors="coerce")
    SETS = {"counties across a state": ["TN", "VA", "WI", "KY", "MN", "MD"]}

sh = ss.load_real(ss.shells(2023))
rows = []
for s in (["TN", "VA", "WI", "KY", "MN", "MD"] if PLAN or RACE else ["TN", "VA", "WI", "KY", "MN", "MD", "CT", "Cook", "SanDiego", "Milwaukee", "INlab"]):
    z = sh[s]; p = z["p"].reset_index(drop=True); yr = np.floor(z["t"]).astype(int)
    if PLAN:   # the 1947 plan in place of today's density; places without a plan value or a 1950 count are dropped
        keep = (p.place.map(PL).notna() & p.place.map(P50).gt(0)).to_numpy()
        z = {**z, "Y": z["Y"][keep], "E": z["E"][keep]}; p = p[keep].reset_index(drop=True)
        v = p.place.map(PL).to_numpy(float); p["dens_z"] = (v - v.mean()) / v.std()
        # log 1950 population. Growth since 1950 is log population less this, so with both in the model it is held constant too; as a third column
        # it would make the matrix singular and the errors inexact
        g50 = np.log(p.place.map(P50).to_numpy(float))
    late = np.isin(yr, [2018, 2019, 2020] if s == "INlab" else LATE)
    pre = [y for y in range(2005, 2024) if y + 1 <= p.arrival.iloc[0]]
    b = bl.before[s].unstack().reindex(index=p.place, columns=pre)
    if s == "INlab":
        n = bl.lab_cases.unstack().reindex(index=p.place, columns=pre).fillna(0).sum(1).to_numpy()
        prior = np.log((b.fillna(0).sum(1).to_numpy() + .5) / (n - b.fillna(0).sum(1).to_numpy() + .5))   # logit heroin share
        y, tot = z["Y"][:, late].sum(1), z["E"][:, late].sum(1)
    else:
        yrs = b.notna().any().sum()   # the years with data
        prior = np.log1p(b.fillna(0).sum(1).to_numpy() / (p["pop"].to_numpy() / 1e5 * max(yrs, 1)))
        y, off = z["Y"][:, late].sum(1), np.log(z["E"][:, late].sum(1))
    more = (FR.reindex(p.place).to_numpy(float) if s in ("TN", "VA", "WI", "KY", "MN", "MD", "INlab") else np.log1p(p.dist_km.to_numpy(float))[:, None])
    county = s in ("TN", "VA", "WI", "KY", "MN", "MD", "INlab")
    hw = p.place.map(HW).fillna(HW.min()).to_numpy(float) if county else None   # placebo: other limited-access highways
    for ctl in ("prior", "none", "prior+more") + (("prior+more+highway",) if county else ()) + (("more",) if ORDERS else ()) + (("prior+more+1950",) if PLAN else ()) + (("prior+more+race",) if RACE else ()):
        X = np.column_stack([np.ones(len(p)), p.dens_z, np.log(p["pop"])] + ([prior] if ctl not in ("none", "more") else [])
                            + ([more] if ctl.startswith("prior+more") or ctl == "more" else []) + ([hw] if ctl.endswith("highway") else [])
                            + ([g50] if ctl.endswith("1950") else []) + ([RC.reindex(p.place).to_numpy(float)] if ctl.endswith("race") else []))
        if s == "INlab":
            ok = tot > 0
            m = sm.GLM(np.column_stack([y, tot - y])[ok], X[ok], family=sm.families.Binomial()).fit(cov_type="HC0")
        else:
            m = sm.GLM(y, X, family=sm.families.Poisson(), offset=off).fit(cov_type="HC0")
        rows.append(dict(source=s, controls=ctl, b=m.params[1], se=m.bse[1], b_prior=m.params[3] if ctl not in ("none", "more") else np.nan,
                         b_highway=m.params[-1] if ctl.endswith("highway") else np.nan, se_highway=m.bse[-1] if ctl.endswith("highway") else np.nan,
                         n=int(m.nobs), r_density_prior=np.corrcoef(p.dens_z, prior)[0, 1]))
r = pd.DataFrame(rows)
for name, srcs in SETS.items():
    for ctl in ("prior", "none", "prior+more", "prior+more+highway") + (("more",) if ORDERS else ()) + (("prior+more+1950",) if PLAN else ()) + (("prior+more+race",) if RACE else ()):
        x = r[r.source.isin(srcs) & (r.controls == ctl)]
        if x.empty:
            continue
        w = 1 / x.se ** 2
        row = dict(source=f"pooled: {name}", controls=ctl, b=(w * x.b).sum() / w.sum(), se=1 / np.sqrt(w.sum()), n=int(x.n.sum()))
        if ctl.endswith("highway"):
            wh = 1 / x.se_highway ** 2
            row.update(b_highway=(wh * x.b_highway).sum() / wh.sum(), se_highway=1 / np.sqrt(wh.sum()))
        rows.append(row)
r = pd.DataFrame(rows).assign(z=lambda d: d.b / d.se, ratio_per_sd=lambda d: np.exp(d.b))
r.to_csv(ROOT / "out" / "halfyear" / ("unsup_late_levels_plan1947.csv" if PLAN else "unsup_late_levels_race.csv" if RACE else "unsup_late_levels_orders.csv" if ORDERS else "unsup_late_levels_index2010.csv" if IDX else "unsup_late_levels.csv" if LATE == [2021, 2022, 2023]
                                         else f"unsup_late_levels_{LATE[0]}_{LATE[-1]}.csv"), index=False)
print(r.round(3).to_string(index=False))
