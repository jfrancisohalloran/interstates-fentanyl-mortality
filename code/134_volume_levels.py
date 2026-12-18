"""Checks 3 and 4 in the unsuppressed late levels (as in 107_unsup_late_levels.py), for the six states with county counts (TN,
VA, WI, KY, MN, MD). Check 3: within each state, a Poisson regression of a county's fentanyl deaths in 2021-2023 on
interstate density and a truck measure (county_volume.csv's tv, ta, f3, in SD units within the state), log population, and no
controls, prior drug deaths, or prior deaths plus Table 1's controls; HC1 SEs; pooled by inverse variance. Flow per
interstate km (fl) among counties with an interstate, in one model with state effects. Check 4: one model with state effects
among counties with no interstate, on closeness to an interstate (near, SD units across all such counties), in 2016-17,
2018-20 and 2021-23, controlling for size and urbanicity, then prior deaths, then the rest. Beside it, the on-network
gradient among counties with an interstate, and steps: any interstate and the nearer half of the rest, against the farther
half.
Writes out/halfyear/volume_levels.csv. There is no placebo outcome in these counts: the prescription-without-fentanyl placebo runs only on WONDER (132).
Usage (repo root):  python code/134_volume_levels.py
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]


def mod(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "code" / file)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


ss = mod("ss", "103_unsup_shift_scale.py"); bl = mod("bl", "105_unsup_baseline.py")
wo = pd.read_csv(ROOT / "data" / "wonder_ucd_od_county_year.tsv", sep="\t", dtype=str)
wo = wo[wo.fips.str.startswith("51") & wo.year.astype(int).between(2010, 2013)]
wo = wo.assign(place=wo.fips.astype(int).replace({51515: 51019}).astype(str), d=pd.to_numeric(wo.deaths, errors="coerce").fillna(5), y=wo.year.astype(int))
bl.before["VA"] = wo.groupby(["place", "y"]).d.sum().rename_axis(["place", "year"])
FR = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "frame.csv", usecols=["fips", "econ_distress", "rx_log", "ntl", "urban", "density"]).drop_duplicates("fips").assign(place=lambda d: d.fips.astype(str)).set_index("place").drop(columns="fips")
VOL = pd.read_csv(ROOT / "out" / "county_volume.csv").assign(place=lambda d: d.fips.astype(str)).set_index("place")
med = VOL.near[VOL.present == 0].median()
sh = ss.load_real(ss.shells(2023))
zs = lambda v: (v - np.nanmean(v)) / np.nanstd(v)
rows, pool = [], []
WIN = {"2016-17": [2016, 2017], "2018-20": [2018, 2019, 2020], "2021-23": [2021, 2022, 2023]}
for s in ["TN", "VA", "WI", "KY", "MN", "MD"]:
    z = sh[s]; p = z["p"].reset_index(drop=True); yr = np.floor(z["t"]).astype(int)
    pre = [y for y in range(2005, 2024) if y + 1 <= p.arrival.iloc[0]]
    b = bl.before[s].unstack().reindex(index=p.place, columns=pre); yrs = b.notna().any().sum()
    prior = np.log1p(b.fillna(0).sum(1).to_numpy() / (p["pop"].to_numpy() / 1e5 * max(yrs, 1)))
    more = FR.reindex(p.place).to_numpy(float); v = VOL.reindex(p.place)
    late = np.isin(yr, WIN["2021-23"]); y, off = z["Y"][:, late].sum(1), np.log(z["E"][:, late].sum(1))
    for m in ("tv", "ta", "f3"):
        vz = zs(v[m].to_numpy(float))
        for ctl in ("none", "prior", "all"):
            X = np.column_stack([np.ones(len(p)), p.dens_z, vz, np.log(p["pop"])] + ([prior] if ctl != "none" else []) + ([more] if ctl == "all" else []))
            f = sm.GLM(y, X, family=sm.families.Poisson(), offset=off).fit(cov_type="HC1")
            rows.append(dict(check=3, source=s, spec=m, controls=ctl, b_interstate=f.params[1], se_interstate=f.bse[1], b=f.params[2], se=f.bse[2], n=len(p)))
    for w, ys in WIN.items():
        k = np.isin(yr, ys)
        if not k.any():
            continue
        pool.append(pd.DataFrame({"source": s, "window": w, "place": p.place, "y": z["Y"][:, k].sum(1), "off": np.log(z["E"][:, k].sum(1)), "lpop": np.log(p["pop"].to_numpy(float)), "prior": prior, "dens_z": p.dens_z,
                                  "present": v.present.to_numpy(), "near": v.near.to_numpy(), "fl": v.fl.to_numpy()}).join(pd.DataFrame(more, columns=FR.columns)))
r = pd.DataFrame(rows); add = []
for (m, ctl), x in r.groupby(["spec", "controls"]):
    w, wi = 1 / x.se ** 2, 1 / x.se_interstate ** 2
    add.append(dict(check=3, source="pooled", spec=m, controls=ctl, b_interstate=(wi * x.b_interstate).sum() / wi.sum(), se_interstate=1 / np.sqrt(wi.sum()), b=(w * x.b).sum() / w.sum(), se=1 / np.sqrt(w.sum()), n=int(x.n.sum())))
P = pd.concat(pool, ignore_index=True)


def one(d, terms, ctl, tag, window):
    C = {"size": ["lpop"], "size+urban": ["lpop", "urban"], "prior": ["lpop", "urban", "prior"], "all": ["lpop", "prior", "urban", "econ_distress", "rx_log", "ntl", "density"]}[ctl]
    X = pd.concat([d[terms + C], pd.get_dummies(d.source, drop_first=True).astype(float)], axis=1).astype(float); X.insert(0, "const", 1.)
    f = sm.GLM(d.y, X, family=sm.families.Poisson(), offset=d.off).fit(cov_type="HC1")
    return [dict(check=4 if tag != "flow" else 3, source="six states", spec=tag, window=window, controls=ctl, term=t, b=f.params[t], se=f.bse[t], n=len(d)) for t in terms]


more_rows = []
for w in WIN:
    d = P[P.window == w].copy(); d["near"] = d.near; d["nearhalf"] = ((d.present == 0) & (d.near > med)).astype(float); d["on"] = (d.present == 1).astype(float)
    for ctl in ("size+urban", "prior", "all"):
        more_rows += one(d[d.present == 0], ["near"], ctl, "off_network", w)
        more_rows += one(d[d.present == 1], ["dens_z"], ctl, "on_network", w)
        more_rows += one(d, ["on", "nearhalf"], ctl, "steps", w)
    if w == "2021-23":
        for ctl in ("size", "prior", "all"):
            more_rows += one(d[(d.present == 1) & d.fl.notna()], ["dens_z", "fl"], ctl, "flow", w)
o = pd.concat([r, pd.DataFrame(add), pd.DataFrame(more_rows)], ignore_index=True).assign(z=lambda d: d.b / d.se, pct=lambda d: 100 * (np.exp(d.b) - 1))
o.to_csv(ROOT / "out" / "halfyear" / "volume_levels.csv", index=False)
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 300)
print(o[o.source != "x"][~o.source.isin(["TN", "VA", "WI", "KY", "MN", "MD"])].round(3).to_string(index=False))
