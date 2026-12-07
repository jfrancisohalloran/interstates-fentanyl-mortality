"""Test 1 on the unsuppressed state counts (SCOPING_theory_tests.md, two eras of supply): each county's fentanyl deaths in the
analogue years (2016-2017) and in 2021-2023, on interstate density, mail access and broadband (ACS 2013-2017,
114_test1_measures.py), all in SD units, controlling for log population, the prior drug-death rate (as in
107_unsup_late_levels.py), urbanicity and population density. One Poisson model stacks the two eras, with every term and
control interacted with era and state effects by era; exposure population x 2 or 3 years; SEs clustered by county. The
two-era theory predicts mail and broadband larger early and interstate larger late; urban confounding predicts no difference.
Counties of Tennessee, Virginia, Wisconsin, Kentucky, Minnesota and Maryland.
Writes out/halfyear/test1_eras_unsup.csv.
Usage (repo root):  python -I code/117_eras_unsup.py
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
bl.before["VA"] = wo.assign(place=wo.fips.astype(int).replace({51515: 51019}).astype(str), d=pd.to_numeric(wo.deaths, errors="coerce").fillna(5),
                            year=wo.year.astype(int)).groupby(["place", "year"]).d.sum()
t1 = pd.read_csv(ROOT / "data" / "swan_mech" / "test1_county.csv").assign(place=lambda d: d.fips.astype(str)).set_index("place")
fr = pd.read_csv(ROOT / "data" / "swan_mech" / "frame.csv", usecols=["fips", "urban", "density"]).drop_duplicates("fips")
fr = fr.assign(place=fr.fips.astype(str)).set_index("place")
ERAS = {"early": [2016, 2017], "late": [2021, 2022, 2023]}
sh = ss.load_real(ss.shells(2023))
rows = []
for s in ["TN", "VA", "WI", "KY", "MN", "MD"]:
    z = sh[s]; p = z["p"].reset_index(drop=True); yr = np.floor(z["t"]).astype(int)
    pre = [y for y in range(2005, 2024) if y + 1 <= p.arrival.iloc[0]]
    b = bl.before[s].unstack().reindex(index=p.place, columns=pre)
    prior = np.log1p(b.fillna(0).sum(1).to_numpy() / (p["pop"].to_numpy() / 1e5 * max(b.notna().any().sum(), 1)))
    for era, ys in ERAS.items():
        k = np.isin(yr, ys)
        if not k.any():
            continue
        rows.append(pd.DataFrame({"source": s, "place": p.place, "era": era, "y": z["Y"][:, k].sum(1), "expo": z["E"][:, k].sum(1),
                                  "interstate": p.density.to_numpy(), "lpop": np.log(p["pop"].to_numpy()), "prior": prior,
                                  "mail": p.place.map(t1["mail"]).to_numpy(), "bb": p.place.map(t1.bb_acs).to_numpy(),
                                  "urban": p.place.map(fr.urban).to_numpy(), "popdens": p.place.map(fr.density).to_numpy()}))
d = pd.concat(rows, ignore_index=True).dropna()
X0 = ["interstate", "mail", "bb", "lpop", "prior", "urban", "popdens"]
for c in X0:
    d[c] = (d[c] - d[c].mean()) / d[c].std()
e = (d.era == "late").astype(float).to_numpy()
cols = {}
for c in X0:
    cols[f"{c}:early"] = d[c].to_numpy() * (1 - e); cols[f"{c}:late"] = d[c].to_numpy() * e
fe = pd.get_dummies(d.source + "_" + d.era).astype(float)
X = pd.concat([pd.DataFrame(cols, index=d.index), fe], axis=1)
m = sm.GLM(d.y, X, family=sm.families.Poisson(), offset=np.log(d.expo)).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(d.place)[0]})
out = []
for c in ("interstate", "mail", "bb"):
    for era in ("early", "late"):
        out.append(dict(term=f"{c}:{era}", b=m.params[f"{c}:{era}"], se=m.bse[f"{c}:{era}"]))
    w = pd.Series(0., index=m.params.index); w[f"{c}:early"], w[f"{c}:late"] = 1, -1
    v = float(w @ m.cov_params() @ w)
    out.append(dict(term=f"{c}: early minus late", b=float(w @ m.params), se=np.sqrt(v)))
# permutation check of the SEs: mail access, interstate density and broadband each shuffled across counties within
# each state (the county keeps its value in both eras), the model refitted; p is the share of 499 shuffles with an
# early-minus-late difference at least as large (late-minus-early for interstate, as the two-era theory predicts)
rng = np.random.default_rng(20261102)
def diff(dd, c):
    cols = {}
    for k in X0:
        cols[f"{k}:early"] = dd[k].to_numpy() * (1 - e); cols[f"{k}:late"] = dd[k].to_numpy() * e
    XX = pd.concat([pd.DataFrame(cols, index=dd.index), fe], axis=1)
    mm = sm.GLM(dd.y, XX, family=sm.families.Poisson(), offset=np.log(dd.expo)).fit()
    return mm.params[f"{c}:early"] - mm.params[f"{c}:late"]
for c, sgn in (("mail", 1), ("bb", 1), ("interstate", -1)):
    obs = sgn * diff(d, c)
    key = d.source + "|" + d.place
    vals = d.drop_duplicates("place").set_index("place")[c]
    st = d.drop_duplicates("place").set_index("place").source
    null = []
    for _ in range(499):
        perm = vals.groupby(st).transform(lambda v: rng.permutation(v.to_numpy()))
        dd = d.copy(); dd[c] = d.place.map(perm).to_numpy()
        null.append(sgn * diff(dd, c))
    out.append(dict(term=f"{c}: permutation p of the {'early minus late' if sgn > 0 else 'late minus early'} difference",
                    b=obs, se=np.nan, p_perm=(1 + np.sum(np.array(null) >= obs)) / 500))
r = pd.DataFrame(out).assign(z=lambda t: t.b / t.se)
r.to_csv(ROOT / "out" / "halfyear" / "test1_eras_unsup.csv", index=False)
print(f"{d.place.nunique()} counties; eras {d.groupby('era').y.sum().astype(int).to_dict()} deaths")
print(r.round(3).to_string(index=False))
