"""The layer test (section 39a, predictions in 138_layer_test.R) in the six states' unsuppressed county counts, as in
134_volume_levels.py: one Poisson model with state effects of each county's fentanyl deaths in 2016-17, 2018-20 and 2021-23
on its layer group (county_layer.csv: conn, near; the reference is the far half of counties with no interstate; the three hub
counties in these states are kept apart as their own group and shouldn't be read), with log population and urbanicity, then
prior drug deaths, then all controls, then population deciles. HC0 SEs. L2 is conn > far; L3 is near = far. There's no
placebo outcome in these counts.
Writes out/halfyear/layer_levels.csv.
Usage (repo root):  python code/139_layer_levels.py
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("vl", ROOT / "code" / "134_volume_levels.py")
src = open(ROOT / "code" / "134_volume_levels.py").read().split("rows, pool = [], []")[0]   # 134's setup: ss, bl, FR, VOL, sh
exec(compile(src, "134_setup", "exec"))
LAY = pd.read_csv(ROOT / "out" / "county_layer.csv").assign(place=lambda d: d.fips.astype(str)).set_index("place")
WIN = {"2016-17": [2016, 2017], "2018-20": [2018, 2019, 2020], "2021-23": [2021, 2022, 2023]}
pool = []
for s in ["TN", "VA", "WI", "KY", "MN", "MD"]:
    z = sh[s]; p = z["p"].reset_index(drop=True); yr = np.floor(z["t"]).astype(int)
    pre = [y for y in range(2005, 2024) if y + 1 <= p.arrival.iloc[0]]
    b = bl.before[s].unstack().reindex(index=p.place, columns=pre); yrs = b.notna().any().sum()
    prior = np.log1p(b.fillna(0).sum(1).to_numpy() / (p["pop"].to_numpy() / 1e5 * max(yrs, 1)))
    lay = LAY.reindex(p.place)
    for w, ys in WIN.items():
        k = np.isin(yr, ys)
        if k.any():
            pool.append(pd.DataFrame({"source": s, "window": w, "y": z["Y"][:, k].sum(1), "off": np.log(z["E"][:, k].sum(1)), "lpop": np.log(p["pop"].to_numpy(float)), "prior": prior,
                                      "hub": lay.hub.to_numpy(), "conn": lay.conn.to_numpy(), "near": lay.near.to_numpy()}).join(FR.reindex(p.place).reset_index(drop=True)))
P = pd.concat(pool, ignore_index=True)
P["pdec"] = pd.qcut(P.lpop, 10, labels=False)
rows = []
for w in WIN:
    d = P[P.window == w]
    for ctl, C in (("size_urban", ["lpop", "urban"]), ("prior", ["lpop", "urban", "prior"]), ("all", ["lpop", "urban", "prior", "econ_distress", "rx_log", "ntl", "density"]), ("deciles", ["lpop", "urban", "prior", "econ_distress", "rx_log", "ntl", "density"])):
        X = pd.concat([d[["hub", "conn", "near"] + C], pd.get_dummies(d.source, drop_first=True).astype(float)] + ([pd.get_dummies(d.pdec, prefix="pd", drop_first=True).astype(float)] if ctl == "deciles" else []), axis=1).astype(float)
        X.insert(0, "const", 1.)
        f = sm.GLM(d.y, X, family=sm.families.Poisson(), offset=d.off).fit(cov_type="HC0")
        V = f.cov_params()
        for t in ("hub", "conn", "near"):
            rows.append(dict(window=w, controls=ctl, term=t, b=f.params[t], se=f.bse[t], n=len(d)))
        rows.append(dict(window=w, controls=ctl, term="conn minus near", b=f.params["conn"] - f.params["near"], se=np.sqrt(V.loc["conn", "conn"] + V.loc["near", "near"] - 2 * V.loc["conn", "near"]), n=len(d)))
o = pd.DataFrame(rows).assign(z=lambda d: d.b / d.se, pct=lambda d: 100 * (np.exp(d.b) - 1))
o.to_csv(ROOT / "out" / "halfyear" / "layer_levels.csv", index=False)
print(o.round(3).to_string(index=False))
