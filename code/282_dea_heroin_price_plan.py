"""Heroin's price on the 1947 routes in DEA's own purchases, 1981-2007, whose purity was measured.
The press-release buys of code/272 and 279 record no purity, so a lower price there could be weaker heroin. This regresses the log price of
each DEA purchase on planned density, log quantity, the county's log population and urban share, with state and year effects and errors
clustered by county (least squares on dummies, with the small-sample factor of code/279): per pure gram, per gram as bought, and log purity.
The purchases are code/245's panel; planned density is out/plan1947.csv. Prints estimates and numbers of purchases and counties only.
Usage: python3 code/282_dea_heroin_price_plan.py STRIDE_PANEL_CSV OUT_CSV
"""
import sys

import numpy as np
import pandas as pd

panel, out = sys.argv[1:3]
d = pd.read_csv(panel, low_memory=False)
d = d[d.dr_authors.eq("heroin")].copy()
d["fips"] = d.fips.astype(int)
d = d.merge(pd.read_csv("out/plan1947.csv")[["fips", "plan47"]], on="fips")
d = d[np.isfinite(d.lpop) & np.isfinite(d.urban)]
measured = d.measured.astype(str).str.lower().isin(["true", "1"]) & (d.pure_g > 0)


def fit(z, y, q):
    while True:   # a state or year with one purchase carries no information
        k = np.logical_and.reduce([z.groupby(f)[f].transform("size").to_numpy() > 1 for f in ("state", "year")])
        if k.all():
            break
        z = z[k]
    Fx = np.column_stack([pd.get_dummies(z.state).to_numpy(float), pd.get_dummies(z.year).to_numpy(float)[:, 1:]])
    X = np.column_stack([z.plan47, np.log(z[q]), z.lpop, z.urban]).astype(float)
    Y = np.log(z[y].to_numpy(float))
    res = lambda v: v - Fx @ np.linalg.lstsq(Fx, v, rcond=None)[0]
    X, Y = res(X), res(Y)
    B = np.linalg.pinv(X.T @ X)
    b = B @ X.T @ Y
    e = Y - X @ b
    s = pd.DataFrame(X * e[:, None]).groupby(z.fips.to_numpy()).sum().to_numpy()
    n, G, k = len(z), len(s), X.shape[1] + Fx.shape[1]
    V = B @ s.T @ s @ B * G / (G - 1) * (n - 1) / (n - k)
    return b[0], V[0, 0] ** .5, n, G


rows = []
for lo in (2000, 1981):
    w = d[d.year.between(lo, 2007)]
    m = w[measured.reindex(w.index)].assign(per_pure=lambda t: t.tcost / t.pure_g, bought=lambda t: t.tcost / t.amount)
    for name, y, q in (("price per pure gram", "per_pure", "pure_g"), ("price per gram as bought", "bought", "amount"), ("purity", "potency", "amount")):
        b, se, n, G = fit(m[m[y] > 0], y, q)
        rows.append(dict(years=f"{lo}-2007", outcome=name, b=b, se=se, z=b / se, pct=100 * np.expm1(b), low=100 * np.expm1(b - 1.96 * se),
                         high=100 * np.expm1(b + 1.96 * se), purchases=n, counties=G))
r = pd.DataFrame(rows)
r.to_csv(out, index=False)
print(r.round(3).to_string(index=False))
