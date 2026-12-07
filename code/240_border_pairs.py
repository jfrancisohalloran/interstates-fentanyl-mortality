"""Adjacent counties across a state line differ in take-off by 0.69 years and adjacent counties in one state by 0.86
(127_timing_variance.py's border, WONDER, 25% of own peak). This script gives that comparison an interval, by resampling
states, and asks whether the timed pairs across a state line are mostly two counties of one metropolitan area, which would
make them alike for a reason other than region.

A draw resamples the states with replacement; a pair within a state carries that state's multiplicity and a pair across a line the
product of its two states' multiplicities. With a file of county to metropolitan area (fips, cbsa), pairs are also split by whether
the two counties share one.
Usage (paper folder, on the cluster): python -I code/240_border_pairs.py OUT_CSV [CBSA_CSV] [DRAWS]
Writes means, pair counts and intervals only.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("tv", ROOT / "code" / "127_timing_variance.py")
tv = importlib.util.module_from_spec(spec); spec.loader.exec_module(tv)

out = sys.argv[1]; cb = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != "-" else None; draws = int(sys.argv[3]) if len(sys.argv) > 3 else 1999
rng = np.random.default_rng(20261125)
W, U, Z = tv.load()
q = pd.read_csv(tv.M / "neighbours_queen.csv"); ix = pd.Series(np.arange(len(W["fips"])), index=W["fips"])
q = q[q.i.isin(ix.index) & q.j.isin(ix.index) & (q.i < q.j)]; i, j = ix[q.i].to_numpy(), ix[q.j].to_numpy()
cbsa = None
if cb:
    c = pd.read_csv(cb).drop_duplicates("fips").set_index("fips").cbsa
    cbsa = pd.Series(W["fips"]).map(c).to_numpy()
rows = []
for Q in (.25, .5):
    T, _, _ = tv.timing(W, Q, 10)
    k = np.isfinite(T[i]) & np.isfinite(T[j]); a, b = i[k], j[k]
    gap = np.abs(T[a] - T[b]); ga, gb = W["g"][a], W["g"][b]; same = ga == gb
    st = np.unique(np.concatenate([ga, gb])); pos = {s: n for n, s in enumerate(st)}
    pa = np.array([pos[s] for s in ga]); pb = np.array([pos[s] for s in gb])

    def stat(mask_same, mask_cross, m=None):
        w = np.ones(len(gap)) if m is None else np.where(same, m[pa], m[pa] * m[pb])
        s = (w * gap)[mask_same].sum() / w[mask_same].sum() if w[mask_same].sum() > 0 else np.nan
        c_ = (w * gap)[mask_cross].sum() / w[mask_cross].sum() if w[mask_cross].sum() > 0 else np.nan
        return s, c_

    splits = {"all pairs": (same, ~same)}
    if cbsa is not None:
        one = pd.Series(cbsa[a]).notna().to_numpy() & (cbsa[a] == cbsa[b])
        splits["pairs in one metropolitan area"] = (same & one, ~same & one)
        splits["pairs not in one metropolitan area"] = (same & ~one, ~same & ~one)
    for name, (ms, mc) in splits.items():
        s0, c0 = stat(ms, mc)
        B = np.array([stat(ms, mc, rng.multinomial(len(st), np.ones(len(st)) / len(st)).astype(float)) for _ in range(draws)])
        d = B[:, 1] - B[:, 0]; d = d[np.isfinite(d)]
        rows.append(dict(q=Q, pairs=name, gap_same=s0, pairs_same=int(ms.sum()), gap_cross=c0, pairs_cross=int(mc.sum()), cross_minus_same=c0 - s0,
                         lo95=np.quantile(d, .025) if len(d) else np.nan, hi95=np.quantile(d, .975) if len(d) else np.nan, draws=len(d), states=len(st)))
r = pd.DataFrame(rows); r.to_csv(out, index=False)
pd.set_option("display.width", 220); print(r.round(3).to_string(index=False))
