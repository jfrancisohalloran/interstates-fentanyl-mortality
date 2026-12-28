"""Random-effects pooling beside the paper's inverse-variance (fixed-effect) pooling of the unsuppressed state counts.

Reads committed outputs only: out/halfyear/unsup_late_levels.csv (107's per-source estimates, 2021-23),
out/halfyear/unsup_late_levels_index2010.csv (the same with the 2008-12 distress index) and
out/halfyear/unsup_late_levels_2021_2022.csv (2021-22, which 107 writes when LATE_YEARS=2021,2022). For each set of sources
(the seven states' counties and towns; ZIP areas within Cook, San Diego and Milwaukee) and each control set it writes the
fixed-effect estimate, Cochran's Q, I², the DerSimonian-Laird tau² and the random-effects estimate with its SE and z.

The fixed-effect rows must reproduce the paper's Table 1 (seven states, all controls: +0.055, SE 0.024; prior deaths +0.089; no
controls +0.227; ZIP areas +0.090 and +0.075); the script stops if they do not.

Also pooled: the five states without Wisconsin and Kentucky, which hide counts of 1-4 (at 2.5), so
the seven-state pools can be read without the two sources whose counts are not fully unsuppressed.

The estimates on the 1947 plan are pooled in the same way, namely 107's six states with PLAN_1947 set, 267's five states and 269's two
or three states for each drug. Their fixed-effect rows must equal the pooled rows of those files. The column q_p is the chance of a Q as
large if every source had the same true value.

Writes out/halfyear/re_pooling.csv. Usage (paper folder):  python3 -I code/215_re_pooling.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[1]
SETS = {"seven states": ["TN", "VA", "WI", "KY", "MN", "MD", "CT"], "ZIP areas": ["Cook", "SanDiego", "Milwaukee"],
        "five states, no WI or KY": ["TN", "VA", "MN", "MD", "CT"]}   # the two states that hide counts of 1-4 left out
FILES = {"2021-23": ROOT / "out/halfyear/unsup_late_levels.csv",
         "2021-23, distress 2008-12": ROOT / "out/halfyear/unsup_late_levels_index2010.csv",
         "2021-22": ROOT / "out/halfyear/unsup_late_levels_2021_2022.csv"}
PLAN = {"1947 plan, six states": ("unsup_late_levels_plan1947.csv", "controls"), "1947 plan, five states": ("plan_fentanyl_specific.csv", "outcome"),
        "1947 plan, states that name the drug": ("plan_by_drug.csv", "drug")}


def pool(b, se):
    w = 1 / se ** 2
    fe = (w * b).sum() / w.sum()
    fe_se = w.sum() ** -0.5
    k = len(b)
    q = (w * (b - fe) ** 2).sum()
    i2 = max(0.0, (q - (k - 1)) / q) if q > 0 else 0.0
    tau2 = max(0.0, (q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    wr = 1 / (se ** 2 + tau2)
    re = (wr * b).sum() / wr.sum()
    re_se = wr.sum() ** -0.5
    return dict(k=k, fe=fe, fe_se=fe_se, fe_z=fe / fe_se, q=q, i2=i2, tau2=tau2, re=re, re_se=re_se, re_z=re / re_se, q_p=chi2.sf(q, k - 1))


rows = []
for window, f in FILES.items():
    d = pd.read_csv(f)
    for name, srcs in SETS.items():
        for ctl in sorted(d.controls.unique()):
            x = d[(d.controls == ctl) & d.source.isin(srcs)]
            if len(x) < 2:
                continue
            rows.append(dict(window=window, set=name, controls=ctl, **pool(x.b.to_numpy(float), x.se.to_numpy(float))))
for name, (f, col) in PLAN.items():
    d = pd.read_csv(ROOT / "out/halfyear" / f)
    whole = d.source.str.startswith("pooled")
    for what, x in d[~whole].groupby(col, sort=False):
        got, there = pool(x.b.to_numpy(float), x.se.to_numpy(float)), d[whole & (d[col] == what)]
        assert len(there) == 1 and np.allclose([got["fe"], got["fe_se"]], there[["b", "se"]].to_numpy(float)[0], atol=1e-9), (name, what)
        rows.append(dict(window="2021-23", set=name, controls=what, **got))
out = pd.DataFrame(rows)

main = out[(out.window == "2021-23") & (out.set == "seven states")].set_index("controls")
for ctl, b, se in [("prior+more", 0.055, 0.024), ("prior", 0.089, 0.022), ("none", 0.227, 0.031)]:
    assert abs(main.loc[ctl, "fe"] - b) < 0.0006 and abs(main.loc[ctl, "fe_se"] - se) < 0.0006, (ctl, main.loc[ctl])
z = out[(out.window == "2021-23") & (out.set == "ZIP areas")].set_index("controls")
assert abs(z.loc["prior", "fe"] - 0.090) < 0.0006 and abs(z.loc["prior+more", "fe"] - 0.075) < 0.0006

out.to_csv(ROOT / "out/halfyear/re_pooling.csv", index=False)
print(out.round(4).to_string(index=False))
