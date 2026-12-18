"""Section 35's recheck of section 34 at realistic take-off timing. Section 34's simulations put take-off a year before,
at and a year after the dated arrival; real deaths reach a quarter of their peak about two years after it. Here
80_validate_table1.R's worlds are rerun with take-off two and three years after the date (null2, null3, lead2, lead3,
deep2, deep3), and with a new world in which connected counties take off later (later, later2, later3: 0.5 years later
per SD of interstate density).
For Table 1's interstate term (main), E-b and E-b' (89's Eb2, rel25_fill1 and its size-adjusted grouping) and V2 and
V1 (91, Virginia), against the thresholds (the largest 95th and smallest 5th percentiles of the three
original no-effect worlds, sim_s34b): each world's mean, share above the threshold and share below the lower one.
Usage (repo root):  python -I code/109_section34_recheck.py data/sim_s34b/res data/sim_s34late/res OUT_CSV
"""
import glob
import sys

import numpy as np
import pandas as pd

orig, late, out = sys.argv[1:4]
STATS = [("table1", "ip", "main", "Table 1 interstate x post"), ("early", "Eb2", "rel25_fill1", "E-b (years)"),
         ("early", "Eb2", "rel25_fill1_adj", "E-b' (years)"), ("virginia", "V2 rest minus connected (years)", "rel25", "V2 (years)"),
         ("virginia", "ip", "main", "V1 (Virginia interstate x post)")]
rd = lambda d: pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["", "NA"], usecols=lambda c: c in
                                      ("model", "stat", "variant", "b", "scenario", "rep")) for f in glob.glob(d + "/*.csv")], ignore_index=True)
o, n = rd(orig), rd(late)
rows = []
for model, stat, variant, label in STATS:
    sel = lambda d: d[(d.model == model) & (d.stat == stat) & (d.variant == variant)].dropna(subset=["b"])
    so, sn = sel(o), sel(n)
    nul = so[so.scenario.isin(["null", "null0", "nullm1"])].groupby("scenario").b
    hi, lo = nul.quantile(.95).max(), nul.quantile(.05).min()
    for sc, g in pd.concat([so[so.scenario.isin(["null", "lead", "deep"])], sn]).groupby("scenario"):
        rows.append(dict(statistic=label, world=sc, reps=len(g), mean=g.b.mean(), above=(g.b > hi).mean(), below=(g.b < lo).mean(),
                         threshold=hi, threshold_low=lo))
r = pd.DataFrame(rows)
order = ["null", "null2", "null3", "lead", "lead2", "lead3", "deep", "deep2", "deep3", "later", "later2", "later3"]
r["world"] = pd.Categorical(r.world, order, ordered=True)
r = r.sort_values(["statistic", "world"])
r.to_csv(out, index=False)
pd.set_option("display.width", 200)
for s, g in r.groupby("statistic", sort=False):
    print(f"\n{s}: threshold {g.threshold.iloc[0]:+.3f}, lower {g.threshold_low.iloc[0]:+.3f}")
    print(g[["world", "reps", "mean", "above", "below"]].round(3).to_string(index=False))
