"""Checks 3 and 4 against suppression: 80_validate_table1.R's model volume (132_volume_table1.R, suppressed at 5) in worlds
null2/3 (no depth), deep2/3 (plateau 12% higher per SD of interstate density), deeptr2/3 (12% per SD of truck traffic) and
deepout2/3 (12% per SD of closeness, among counties with no interstate), 500 replicates each, take-off two or three years
after the date. For each spec, term and world: mean, 95% band, the share of replicates past the matching no-effect world's
95th percentile, and the share at or above the real estimate.
Writes OUT_CSV.
Usage:  python 133_volume_sim.py SIM_RES_DIR REAL_CSV OUT_CSV
"""
import glob
import sys

import pandas as pd

res, real, out = sys.argv[1:4]
d = pd.concat([pd.read_csv(f, usecols=["model", "stat", "b", "scenario", "rep"]) for f in glob.glob(f"{res}/*.csv")])
d = d[d.model == "volume"]
r = pd.read_csv(real); r = r[(r.outcome == "fentanyl") & (r.fill.astype(str) == "5")]; r = r.assign(stat=r.spec + " " + r.term).set_index("stat").b
rows = []
for (sc, st), g in d.groupby(["scenario", "stat"]):
    nul = d[(d.scenario == f"null{sc[-1]}") & (d.stat == st)].b
    rows.append(dict(world=sc, stat=st, reps=len(g), mean=g.b.mean(), sd=g.b.std(), lo=g.b.quantile(.025), hi=g.b.quantile(.975), null95=nul.quantile(.95), passes=(g.b > nul.quantile(.95)).mean(),
                     real=r.get(st), share_ge_real=(g.b >= r.get(st)).mean() if st in r else None))
o = pd.DataFrame(rows); o.to_csv(out, index=False)
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 400)
print(o[~o.stat.str.endswith((" mp", " cp"))].round(3).to_string(index=False))
