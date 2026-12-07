"""Summarises 80_validate_table1.R's model layer (138_layer_test.R, suppressed at 5) in worlds null2/3, deep2/3, deephub2/3
(named drug-market counties 20% higher) and deepstep2/3 (every county with an interstate or a hub 20% higher), 500 replicates
each: each statistic's mean and 95% band, the share past the matching no-effect world's 95th percentile, and the share at or
above the real estimate. Usage: python 138_layer_sim.py RES_DIR REAL_CSV OUT_CSV
"""
import glob, sys
import pandas as pd
res, real, out = sys.argv[1:4]
d = pd.concat([pd.read_csv(f, usecols=["model", "stat", "b", "scenario", "rep"]) for f in glob.glob(f"{res}/*.csv")])
d = d[d.model == "layer"]
r = pd.read_csv(real); r = r[(r.outcome == "fentanyl") & (r.fill.astype(str) == "5")]; r = r.assign(stat=r.design + " " + r["size"] + " " + r.term).set_index("stat").b
rows = []
for (sc, st), g in d.groupby(["scenario", "stat"]):
    nul = d[(d.scenario == f"null{sc[-1]}") & (d.stat == st)].b
    rv = r.get(st)
    rows.append(dict(world=sc, stat=st, reps=len(g), mean=g.b.mean(), lo=g.b.quantile(.025), hi=g.b.quantile(.975), null95=nul.quantile(.95), passes=(g.b > nul.quantile(.95)).mean(), real=rv, share_ge_real=(g.b >= rv).mean() if rv is not None else None))
o = pd.DataFrame(rows); o.to_csv(out, index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 300)
k = o.stat.str.contains(r" (hp|onp|nrp|hub|conn|near|hp minus onp|onp minus nrp|hub minus conn|conn minus near)$")
print(o[k].pivot_table(index="stat", columns="world", values="mean").round(3).to_string())
print(o[k].pivot_table(index="stat", columns="world", values="share_ge_real").round(3).to_string())
print(o[k].pivot_table(index="stat", columns="world", values="passes").round(3).to_string())
print(o[k].groupby("stat").real.first().round(3).to_string())
