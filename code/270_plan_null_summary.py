"""Summarises code/266's zero-effect worlds for the 1947 plan's national height, at the 1% date and at first appearance (0.5%),
against the reading rule set before the run: an estimate survives if it lies above its 95th percentile in every world.
Usage (repo root):  python -I code/270_plan_null_summary.py
Writes out/halfyear/plan_height_null_summary.csv.
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
H = ROOT / "out" / "halfyear"
REAL = {("1% date", "plan_main"): 0.0472, ("1% date", "plan_all"): 0.0612,
        ("0.5% date", "plan_main"): 0.0752, ("0.5% date", "plan_all"): 0.0689, ("0.5% date", "step_all"): 0.0597}
rows = []
for clock, f in (("1% date", "plan_height_null.csv"), ("0.5% date", "plan_height_null_p05.csv")):
    d = pd.read_csv(H / f, keep_default_na=False, na_values=["", "NA"])   # a world is named "null"
    for (c, v), real in REAL.items():
        if c != clock or v not in d or d[v].isna().all():
            continue
        for w, x in d.groupby("world"):
            rows.append(dict(clock=clock, statistic=v, world=w, n=len(x), real=real, mean=x[v].mean(), sd=x[v].std(),
                             p95=x[v].quantile(.95), share_at_or_above=(x[v] >= real).mean(), above_p95=real > x[v].quantile(.95)))
        rows.append(dict(clock=clock, statistic=v, world="all", n=len(d), real=real, mean=d[v].mean(), sd=d[v].std(),
                         p95=d[v].quantile(.95), share_at_or_above=(d[v] >= real).mean(),
                         above_p95=all(r["above_p95"] for r in rows if r["clock"] == clock and r["statistic"] == v and r["world"] != "all")))
r = pd.DataFrame(rows)
r.to_csv(H / "plan_height_null_summary.csv", index=False)
print(r.round(3).to_string(index=False))
