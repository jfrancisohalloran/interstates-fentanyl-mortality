"""Summarises code/266's zero-effect worlds for the 1947 plan's national height, at the 1% date and at first appearance (0.5%),
against the reading rule: an estimate survives if it lies above its 95th percentile in every world.
Usage (repo root):  python -I code/270_plan_null_summary.py
Writes out/halfyear/plan_height_null_summary.csv.
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
H = ROOT / "out" / "halfyear"


def real(f, row, term):
    """a real estimate, from the results of code/263 and code/268"""
    d = pd.read_csv(H / f)
    b = d.b[(d.term == term) & (d.row == row)]
    assert len(b) == 1, (f, row, term, len(b))
    return float(b.iloc[0])


REAL = {("1% date", "plan_main"): real("plan_height_em.csv", "1947 plan x post", "pp"), ("1% date", "plan_all"): real("plan_height_em.csv", "1947 plan x post, all three", "pp"),
        ("0.5% date", "plan_main"): real("plan_height_em_p05.csv", "1947 plan x post", "pp"), ("0.5% date", "plan_all"): real("plan_height_em_p05.csv", "1947 plan x post, all three", "pp"),
        ("0.5% date", "step_all"): real("plan_step_placebo_em_p05.csv", "(a) all three step (0 to 5 less -4 to -2)", "step")}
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
