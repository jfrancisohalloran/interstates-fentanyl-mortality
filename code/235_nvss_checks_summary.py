"""Summary of the simulations of 233's three tests on exact county counts (80_validate_table1.R with T1SIM_EXACT=1, model nvss).

Per world and statistic: the mean estimate and its spread, and how often each test would pass.
  V5  D above zero, one-sided 5% (z > 1.645); also how often D is below zero (z < -1.645).
  V6  the onset hazard above zero, one-sided 5%.
  V7  the take-off slope's 90% interval wholly above BOUND years per SD (default -0.22): b - 1.645 se > BOUND.
Usage: python -I code/235_nvss_checks_summary.py RES_DIR OUT_CSV [BOUND]
Output holds simulated statistics by world, no counts."""
import glob, sys
import numpy as np, pandas as pd
res, out = sys.argv[1], sys.argv[2]
bound = float(sys.argv[3]) if len(sys.argv) > 3 else -0.22
d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["", "NA"]) for f in glob.glob(res + "/*.csv")], ignore_index=True)
print("replicates:", d.groupby("scenario")["rep"].nunique().to_dict(), "| errors:", int((d.model == "error").sum()),
      "| share of cells suppressed (should be 0):", round(float(pd.to_numeric(d.supp, errors="coerce").mean()), 4))
d = d[d.model == "nvss"].copy()
for c in ("b", "se", "n"):
    d[c] = pd.to_numeric(d[c], errors="coerce")
d["z"] = d.b / d.se
g = d.groupby(["stat", "variant", "scenario"])
s = g.b.agg(reps="count", mean="mean", sd="std", q05=lambda x: x.quantile(.05), q95=lambda x: x.quantile(.95)).reset_index()
s["mean_se"] = g.se.mean().values
s["mean_n"] = g.n.mean().values
s["share_above_zero_5pct"] = g.z.apply(lambda z: float(np.mean(z > 1.645))).values
s["share_below_zero_5pct"] = g.z.apply(lambda z: float(np.mean(z < -1.645))).values
s["share_interval_above_bound"] = g.apply(lambda x: float(np.mean(x.b - 1.645 * x.se > bound))).values
s["bound"] = bound
s.to_csv(out, index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400); pd.set_option("display.max_colwidth", 60)
print(s.round(3).to_string(index=False))
