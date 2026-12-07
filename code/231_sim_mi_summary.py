"""Summary of 221's simulations: where the imputed Table 1 estimate and the fixed fills sit in no-effect worlds drawn the same
way. Usage: python -I code/231_sim_mi_summary.py RES_DIR OUT_CSV [REAL_IP_MI]
Output holds simulated statistics by world, no counts."""
import glob, sys
import numpy as np, pandas as pd
res, out = sys.argv[1], sys.argv[2]
real = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0534
d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["", "NA"]) for f in glob.glob(res + "/*.csv")], ignore_index=True)
print("replicates:", d.groupby("scenario")["rep"].nunique().to_dict(), "| errors:", int((d.model == "error").sum()))
d = d[d.model != "error"].copy()
for c in ("b", "se"): d[c] = pd.to_numeric(d[c], errors="coerce")
d["z"] = d.b / d.se
g = d.groupby(["model", "stat", "variant", "scenario"])
s = g.b.agg(reps="count", mean="mean", sd="std", q05=lambda x: x.quantile(.05), q50="median", q95=lambda x: x.quantile(.95),
            q975=lambda x: x.quantile(.975)).reset_index()
s["mean_se"] = g.se.mean().values
s["reject_5pct_one_sided"] = g.z.apply(lambda z: float(np.mean(z > 1.645))).values
s["share_at_or_above_real_mi"] = g.b.apply(lambda b: float(np.mean(b >= real))).values
s.to_csv(out, index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
print(s[s.stat == "ip"].round(4).to_string(index=False))
print(d.groupby("scenario")[["supp", "h_supp"]].mean().round(3).to_string())
