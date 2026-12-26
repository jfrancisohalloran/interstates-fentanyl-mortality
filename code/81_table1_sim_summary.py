"""Summary of 80_validate_table1.R: where the real Table 1 and section 26 estimates sit in their simulated no-effect
distributions, and what the same code recovers when connected counties really take off earlier or grow more.

Criterion (80's header): a real estimate is beyond the suppression artifact if it
exceeds the 95th percentile of its null-scenario distribution. p_sim is the share of null replicates at or above it.

Usage: python -I code/81_table1_sim_summary.py SIM_RES_DIR OUT_DIR [REAL_DIR]
  REAL_DIR holds the real paper_table1.csv and mech_tests*.csv (default out/; out/halfyear for section 33).
"""
import glob, sys
import numpy as np
import pandas as pd

res, out = sys.argv[1], sys.argv[2]
real_dir = sys.argv[3] if len(sys.argv) > 3 else "out"
d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["", "NA"]) for f in glob.glob(res + "/*.csv")],
              ignore_index=True)   # the scenario "null" is not a missing value
err = d[d.model == "error"]
print("replicates:", d.groupby("scenario")["rep"].nunique().to_dict(), "| failed:", len(err))
d = d[d.model.isin(["table1", "mech_T"])].copy()   # other models are summarized by 87
d["reject"] = d.b / d.se > 1.645   # one-sided 5%, for every statistic

real = pd.concat([
    pd.read_csv(real_dir + "/paper_table1.csv").rename(columns={"term": "stat"}).assign(model="table1"),
    pd.read_csv(sorted(glob.glob(real_dir + "/mech_tests*.csv"))[0]).query("stat.str.startswith('T1') or stat.str.startswith('T2')", engine="python")
      .assign(model="mech_T")])[["model", "stat", "variant", "b", "se"]].rename(columns={"b": "real_b", "se": "real_se"})

g = d.groupby(["model", "stat", "variant", "scenario"])
s = g.b.agg(reps="size", mean="mean", sd="std", q05=lambda x: x.quantile(.05), q50="median", q95=lambda x: x.quantile(.95))
s["reject_5pct"] = g.reject.mean()
s = s.reset_index().merge(real, on=["model", "stat", "variant"], how="left")
null = d[d.scenario == "null"].groupby(["model", "stat", "variant"]).b
p_sim = {k: float(np.mean(v.values >= real.set_index(["model", "stat", "variant"]).real_b.get(k, np.nan))) for k, v in null}
s["p_sim"] = [p_sim.get((m, st, v)) if sc == "null" else np.nan for m, st, v, sc in zip(s.model, s.stat, s.variant, s.scenario)]
s["beyond_artifact"] = np.where(s.scenario == "null", s.real_b > s.q95, np.nan)
s.to_csv(out + "/table1_null_sim.csv", index=False)

pd.set_option("display.width", 220); pd.set_option("display.max_rows", 200)
show = s[s.scenario == "null"][["model", "stat", "variant", "reps", "mean", "q95", "reject_5pct", "real_b", "p_sim", "beyond_artifact"]]
print("\n== Null world: the suppression artifact against the real estimates"); print(show.round(3).to_string(index=False))
wide = s.pivot_table(index=["model", "stat", "variant"], columns="scenario", values="mean")
print("\n== Mean estimate by scenario"); print(wide.round(3).to_string())
