"""Section 32's simulation comparisons, from the replicates of 80_validate_table1.R.

E1: the real event-study summaries (out/event_study_summary.csv) against their distributions in the four simulated
worlds (T1SIM_MODELS=event). Test: the real post-arrival interstate mean beats the null world's 95th percentile;
check: the real pre-arrival mean lies within the null's central 90%.
S design check: sections 29-30's main statistics on the null world's synthetic onsets (T1SIM_MODELS=spread, 20
replicates), under both onset rules, against the real ones (out/spread_*_tests.csv and out/robust/).
Writes OUT_DIR/section32_sim_summary.csv.
Usage: python -I code/87_section32_sim_summary.py EVENT_RES_DIR SPREAD_RES_DIR OUT_DIR
"""
import glob
import sys

import numpy as np
import pandas as pd

ev_dir, sp_dir, out = sys.argv[1:4]
def read(d):   # the scenario "null" is not a missing value; an absent folder gives an empty table
    fs = glob.glob(d + "/*.csv")
    if not fs:
        return pd.DataFrame(columns=["model", "stat", "variant", "scenario", "b", "extra"])
    return pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["", "NA"]) for f in fs], ignore_index=True)
rows = []

# E1: event-study summaries ------------------------------------------------------------------------------------------
ev = read(ev_dir); ev = ev[ev.model.isin(["event", "event_bins"])]
real = pd.read_csv(out + "/event_study_summary.csv"); real["stat"] = real.exposure + " " + real.stat
realb = pd.read_csv(out + "/event_study.csv").rename(columns={"term": "stat"})
real = pd.concat([real[["stat", "variant", "b"]].assign(model="event"), realb[["stat", "variant", "b"]].assign(model="event_bins")])
for (m, st, v), g in ev.groupby(["model", "stat", "variant"]):
    r = real[(real.model == m) & (real.stat == st) & (real.variant == v)].b
    rb = float(r.iloc[0]) if len(r) else np.nan
    nul = g[g.scenario == "null"].b
    row = dict(part="E1", model=m, stat=st, variant=v, real=rb, null_reps=len(nul), null_mean=nul.mean(),
               null_q05=nul.quantile(.05), null_q95=nul.quantile(.95), p_sim=float((nul >= rb).mean()) if len(nul) else np.nan)
    for sc in ("lead", "deep", "size"):
        row[f"{sc}_mean"] = g[g.scenario == sc].b.mean()
    rows.append(row)

# S: null-world spread statistics --------------------------------------------------------------------------------------
sp = read(sp_dir); sp = sp[sp.model.astype(str).str.startswith("spread_")]
if len(sp):   # the real spread statistics are read only when there are spread replicates
    realN = {"standard": pd.read_csv(out + "/spread_N_tests.csv"), "robust": pd.read_csv(out + "/robust/spread_N_tests.csv")}
    realE = {"standard": pd.read_csv(out + "/spread_E_tests.csv"), "robust": pd.read_csv(out + "/robust/spread_E_tests.csv")}
for (m, st, v), g in sp[sp.variant == "main"].groupby(["model", "stat", "variant"]):
    rule = m.split("_")[-1]; kind = m.split("_")[1]
    ref = realN[rule] if kind == "N" else realE[rule].rename(columns={"value": "b"})
    r = ref[(ref.stat == st) & (ref.variant == v)].b
    rb = float(r.iloc[0]) if len(r) else np.nan
    row = dict(part="S", model=m, stat=st, variant=v, real=rb, null_reps=len(g), null_mean=g.b.mean(), null_q05=g.b.quantile(.05),
               null_q95=g.b.quantile(.95), p_sim=float((g.b >= rb).mean()), p_sim_low=float((g.b <= rb).mean()))
    if "extra" in g and g.extra.notna().any():
        row["null_seed_regions"] = "; ".join(f"{k} {n}" for k, n in g.extra.value_counts().items())
    rows.append(row)

s = pd.DataFrame(rows); s.to_csv(out + "/section32_sim_summary.csv", index=False)
pd.set_option("display.width", 250, "display.max_rows", 200, "display.max_colwidth", 60)
print(s[(s.part == "S") | ((s.model == "event") & s.stat.str.startswith("interstate"))].round(4).to_string(index=False))
