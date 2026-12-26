"""Section 34's simulation comparisons, from the replicates of 80_validate_table1.R
on the half-year clock (T1SIM_MODELS=table1+table1_heroin+early+virginia).

H: C = interstate x post for fentanyl minus the same for heroin (77's term ip), replicate by replicate, in each of 77's
variants, with each drug's own estimate alongside; H' and S1 the same with heroin without fentanyl (C', and heroin-only ip,
whose S1 test is in the lower tail). E: 89's statistics under each signal rule and grouping (Eb2 is E-b;
Eb1, Eb3 and lead are item 3(b')). V: 91's statistics on Virginia's unsuppressed counts (V2 rows; ip is V1).
The threshold for each statistic is the largest of its 95th percentiles in the three no-effect worlds, which differ only
in when take-off comes relative to the dated arrival: a year after (null), at it (null0) and a year before (nullm1). The
lower-tail threshold is the smallest of their 5th percentiles ("_low" columns: pass below it).
For every statistic: each no-effect world's 95th percentile, the null world's mean and 5th percentile, the threshold;
each other world's mean and the share of its replicates above the threshold (power, or a false-positive rate where
the test should stay quiet); and, given the real results, the real value, whether it is above the threshold, and p_sim,
the share of the null world's replicates at or above it.
Real inputs (optional, REAL_DIR): paper_table1.csv (fentanyl), paper_table1_heroin.csv, paper_table1_heroin_nofent.csv,
early_warning.csv, virginia_ocme.csv.
Writes OUT_DIR/section34_sim_summary.csv.
Usage: python -I code/90_section34_sim_summary.py SIM_RES_DIR[,SIM_RES_DIR...] OUT_DIR [REAL_DIR]
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

res, out = sys.argv[1:3]
real_dir = sys.argv[3] if len(sys.argv) > 3 else None
NULLS = ["null", "null0", "nullm1"]
WORLDS = ["lead", "deep", "size", "both"]
NAMES = {"table1": "fentanyl ip", "table1_heroin": "heroin ip", "table1_heroin_nofent": "heroin-only ip"}
CON = {"C (fentanyl - heroin)": "table1_heroin", "C' (fentanyl - heroin-only)": "table1_heroin_nofent"}
d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["", "NA"]) for r in res.split(",") for f in glob.glob(r + "/*.csv")],
              ignore_index=True)   # the scenario "null" is not a missing value; several result folders, comma-separated

t = (d[d.model.isin(list(NAMES)) & (d.stat == "ip")]
     .pivot_table(index=["scenario", "rep", "variant"], columns="model", values="b").reset_index())
for c, m in CON.items():
    if m in t:
        t[c] = t.table1 - t[m]
t = t.rename(columns=NAMES)
long = pd.concat([
    t.melt(id_vars=["scenario", "rep", "variant"], value_vars=[c for c in [*CON, *NAMES.values()] if c in t],
           var_name="stat", value_name="b").dropna(subset=["b"]).assign(part="H"),
    d[d.model == "early"][["scenario", "rep", "variant", "stat", "b"]].assign(part="E"),
    d[d.model == "virginia"][["scenario", "rep", "variant", "stat", "b"]].assign(part="V")], ignore_index=True)

real = pd.DataFrame(columns=["part", "stat", "variant", "b"])
if real_dir:
    rt = {m: pd.read_csv(os.path.join(real_dir, f)) for m, f in
          (("table1", "paper_table1.csv"), ("table1_heroin", "paper_table1_heroin.csv"),
           ("table1_heroin_nofent", "paper_table1_heroin_nofent.csv")) if os.path.exists(os.path.join(real_dir, f))}
    if "table1" in rt and len(rt) > 1:
        r = pd.concat([v[v.term == "ip"][["variant", "b"]].assign(model=m) for m, v in rt.items()])
        r = r.pivot(index="variant", columns="model", values="b").reset_index()
        for c, m in CON.items():
            if m in r:
                r[c] = r.table1 - r[m]
        r = r.rename(columns=NAMES).melt(id_vars="variant", var_name="stat", value_name="b").assign(part="H")
        real = pd.concat([real, r], ignore_index=True)
    ef = os.path.join(real_dir, "early_warning.csv")
    if os.path.exists(ef):
        e = pd.read_csv(ef).melt(id_vars="variant", var_name="stat", value_name="b").assign(part="E")
        real = pd.concat([real, e], ignore_index=True)
    vf = os.path.join(real_dir, "virginia_ocme.csv")
    if os.path.exists(vf):
        v = pd.read_csv(vf).rename(columns={"term": "stat"})[["variant", "stat", "b"]].assign(part="V")
        real = pd.concat([real, v], ignore_index=True)

rows = []
for (part, st, v), g in long.groupby(["part", "stat", "variant"]):
    nul = g[g.scenario == "null"].b.dropna()
    q = {s: g[g.scenario == s].b.dropna().quantile(.95) for s in NULLS if (g.scenario == s).any()}
    ql = {s: g[g.scenario == s].b.dropna().quantile(.05) for s in NULLS if (g.scenario == s).any()}
    crit, crit_low = max(q.values()), min(ql.values())
    r = real[(real.part == part) & (real.stat == st) & (real.variant == v)].b
    rb = float(r.iloc[0]) if len(r) else np.nan
    fin = np.isfinite(rb)
    row = dict(part=part, stat=st, variant=v, real=rb, beyond=bool(rb > crit) if fin else np.nan,
               p_sim=float((nul >= rb).mean()) if fin else np.nan, beyond_low=bool(rb < crit_low) if fin else np.nan,
               p_sim_low=float((nul <= rb).mean()) if fin else np.nan, null_reps=len(nul), null_mean=nul.mean(),
               null_q05=nul.quantile(.05), **{f"{s}_q95": q.get(s, np.nan) for s in NULLS}, threshold=crit,
               **{f"{s}_q05": ql.get(s, np.nan) for s in NULLS[1:]}, threshold_low=crit_low)
    for w in WORLDS:
        gw = g[g.scenario == w].b.dropna()
        row[f"{w}_mean"] = gw.mean(); row[f"{w}_pass"] = float((gw > crit).mean()) if len(gw) else np.nan
        row[f"{w}_pass_low"] = float((gw < crit_low).mean()) if len(gw) else np.nan
    rows.append(row)

s = pd.DataFrame(rows); s.to_csv(out + "/section34_sim_summary.csv", index=False)
pd.set_option("display.width", 250, "display.max_rows", 200, "display.max_colwidth", 40)
key = (((s.part == "H") & (s.variant == "main")) | ((s.part == "E") & s.stat.isin(["Eb2", "Eb1", "Eb3", "lead"]))
       | ((s.part == "V") & (s.stat.isin(["ip"]) | s.stat.str.startswith("V2"))))
print(s[key].round(3).to_string(index=False))
