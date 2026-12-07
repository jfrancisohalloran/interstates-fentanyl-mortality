"""Test 1's design check (SCOPING_theory_tests.md, two eras of supply): 115_eras.R's contrasts on the replicates of
80_validate_table1.R (T1SIM_MODELS=eras; worlds null, const and eras, take-off one, two and three years after the date).
The two-era theory predicts positive contrasts (D_ip, D_mp, D_bp, D_mail_vs_ip, D_bb_vs_ip; the analogue terms mpa and
bpa) and a negative ipa. Each statistic's threshold is the most extreme 95th (or, for ipa, 5th) percentile over the
worlds where the theory is false (null and const, all timings). Reported: each world's mean and pass rate, and the
real value with p_sim, the share of those worlds' replicates at least as extreme.
Usage (repo root):  python -I code/116_test1_sims.py SIM_RES_DIR REAL_CSV OUT_CSV
"""
import glob
import sys

import numpy as np
import pandas as pd

res, real_f, out = sys.argv[1:4]
d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["", "NA"], usecols=lambda c: c in ("model", "stat", "variant", "b", "scenario", "rep"))
               for f in glob.glob(res + "/*.csv")], ignore_index=True)
d = d[d.model == "eras"]
real = pd.read_csv(real_f).set_index(["variant", "term"]).b
STATS = [("eras", "D_ip", 1), ("eras", "D_mp", 1), ("eras", "D_bp", 1), ("eras", "D_mail_vs_ip", 1), ("eras", "D_bb_vs_ip", 1),
         ("analog", "mpa", 1), ("analog", "bpa", 1), ("analog", "ipa", -1)]
FALSE_WORLDS = ["null", "null2", "null3", "const", "const2", "const3"]
rows = []
for v, s, sgn in STATS:
    g = d[(d.variant == v) & (d.stat == s)]
    f = g[g.scenario.isin(FALSE_WORLDS)]
    thr = (sgn * f.groupby("scenario").b.quantile(.95 if sgn > 0 else .05)).max() * sgn
    rv = real.get((v, s), np.nan)
    row = dict(stat=s, variant=v, threshold=thr, real=rv, beyond=bool(sgn * rv > sgn * thr),
               p_sim=float((sgn * f.b >= sgn * rv).mean()))
    for sc, h in g.groupby("scenario"):
        row[f"{sc}_mean"] = h.b.mean(); row[f"{sc}_pass"] = float((sgn * h.b > sgn * thr).mean())
    rows.append(row)
r = pd.DataFrame(rows); r.to_csv(out, index=False)
order = ["null", "null2", "null3", "const", "const2", "const3", "eras", "eras2", "eras3"]
pd.set_option("display.width", 220)
print(r[["stat", "variant", "threshold", "real", "beyond", "p_sim"]].round(3).to_string(index=False))
print("\npass rates (above the threshold in the predicted direction)")
print(r.set_index("stat")[[f"{w}_pass" for w in order if f"{w}_pass" in r]].round(3).to_string())
print("\nmeans"); print(r.set_index("stat")[[f"{w}_mean" for w in order if f"{w}_mean" in r]].round(3).to_string())
