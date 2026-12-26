"""Section 35: does the shift-and-scale fit (103_unsup_shift_scale.py) separate earlier from deeper? Its simulations
(SIM_DIR/sim_WORLD_LAG.csv, from 103's sim mode): worlds null, lead (connected places take off 0.5 years
earlier per SD of interstate density), later (0.5 years later), deep (plateau 12% higher per SD), shallow (12% lower)
and size (0.5 years earlier per SD of log population), with take-off 1, 2 and 3 years after the arrival date.
For each set of sources (as in 103) and grouping, the mean over its sources of the shift (years) and of the log scale;
thresholds are the null world's 5th and 95th percentiles, the most extreme over the three timings. Reported: each
world's mean, and the share of replicates beyond each threshold (earlier, later, deeper, shallower).
Usage (repo root):  python -I code/111_shift_scale_sims.py SIM_DIR OUT_CSV
"""
import glob
import sys

import numpy as np
import pandas as pd

sim, out = sys.argv[1:3]
SETS = {"ZIP areas within a county": ["Cook", "SanDiego", "Marion", "Allegheny", "Milwaukee", "Cuyahoga", "Pima"],
        "counties and towns across a state": ["TN", "VA", "CT"], "supply: Indiana labs": ["INlab"]}
d = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=[""]) for f in glob.glob(f"{sim}/sim_*.csv")], ignore_index=True)
rows = []
for name, srcs in SETS.items():
    m = d[d.source.isin(srcs)].groupby(["world", "lag", "rep", "grouping"])[["shift", "log_scale"]].mean().reset_index()
    for g, x in m.groupby("grouping"):
        nul = x[x.world == "null"]
        th = {v: (nul.groupby("lag")[v].quantile(.05).min(), nul.groupby("lag")[v].quantile(.95).max()) for v in ("shift", "log_scale")}
        for (w, lag), h in x.groupby(["world", "lag"]):
            rows.append(dict(set=name, grouping=g, world=w, lag=lag, reps=len(h), mean_shift=h["shift"].mean(),
                             mean_scale=np.exp(h.log_scale.mean()), earlier=(h["shift"] > th["shift"][1]).mean(),
                             later=(h["shift"] < th["shift"][0]).mean(), deeper=(h.log_scale > th["log_scale"][1]).mean(),
                             shallower=(h.log_scale < th["log_scale"][0]).mean(), shift_hi=th["shift"][1], shift_lo=th["shift"][0],
                             scale_hi=np.exp(th["log_scale"][1]), scale_lo=np.exp(th["log_scale"][0])))
r = pd.DataFrame(rows)
r.to_csv(out, index=False)
pd.set_option("display.width", 220)
for (s, g), x in r.groupby(["set", "grouping"], sort=False):
    print(f"\n{s}, {g}: earlier if shift > {x.shift_hi.iloc[0]:+.2f}, deeper if scale > {x.scale_hi.iloc[0]:.2f}")
    print(x[["world", "lag", "mean_shift", "mean_scale", "earlier", "later", "deeper", "shallower"]].round(3).to_string(index=False))
