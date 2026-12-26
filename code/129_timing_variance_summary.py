"""Reads 127_timing_variance.py's real and simulated statistics and writes, for each set and rule, the within-state SD a
simulated world would need to match the real one: the sigma at which the simulated mean equals the real value (zero when the
real value is at or below the no-real-differences floor), the range of sigma whose 95% band holds the real value, and the
share between states once within is set to that sigma.
Writes out/halfyear/timing_variance_inversion.csv.
Usage (repo root):  python -I code/129_timing_variance_summary.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "out" / "halfyear"
R = pd.read_csv(OUT / "timing_variance_real.csv"); S = pd.read_csv(OUT / "timing_variance_sim.csv")
rows = []
for _, r in R[R.sd_within.notna()].iterrows():
    for kappa in (5., 20., np.inf):
        for lag in (2, 3):
            base = S[(S.set == r.set) & (S.q == r.q) & (S.minthr == r.minthr) & (S.kappa == kappa) & (S.lag == lag)]
            x = base[base.world == "sigma"]; same = base[base.world == "same"]
            w = x[x.stat == "sd_within"].sort_values("sigma").dropna(subset=["mean"])
            floor = w[w.sigma == 0].iloc[0]
            sig = np.interp(r.sd_within, w["mean"], w.sigma) if r.sd_within >= floor["mean"] else 0.
            ok = w[(w.lo <= r.sd_within) & (w.hi >= r.sd_within)].sigma
            rows.append(dict(set=r.set, q=r.q, minthr=r.minthr, kappa=kappa, lag=lag, n_real=r.n, n_sim=x[(x.stat == "n") & (x.sigma == 0)]["mean"].iloc[0],
                             sd_between_real=r.sd_between, sd_within_real=r.sd_within, within_floor=floor["mean"], within_floor_hi=floor["hi"], sigma_match=sig,
                             sigma_lo=ok.min() if len(ok) else np.nan, sigma_hi=ok.max() if len(ok) else np.nan, share_real=r.share_between,
                             share_corrected=r.sd_between ** 2 / (r.sd_between ** 2 + sig ** 2), share_no_within=x[(x.stat == "share_between") & (x.sigma == 0)]["mean"].iloc[0],
                             share_same=same[same.stat == "share_between"]["mean"].iloc[0], share_same_hi=same[same.stat == "share_between"]["hi"].iloc[0]))
pd.DataFrame(rows).to_csv(OUT / "timing_variance_inversion.csv", index=False)
print(pd.DataFrame(rows).round(2).to_string(index=False))
