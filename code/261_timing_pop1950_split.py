"""Splits code/260's interstate timing slope with 1950 size into the part that runs through counties' growth since 1950 and the
rest, and gauges how much of it the counting noise on today's counts could make.

On the timed counties with a 1950 count, within states:
  total         take-off on log 1950 population and interstate density (code/260's row)
  growth        log population today on log 1950 population and interstate density: extra growth per SD
  direct        take-off on log population today, log 1950 population and interstate density
  through_size  growth x the slope on today's size given 1950 size (total = direct + through_size, exactly in OLS)
  noise_part    growth x the slope on today's size in code/127's zero-effect worlds ('same', lag 2:
                -0.146 at 25% of peak, -0.117 at 50%; out/halfyear/timing_variance_sim.csv, b_logpop)
  total_noise_removed  the total with that noise slope taken out of take-off first, with its SE

Usage (repo root):  python -I code/261_timing_pop1950_split.py data/pop1950/cencounts.csv out/halfyear/timing_pop1950_split.csv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("p", ROOT / "code" / "260_timing_pop1950.py")
p = importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
NOISE = {.25: -0.146, .5: -0.117}


def main(cen, out):
    W = p.load_wonder()
    c = pd.read_csv(cen, dtype={"fips": str})
    c = c[~c.fips.str.endswith("000") & ~c.fips.str.contains(r"\.")].assign(fips=lambda d: d.fips.astype(int)).set_index("fips")
    l50 = np.log(pd.to_numeric(pd.Series(W["fips"]).replace(p.RECODE).map(c.pop1950), errors="coerce").to_numpy(float))
    lp, iz = np.log(W["pop"]), W["interstate"]
    rows = []
    for Q in (.25, .5):
        T, _, _ = p.tv.timing(W, Q, 10)
        k = np.isfinite(T) & np.isfinite(l50)
        growth = p.ols(W, lp, np.column_stack([l50, iz]), ["l50", "iz"], k, "", "")[1]["b"]
        tot = p.ols(W, T, np.column_stack([l50, iz]), ["l50", "iz"], k, "", "")[1]
        both = p.ols(W, T, np.column_stack([lp, l50, iz]), ["lp", "l50", "iz"], k, "", "")
        adj = p.ols(W, T - NOISE[Q] * lp, np.column_stack([l50, iz]), ["l50", "iz"], k, "", "")[1]
        rows.append(dict(q=Q, n=int(k.sum()), total=tot["b"], total_se=tot["se"], growth_per_sd=growth, b_today_given_1950=both[0]["b"],
                         direct=both[2]["b"], direct_se=both[2]["se"], through_size=growth * both[0]["b"], share_through_size=growth * both[0]["b"] / tot["b"],
                         noise_part=growth * NOISE[Q], total_noise_removed=adj["b"], total_noise_removed_se=adj["se"]))
    r = pd.DataFrame(rows); r.to_csv(out, index=False)
    pd.set_option("display.width", 220); print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:3])
