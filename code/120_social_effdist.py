"""Test 4 (SCOPING_theory_tests.md): social effective distance, as a diagnostic. Does fentanyl's arrival rise more nearly
in a straight line with effective distance (Brockmann-Helbing) on the Facebook-tie network than on the road network,
and where is the origin in social space?

Onsets: the size-robust onset years (onset13r, counties of 20,000+; 85_onsets.py). Networks and effective distances from
the candidate seeds: 110_spread_sim.py's prep (data/spread/sim_networks.npz). Statistics as in 110's stat(): the best
seed's Spearman rho and linear R^2 on each network, their social-minus-road differences, and the same within states.
The real values are placed among 110's simulated worlds (data/spread_sim/*.csv: spread by arrival only, by size, along
roads, Facebook ties, commuting or migration; 500 replicates each): for each world, the share of replicates at or above
the real value. The design check found the social-minus-road difference separates road-driven spread from everything
else but cannot single out social spread. Also listed: the ten best seeds on each network.
Writes out/halfyear/social_effdist.csv (statistics and percentiles) and social_effdist_seeds.csv.
Usage (repo root):  python -I code/120_social_effdist.py
"""
import glob
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("s110", ROOT / "code" / "110_spread_sim.py")
s110 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s110)
z = s110.load(ROOT / "data" / "spread" / "sim_networks.npz")
on = pd.read_csv(ROOT / "data" / "spread" / "onset.csv").set_index("fips").reindex(z["fips"]).onset13r.fillna(2025).to_numpy()
k = np.flatnonzero(z["pop"] >= 20000)
real = s110.stat(z, on, k)

sims = pd.concat([pd.read_csv(f, keep_default_na=False) for f in glob.glob(str(ROOT / "data" / "spread_sim" / "*.csv"))])
STATS = ["rho_road", "rho_social", "r2_road", "r2_social", "D_rho", "D_r2", "D_rho_within", "D_r2_within"]
rows = []
for s in STATS:
    r = dict(stat=s, real=real[s])
    for w, g in sims.groupby("world"):
        r[f"{w}_mean"] = g[s].mean(); r[f"{w}_share_at_or_above_real"] = (g[s] >= real[s]).mean()
    rows.append(r)
out = pd.DataFrame(rows)
out.to_csv(ROOT / "out" / "halfyear" / "social_effdist.csv", index=False)

cen = pd.read_csv(ROOT / "data" / "raw" / "cenpop2010.txt", dtype={"STATEFP": str, "COUNTYFP": str}, encoding="latin-1")
name = dict(zip((cen.STATEFP + cen.COUNTYFP).astype(int), cen.COUNAME + ", " + cen.STNAME))
ry = pd.Series(on[k]).rank().to_numpy(); ry = (ry - ry.mean()) / ry.std()
seeds = []
for net in ("social", "road"):
    D = z[f"D_{net}"][:, k].astype(float); D[~np.isfinite(D)] = np.nan
    rx = pd.DataFrame(D.T).rank().to_numpy().T
    rx = (rx - np.nanmean(rx, 1, keepdims=True)) / np.nanstd(rx, 1, keepdims=True)
    rho = np.nanmean(rx * ry[None, :], axis=1)
    for rank, i in enumerate(np.argsort(-np.nan_to_num(rho, nan=-9))[:10], 1):
        f = int(z["fips"][z["cand"][i]])
        seeds.append(dict(network=net, rank=rank, fips=f, county=name.get(f, ""), rho=rho[i]))
pd.DataFrame(seeds).to_csv(ROOT / "out" / "halfyear" / "social_effdist_seeds.csv", index=False)

pd.set_option("display.width", 220)
print({s: round(real[s], 3) for s in STATS})
print(out[["stat", "real"] + [c for c in out.columns if c.endswith("_share_at_or_above_real")]].round(3).to_string(index=False))
print(pd.DataFrame(seeds).round(3).to_string(index=False))
