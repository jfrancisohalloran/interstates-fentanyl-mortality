"""Merge the SLURM array outputs into one network.npz, and validate the routing
model: simulated edge flows (F3, generic gravity) against observed 2012 AADT.
Usage: python3 06_merge.py NET_DIR GRAPH_NPZ OUT_NPZ
"""
import sys, glob
import numpy as np
from scipy.stats import spearmanr

net_dir, gpath, out = sys.argv[1:4]
files = sorted(glob.glob(f'{net_dir}/net_*.npz'))
g = np.load(gpath, allow_pickle=True)
nc = len(g['c_fips'])
T = np.zeros((nc, nc), dtype=np.float32)
f3 = ef3 = None
for f in files:
    x = np.load(f)
    T[x['chunk']] = x['T']
    f3 = x['f3'] if f3 is None else f3 + x['f3']
    ef3 = x['ef3'] if ef3 is None else ef3 + x['ef3']
    if f.endswith('net_000.npz'):
        t0 = {k: x[k] for k in x.files if k not in ('f3', 'ef3', 'T', 'chunk')}
assert (T > 0).sum(1).min() > 0, 'missing origins'
print(f'{len(files)} task files; T complete; asymmetry median {np.median(np.abs(T - T.T)):.2f} min')

aadt = g['aadt'].astype(float)
ok = np.isfinite(aadt) & (aadt > 0)
for k, tau in enumerate([60, 180, 540]):
    r = spearmanr(ef3[ok, k], aadt[ok]).correlation
    print(f'F3 tau={tau}: Spearman(simulated edge flow, observed AADT 2012) = {r:.2f}')
for name in ('ef1', 'ef2'):
    r = spearmanr(t0[name][ok, 1], g['aadtt'].astype(float)[ok]).correlation
    print(f'{name.upper()[1:]} tau=540: Spearman(edge flow, observed truck AADT) = {r:.2f}')
np.savez_compressed(out, T=T, f3=f3, ef3=ef3, c_fips=g['c_fips'], **t0)
