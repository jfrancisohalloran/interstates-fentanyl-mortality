"""Merge the market-access runs (30_ma_scenarios.py) into per-scenario gains.

Each opening's gain is measured on the network as it stood when the road opened:
  A  I-69 Sections 1-3   log MA(base)     - log MA(A_before)   from 2013
  B  I-69 Section 4      log MA(B_after)  - log MA(base)       from 2016
  C  I-69 Section 5      log MA(BC_after) - log MA(B_after)    from 2019
  D  SR-840 final        log MA(D_after)  - log MA(base)       from 2013
  E  I-485 final         log MA(E_after)  - log MA(base)       from 2015
Gains are non-negative by construction, since adding road can only shorten trips.
Usage: python3 33_ma_scenarios_merge.py MA_DIR OUT_DIR
"""
import sys, os, glob
import numpy as np, pandas as pd

M, O = sys.argv[1:3]
g = np.load(os.path.join(O, 'graph.npz'), allow_pickle=True)
fips = g['c_fips']; nc = len(fips)
nets = {}
for net in ['base', 'A_before', 'B_after', 'BC_after', 'D_after', 'E_after']:
    files = sorted(glob.glob(os.path.join(M, f'ma_{net}_*.npz')))
    MA = np.full((nc, 3), np.nan)
    for f in files:
        x = np.load(f); MA[x['origins']] = x['MA']
    assert not np.isnan(MA).any(), f'{net}: missing origins ({len(files)} chunk files)'
    nets[net] = np.log(MA)
SC = {'A_I69_S1-3': ('base', 'A_before', 2013), 'B_I69_S4_new': ('B_after', 'base', 2016),
      'C_I69_S5_upgrade': ('BC_after', 'B_after', 2019), 'D_SR840_final': ('D_after', 'base', 2013),
      'E_I485_final': ('E_after', 'base', 2015)}
rows = []
for name, (after, before, start) in SC.items():
    d = nets[after] - nets[before]
    assert d.min() > -1e-9, f'{name}: negative gain {d.min()}'
    rows.append(pd.DataFrame({'fips': fips, 'scenario': name, 'start': start, 'dlogMA60': d[:, 0],
                              'dlogMA180': d[:, 1], 'dlogMA540': d[:, 2]}))
out = pd.concat(rows)
out.to_csv(os.path.join(O, 'ma_scenarios.csv'), index=False)
for name, d in out.groupby('scenario'):
    top = d.nlargest(5, 'dlogMA180')
    print(f"{name}: counties with gain > 0.1% = {(d.dlogMA180 > 0.001).sum()}, > 1% = {(d.dlogMA180 > 0.01).sum()}, "
          f"max = {100 * d.dlogMA180.max():.2f}%  top: {list(zip(top.fips, (100 * top.dlogMA180).round(2)))}")
