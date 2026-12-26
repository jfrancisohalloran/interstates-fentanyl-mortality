"""Regional-market fentanyl exposure (section 15).

For county c and state s, the market weight is the travel-time-discounted population
of s's counties reachable from c:
    w_cs  proportional to  sum_{j in s} pop_j * exp(-t_cj / tau),  normalized over s.
Times come from the FAF4 county-to-county matrix (network.npz); pop is 2010 county
population; the county itself is included (t = 0). Exposure in year t is
    E_ct = sum_s w_cs * share_st,
where share_st is the NFLIS DQS fentanyl share of drug reports (%), from
nflis_dqs_state_year.csv. Also written: the cross-border part sum_{s != own} w_cs share_st,
the own-state weight, and the own-state share.
Usage: python3 35_regional_exposure.py OUT_DIR
"""
import sys, os
import numpy as np, pandas as pd

O = sys.argv[1]
n = np.load(os.path.join(O, 'network.npz'), allow_pickle=True)
g = np.load(os.path.join(O, 'graph.npz'), allow_pickle=True)
fips = n['c_fips']; T = n['T'].astype(float); T = (T + T.T) / 2
pop = g['c_pop'].astype(float)
st = fips // 1000
states = np.unique(st); sidx = {s: i for i, s in enumerate(states)}
S = np.zeros((len(fips), len(states))); S[np.arange(len(fips)), [sidx[s] for s in st]] = 1
own = S.astype(bool)

q = pd.read_csv(os.path.join(O, 'nflis_dqs_state_year.csv'))
q = q[q.st_fips.isin(states)]
years = np.arange(2011, 2025)
share = q.pivot_table(index='st_fips', columns='year', values='share').reindex(index=states, columns=years)
assert not share.isna().any().any(), 'missing state-year shares'
share = share.values                                  # states x years, in %

rows = []
for tau in (60, 120, 240):
    A = np.exp(-T / tau)                               # includes own county (t = 0)
    W = A @ (pop[:, None] * S)                         # counties x states
    W = W / W.sum(1, keepdims=True)
    E = W @ share                                      # counties x years
    Eo = (W * ~own) @ share
    wown = (W * own).sum(1)
    rows.append(pd.DataFrame({'fips': np.repeat(fips, len(years)), 'year': np.tile(years, len(fips)),
                              f'E{tau}': E.ravel(), f'Eother{tau}': Eo.ravel(), f'wown{tau}': np.repeat(wown, len(years))}))
out = rows[0]
for r in rows[1:]:
    out = out.merge(r, on=['fips', 'year'])
out['own_share'] = (S @ share).ravel()
arr = out[out.E120 >= 1].groupby('fips').year.min().rename('county_arrival')
out = out.merge(arr, on='fips', how='left')
out.to_csv(os.path.join(O, 'regional_exposure.csv'), index=False)

w = out.drop_duplicates('fips')
print('own-state weight (tau=120): median %.3f, 10th pct %.3f; counties with own weight < 0.8: %d'
      % (w.wown120.median(), w.wown120.quantile(.1), (w.wown120 < 0.8).sum()))
d = out.assign(gap=out.E120 - out.own_share)
print('E120 minus own-state share, percentage points: |gap| > 2 in %.1f%% of county-years; max %.1f'
      % (100 * (d.gap.abs() > 2).mean(), d.gap.abs().max()))
print('county arrival (E120 >= 1%):', out.drop_duplicates('fips').county_arrival.value_counts().sort_index().to_dict())
print('corr(E120, own_share) = %.3f' % np.corrcoef(out.E120, out.own_share)[0, 1])
