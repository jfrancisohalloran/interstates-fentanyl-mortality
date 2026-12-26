"""An approximation of Model 3 of an earlier county study of drug deaths, then transportation and network blocks.

For each model: added coefficients, state (level-2) and county (level-1) variance,
AIC (ML fit), and Moran's I of the residuals under two neighbour definitions:
queen contiguity and road travel time (counties within 2 hours, weights
exp(-t/60)). Moran's I is computed on conditional residuals (state effect removed),
so it measures clustering the state random intercept does not absorb.
Usage: python3 05_models.py OUT_DIR
"""
import sys, os, warnings
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from scipy.sparse import csr_matrix

warnings.filterwarnings('ignore')
O = sys.argv[1]
rng = np.random.default_rng(2019)

d = pd.read_csv(os.path.join(O, 'county_base.csv'), index_col='fips')
d = d.join(pd.read_csv(os.path.join(O, 'county_simple.csv'), index_col='fips'))
n = np.load(os.path.join(O, 'network.npz'), allow_pickle=True)
assert np.array_equal(n['c_fips'], d.index.values)
for k in ['tt_poe', 'tt_hub', 'tt_interstate', 'tt_seaport']:
    d[k + '_log'] = np.log1p(n[k])
z = lambda s: (s - s.mean()) / s.std()
d['poe_access'] = z(np.log(n['poe_access_540']))
d['seaport_access'] = z(np.log(n['seaport_access']))
d['f1_border_flow'] = z(np.log1p(n['f1'][:, 1]))
d['f2_hub_flow'] = z(np.log1p(n['f2'][:, 1]))
d['f3_gravity_btw'] = z(np.log1p(n['f3'][:, 1]))
d['interstate_density_log'] = np.log1p(d.interstate_density)
d['rail_density_log'] = np.log1p(d.rail_density)

# ---- spatial weights ---------------------------------------------------------------
idx = {f: i for i, f in enumerate(d.index)}
nb = pd.read_csv(os.path.join(O, 'neighbours_queen.csv'))
Wq = csr_matrix((np.ones(len(nb)), (nb.i.map(idx), nb.j.map(idx))), shape=(len(d),) * 2)
T = n['T']
T = (T + T.T) / 2
Wr = np.where((T <= 120) & (T > 0), np.exp(-T / 60), 0)
Wr = csr_matrix(Wr)
def rowstd(W):
    s = np.asarray(W.sum(1)).ravel(); s[s == 0] = 1
    return csr_matrix(W.multiply(1 / s[:, None]))
Wq, Wr = rowstd(Wq), rowstd(Wr)

def moran(e, W, nperm=499):
    e = e - e.mean()
    I = e @ (W @ e) / (e @ e)
    perm = np.array([(p := rng.permutation(e)) @ (W @ p) / (e @ e) for _ in range(nperm)])
    return I, (I - perm.mean()) / perm.std()

BASE = ('dr ~ C(urbrur, Treatment("lg_metro")) + econ_distress + fam_distress'
        ' + C(labor, Treatment("nonspec")) + poploss + rx_log + rx_nbr_log + rx_missing'
        ' + fentanyl + age65_pct + nhw_pct + vet_pct')
BLOCKS = {
    'M3 (base)': [],
    '+ interstate': ['tt_interstate_log', 'interstate_density_log'],
    '+ border ports': ['tt_poe_log', 'poe_access'],
    '+ hubs': ['tt_hub_log'],
    '+ seaports': ['tt_seaport_log', 'seaport_access'],
    '+ truck VMT': ['truck_vmt_density_log'],
    '+ rail (placebo)': ['rail_density_log'],
    '+ F1 border flow': ['f1_border_flow'],
    '+ F2 hub flow': ['f2_hub_flow'],
    '+ F3 gravity btw': ['f3_gravity_btw'],
    '+ F1 + F3': ['f1_border_flow', 'f3_gravity_btw'],
    'All': ['tt_interstate_log', 'interstate_density_log', 'tt_poe_log', 'poe_access',
            'tt_hub_log', 'tt_seaport_log', 'seaport_access', 'truck_vmt_density_log',
            'rail_density_log', 'f1_border_flow', 'f2_hub_flow', 'f3_gravity_btw'],
}

def fit(rhs, reml=True):
    f = BASE + ''.join(' + ' + v for v in rhs)
    return smf.mixedlm(f, d, groups=d.st).fit(reml=reml, method='lbfgs')

empty = smf.mixedlm('dr ~ 1', d, groups=d.st).fit(reml=True)
icc = empty.cov_re.iloc[0, 0] / (empty.cov_re.iloc[0, 0] + empty.scale)
I0q, z0q = moran(d.dr.values, Wq); I0r, z0r = moran(d.dr.values, Wr)
print(f'Empty model: ICC {icc:.3f}  state var {empty.cov_re.iloc[0,0]:.2f}  county var {empty.scale:.2f}')
print(f'Outcome Moran I: queen {I0q:.3f} (z {z0q:.1f})  road {I0r:.3f} (z {z0r:.1f})\n')

rows, coefs = [], []
for name, rhs in BLOCKS.items():
    m = fit(rhs)
    ml = fit(rhs, reml=False)
    resid = d.dr.values - m.fittedvalues.values   # conditional: net of state BLUP
    Iq, zq = moran(resid, Wq); Ir, zr = moran(resid, Wr)
    rows.append(dict(model=name, state_var=m.cov_re.iloc[0, 0], county_var=m.scale,
                     AIC=ml.aic, moran_queen=Iq, z_queen=zq, moran_road=Ir, z_road=zr))
    for v in rhs:
        coefs.append(dict(model=name, term=v, b=m.params[v], se=m.bse[v], p=m.pvalues[v]))
    if name == 'M3 (base)':
        m3 = m
        print(m.summary().tables[1].round(3).to_string(), '\n')

R = pd.DataFrame(rows).set_index('model')
C = pd.DataFrame(coefs)
pd.set_option('display.width', 200)
print(R.round(3).to_string(), '\n')
print(C.round(3).to_string(index=False))
R.to_csv(os.path.join(O, 'model_summary.csv'))
C.to_csv(os.path.join(O, 'model_coefs.csv'), index=False)
d.to_csv(os.path.join(O, 'county_analysis.csv'))
print('\nCorrelations among network measures:')
print(d[['tt_interstate_log', 'tt_poe_log', 'tt_hub_log', 'truck_vmt_density_log', 'rail_density_log',
         'f1_border_flow', 'f2_hub_flow', 'f3_gravity_btw', 'econ_distress']].corr().round(2).to_string())
