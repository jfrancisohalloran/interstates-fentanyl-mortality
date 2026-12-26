"""Market access and courier-hub accessibility from the county-to-county travel-time
matrix (FAF4 road network, computed on a cluster; network.npz from 06_merge.py).

Market access (Donaldson and Hornbeck 2016; Harris 1954): MA_i = sum_{j != i} pop_j *
exp(-t_ij / tau). It measures how cheaply a county reaches everyone else, with
distribution effort expressed as travel time. Own population is excluded, so MA is not
simply county size. tau = 60, 180 and 540 minutes (local, regional, national reach).

Courier and mail gateways (county of the facility; travel time from every county):
  express air hubs: FedEx World Hub, Memphis (Shelby TN); UPS Worldport, Louisville
  (Jefferson KY); DHL Americas hub, CVG (Boone KY).
  CBP international mail facilities, mainland: JFK (Queens NY), Chicago O'Hare (Cook IL),
  Miami (Miami-Dade FL), Los Angeles (Los Angeles CA), San Francisco (San Mateo CA).
Usage: python3 20_market_access.py OUT_DIR
"""
import sys, os
import numpy as np, pandas as pd

O = sys.argv[1]
n = np.load(os.path.join(O, 'network.npz'), allow_pickle=True)
g = np.load(os.path.join(O, 'graph.npz'), allow_pickle=True)
fips = n['c_fips']
T = n['T'].astype(float)
T = (T + T.T) / 2
pop = g['c_pop'].astype(float)
idx = {f: i for i, f in enumerate(fips)}

out = pd.DataFrame(index=pd.Index(fips, name='fips'))
off = ~np.eye(len(fips), dtype=bool)
for tau in (60, 180, 540):
    K = np.exp(-T / tau) * off
    out[f'market_access_{tau}'] = K @ pop
HUBS = {'fedex_memphis': 47157, 'ups_louisville': 21111, 'dhl_cvg': 21015}
IMF = {'imf_jfk': 36081, 'imf_chicago': 17031, 'imf_miami': 12086, 'imf_la': 6037, 'imf_sf': 6081}
for k, f in {**HUBS, **IMF}.items():
    out[f'tt_{k}'] = T[:, idx[f]]
out['tt_express_hub'] = out[[f'tt_{k}' for k in HUBS]].min(axis=1)
out['tt_mail_facility'] = out[[f'tt_{k}' for k in IMF]].min(axis=1)
out.to_csv(os.path.join(O, 'market_access.csv'))

a = pd.read_csv(os.path.join(O, 'county_analysis.csv'), index_col='fips')
c = pd.concat([np.log(out[['market_access_60', 'market_access_180', 'market_access_540']]),
               np.log1p(out[['tt_express_hub', 'tt_mail_facility']]),
               a[['interstate_density_log', 'f3_gravity_btw', 'f1_border_flow']],
               np.log(a.area_km2).rename('log_area')], axis=1)
c['log_pop'] = np.log(pop)
print(out.describe().T.round(1).to_string())
print(c.corr().round(2).to_string())
