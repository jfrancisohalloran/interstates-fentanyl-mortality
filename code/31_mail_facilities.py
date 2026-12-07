"""Closeness to CBP international mail facilities, using the verified list.

DHS OIG-23-48 (Sept 2023) names CBP's international mail facilities: Chicago,
Honolulu, Los Angeles, Miami, Newark, JFK (New York), San Juan, St. Thomas, and San
Francisco (USPS closure by March 2022). In the lower 48 that leaves six: JFK (Queens
NY), Newark (Essex NJ), Chicago O'Hare (Cook IL), Miami (Miami-Dade FL), Los Angeles
(Los Angeles CA) and San Francisco (San Mateo CA). The measure is static, with San
Francisco kept for all years; the 2022 closure is a known simplification.
Express air hubs, for the STOP Act comparison: FedEx Memphis (Shelby TN), UPS
Louisville (Jefferson KY), DHL CVG (Boone KY).
Output: mail6_near and hub_near, each the negative standardized log travel time to
the nearest facility, so higher means closer.
Usage: python3 31_mail_facilities.py OUT_DIR
"""
import sys, os
import numpy as np, pandas as pd

O = sys.argv[1]
n = np.load(os.path.join(O, 'network.npz'), allow_pickle=True)
fips = n['c_fips']; T = n['T'].astype(float); T = (T + T.T) / 2
idx = {f: i for i, f in enumerate(fips)}
IMF = {'jfk': 36081, 'newark': 34013, 'chicago': 17031, 'miami': 12086, 'los_angeles': 6037, 'san_francisco': 6081}
HUB = {'fedex_memphis': 47157, 'ups_louisville': 21111, 'dhl_cvg': 21015}
tt_mail = T[:, [idx[f] for f in IMF.values()]].min(axis=1)
tt_hub = T[:, [idx[f] for f in HUB.values()]].min(axis=1)
z = lambda x: (x - x.mean()) / x.std()
out = pd.DataFrame({'fips': fips, 'tt_mail6': tt_mail, 'tt_hub': tt_hub,
                    'mail6_near': -z(np.log1p(tt_mail)), 'hub_near': -z(np.log1p(tt_hub))})
old = pd.read_csv(os.path.join(O, 'market_access.csv'))
print('corr with 5-facility measure:', np.corrcoef(out.tt_mail6, old.tt_mail_facility)[0, 1].round(3),
      '| counties whose nearest facility is Newark:', int((T[:, idx[34013]] == tt_mail).sum()))
out.to_csv(os.path.join(O, 'mail_facilities.csv'), index=False)
