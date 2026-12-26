"""HIDTA Domestic Highway Enforcement (DHE) corridor measures (section 22).
Corridor routes from the DHE map legend; FAF4 links are assigned to counties by STFIPS/CTFIPS,
as in the main interstate measure (04). Also assigns each county to its nearest corridor
(from the 2010 population-weighted centroid), the corridor x Census region segment, and
k-means baselines of the same centroids.
Usage: python3 44_dhe_corridors.py DATA_DIR OUT_DIR
"""
import sys, os
import numpy as np, pandas as pd, geopandas as gpd, pyogrio
from scipy.cluster.vq import kmeans2

D, O = sys.argv[1], sys.argv[2]
CORRIDORS = {'A': {10, 20, 40, 85}, 'B': {70, 80}, 'C': {90, 94, 84, 82}, 'D': {5},
             'E': {25}, 'F': {35, 44, 45, 55, 29}, 'G': {75, 69, 22}, 'H': {95}}
A_WEST = {6, 32, 4, 35, 48, 40, 5, 22}          # CA NV AZ NM TX OK AR LA
REGION = {**{s: 'NE' for s in (9, 23, 25, 33, 44, 50, 34, 36, 42)},
          **{s: 'MW' for s in (17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46)},
          **{s: 'S' for s in (10, 11, 12, 13, 24, 37, 45, 51, 54, 1, 21, 28, 47, 5, 22, 40, 48)},
          **{s: 'W' for s in (4, 8, 16, 30, 32, 35, 49, 56, 6, 41, 53)}}

net = pyogrio.read_dataframe(os.path.join(D, 'faf4', 'FAF4.shp'),
                             columns=['SIGNT1', 'SIGNN1', 'STFIPS', 'CTFIPS', 'STATUS', 'KM'])
net = net[net.STFIPS.between(1, 56) & ~net.STFIPS.isin([2, 15]) & (net.STATUS == 1)].to_crs(5070)
net['fips'] = (net.STFIPS * 1000 + net.CTFIPS).replace({46102: 46113})
num = pd.to_numeric(net.SIGNN1.astype(str).str.extract(r'^(\d+)')[0], errors='coerce')
inter = net.SIGNT1 == 'I'
lat = net.geometry.centroid.to_crs(4326).y

net['corridor'] = None
for c, routes in CORRIDORS.items():
    net.loc[inter & num.isin(routes), 'corridor'] = c
net.loc[inter & (num == 15), 'corridor'] = np.where(lat[inter & (num == 15)] < 35.0, 'A', 'B')
net.loc[(net.SIGNT1 == 'S') & (num == 99) & (net.STFIPS == 6), 'corridor'] = 'D'     # CA-99
net.loc[net.corridor == 'A', 'corridor'] = np.where(net.STFIPS[net.corridor == 'A'].isin(A_WEST), 'A_W', 'A_E')
net['kind'] = np.select([net.corridor.notna(), inter & (num < 100), inter], ['dhe', 'non', 'aux'], None)
print('km by kind:', net.groupby('kind').KM.sum().round().to_dict(),
      '| interstate links with no route number (counted as aux):', round(net.KM[inter & num.isna()].sum(), 1), 'km',
      '| CA-99:', round(net.KM[(net.SIGNT1 == 'S') & (num == 99) & (net.STFIPS == 6)].sum()), 'km')

base = pd.read_csv(os.path.join(O, 'county_base.csv'), index_col='fips')
simple = pd.read_csv(os.path.join(O, 'county_simple.csv'), index_col='fips')
m = pd.DataFrame(index=base.index)
for k in ('dhe', 'non', 'aux'):
    m[f'{k}_km'] = net[net.kind == k].groupby('fips').KM.sum().reindex(m.index).fillna(0)
for c in ('A_W', 'A_E', 'B', 'C', 'D', 'E', 'F', 'G', 'H'):
    m[f'km_{c}'] = net[net.corridor == c].groupby('fips').KM.sum().reindex(m.index).fillna(0)
m['ca99_km'] = net[(net.SIGNT1 == 'S') & (num == 99) & (net.STFIPS == 6)].groupby('fips').KM.sum().reindex(m.index).fillna(0)
tot = m.dhe_km - m.ca99_km + m.non_km + m.aux_km
print('check against main interstate km: corr', round(np.corrcoef(tot, simple.interstate_km.reindex(m.index))[0, 1], 5),
      '| max abs diff', round((tot - simple.interstate_km.reindex(m.index)).abs().max(), 3))
m['area_km2'] = base.area_km2
m['presence'] = np.select([m.dhe_km > 0, m.non_km + m.aux_km > 0], ['dhe', 'non_only'], 'none')
print(m.presence.value_counts().to_dict())

# nearest corridor from the population-weighted centroid
cp = pd.read_csv(os.path.join(D, 'cenpop2010.txt'), dtype={'STATEFP': int, 'COUNTYFP': int}, encoding='latin-1')
cp['fips'] = (cp.STATEFP * 1000 + cp.COUNTYFP).replace({46102: 46113})
cp = cp.set_index('fips').reindex(m.index)
pts = gpd.GeoDataFrame(index=m.index, geometry=gpd.points_from_xy(cp.LONGITUDE, cp.LATITUDE), crs=4326).to_crs(5070)
links = net[net.corridor.notna()][['corridor', 'geometry']].reset_index(drop=True)
near = gpd.sjoin_nearest(pts.reset_index(), links, how='left', distance_col='dist_m')
near = near.sort_values('dist_m').drop_duplicates('fips').set_index('fips').reindex(m.index)
m['corridor'] = near.corridor
m['dist_corridor_km'] = (near.dist_m / 1000).round(2)
m['region'] = (m.index // 1000).map(REGION)
m['segment'] = m.corridor + '_' + m.region
size = m.segment.value_counts()
seg_corr = m.groupby('segment').corridor.first()
for seg in size[size < 10].index:            # small cells join the largest cell of the same corridor
    same = [s for s in size.index if seg_corr[s] == seg_corr[seg] and size[s] >= 10]
    if same:
        m.loc[m.segment == seg, 'segment'] = size[same].idxmax()
K = m.segment.nunique()
print('segments:', K, '| counties per segment:', m.segment.value_counts().to_dict())

# k-means baselines: same K as segments, and K = 49 (state units in the sample)
xy = np.column_stack([pts.geometry.x, pts.geometry.y]) / 1000
for k in (K, 49):
    for s in range(1, 21):
        _, lab = kmeans2(xy, k, minit='++', seed=s)
        m[f'km{k}_s{s}'] = lab
m['K_segments'] = K
m.to_csv(os.path.join(O, 'dhe_corridors.csv'))
print('wrote dhe_corridors.csv', m.shape)
