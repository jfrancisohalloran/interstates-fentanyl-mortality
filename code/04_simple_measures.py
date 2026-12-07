"""County infrastructure densities: interstate km, rail km (placebo), FAF 2012 truck VMT.
Usage: python3 04_simple_measures.py DATA_DIR OUT_DIR
"""
import sys, os
import numpy as np, pandas as pd, geopandas as gpd

D, O = sys.argv[1], sys.argv[2]
base = pd.read_csv(os.path.join(O, 'county_base.csv'), index_col='fips')
g = np.load(os.path.join(O, 'graph.npz'), allow_pickle=True)

e = pd.DataFrame({'fips': g['fips'], 'km': g['km'], 'inter': g['interstate'],
                  'tvmt': g['tvmt'], 'aadtt': g['aadtt']})
e.loc[e.fips == 46102, 'fips'] = 46113
m = pd.DataFrame(index=base.index)
m['interstate_km'] = e[e.inter == 1].groupby('fips').km.sum().reindex(m.index).fillna(0)
m['truck_vmt'] = e.groupby('fips').tvmt.sum().reindex(m.index).fillna(0)
m['truck_aadt_max'] = e.groupby('fips').aadtt.max().reindex(m.index).fillna(0)

cty = gpd.read_file(f"zip://{os.path.join(D, 'cb_2015_us_county_500k.zip')}")
cty['fips'] = cty.GEOID.astype(int)
cty.loc[cty.fips == 46102, 'fips'] = 46113
cty = cty[cty.fips.isin(base.index)].to_crs(5070)[['fips', 'geometry']]
rail = gpd.read_file(f"zip://{os.path.join(D, 'tl_2015_us_rails.zip')}").to_crs(5070)
pieces = gpd.overlay(rail[['geometry']], cty, how='intersection', keep_geom_type=True)
m['rail_km'] = (pieces.length / 1000).groupby(pieces.fips).sum().reindex(m.index).fillna(0)

a = base.area_km2
m['interstate_present'] = (m.interstate_km > 0).astype(int)
m['interstate_density'] = m.interstate_km / a * 100          # km per 100 km2
m['rail_present'] = (m.rail_km > 0).astype(int)
m['rail_density'] = m.rail_km / a * 100
m['truck_vmt_density_log'] = np.log1p(m.truck_vmt / a)        # truck-miles per km2 per day
print(m.describe().T.round(2))
m.to_csv(os.path.join(O, 'county_simple.csv'))
