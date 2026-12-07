"""County exposure to the 1947 National System of Interstate Highways plan.

Source: NBER "Transportation Economics in the 21st Century - Highway Data", 1947 U.S.
Interstate Highway Plan shapefile (Brinkman and Lin), 325 segments.
Measure: planned 1947 km per 100 km2 of county area (log1p, standardized) and an
indicator for any planned route through the county. The plan was drawn for 1940s
defence and commerce, decades before fentanyl, so it can stand in for today's
interstate density without reflecting drug markets.
Usage: python3 40_plan1947.py DATA_DIR OUT_DIR
"""
import sys, os, glob
import numpy as np, pandas as pd, geopandas as gpd

D, O = sys.argv[1:3]
plan = gpd.read_file(glob.glob(os.path.join(D, 'hwy1947', '*.shp'))[0]).to_crs(5070)
base = pd.read_csv(os.path.join(O, 'county_base.csv'), index_col='fips')
cty = gpd.read_file(f"zip://{os.path.join(D, 'cb_2015_us_county_500k.zip')}")
cty['fips'] = cty.GEOID.astype(int)
cty.loc[cty.fips == 46102, 'fips'] = 46113
cty = cty[cty.fips.isin(base.index)].to_crs(5070)[['fips', 'geometry']]
pieces = gpd.overlay(plan[['geometry']], cty, how='intersection', keep_geom_type=True)
km = (pieces.length / 1000).groupby(pieces.fips).sum().reindex(base.index).fillna(0)
out = pd.DataFrame(index=base.index)
out['plan1947_km'] = km
out['plan1947_density'] = km / base.area_km2 * 100
lg = np.log1p(out.plan1947_density)
out['plan47'] = (lg - lg.mean()) / lg.std()
out['plan47_any'] = (km > 0).astype(int)
simple = pd.read_csv(os.path.join(O, 'county_simple.csv'), index_col='fips')
print('counties on a 1947 planned route: %d of %d; planned km in sample counties: %.0f'
      % (out.plan47_any.sum(), len(out), km.sum()))
print('corr(planned 1947 density, actual interstate density), logs: %.3f'
      % np.corrcoef(lg, np.log1p(simple.interstate_density))[0, 1])
print('share of counties with an interstate today, by 1947 plan: on plan %.2f, off plan %.2f'
      % (simple.interstate_present[out.plan47_any == 1].mean(), simple.interstate_present[out.plan47_any == 0].mean()))
out.reset_index().to_csv(os.path.join(O, 'plan1947.csv'), index=False)
