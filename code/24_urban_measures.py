"""Pre-period urbanization measures, to test whether the infrastructure effect is just
"urbanness":
  - night lights: mean harmonized DMSP-calibrated digital number, 2010-2012
    (Li, Zhou et al., figshare 9828827), averaged over each county;
  - Census 2010 share of county population living in urban areas;
  - log population density, 2010.
Usage: python3 24_urban_measures.py DATA_DIR OUT_DIR
"""
import sys, os
import numpy as np, pandas as pd, geopandas as gpd, rasterio
from rasterio.mask import mask

D, O = sys.argv[1:3]
base = pd.read_csv(os.path.join(O, 'county_base.csv'), index_col='fips')
cty = gpd.read_file(f"zip://{os.path.join(D, 'cb_2015_us_county_500k.zip')}")
cty['fips'] = cty.GEOID.astype(int)
cty.loc[cty.fips == 46102, 'fips'] = 46113
cty = cty[cty.fips.isin(base.index)].set_index('fips')

vals = {}
for y in (2010, 2011, 2012):
    with rasterio.open(os.path.join(D, 'ntl', f'ntl_{y}.tif')) as src:
        g = cty.to_crs(src.crs)
        vals[y] = pd.Series({f: float(mask(src, [geom], crop=True, filled=False)[0][0].mean())
                             for f, geom in g.geometry.items()})
u = pd.DataFrame(index=base.index)
u['ntl_2010_12'] = pd.concat(vals, axis=1).mean(axis=1)
pu = pd.read_csv(os.path.join(D, 'pct_urban_county_2010.txt'), encoding='latin-1', dtype={'STATE': str, 'COUNTY': str})
pu['fips'] = (pu.STATE + pu.COUNTY).astype(int)
u['pct_urban_2010'] = pu.set_index('fips').POPPCT_URBAN.astype(float).reindex(u.index)
u['log_popdens_2010'] = np.log(pu.set_index('fips').POP_COU.astype(float).reindex(u.index) / base.area_km2)
z = lambda s: (s - s.mean()) / s.std()
u['ntl'] = z(np.log1p(u.ntl_2010_12)); u['urban'] = z(u.pct_urban_2010); u['density'] = z(u.log_popdens_2010)
print(u.describe().T.round(2).to_string())
print(u[['ntl', 'urban', 'density']].corr().round(2))
u[['ntl', 'urban', 'density']].reset_index().to_csv(os.path.join(O, 'urban_measures.csv'), index=False)
