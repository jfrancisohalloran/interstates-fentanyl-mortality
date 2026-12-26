"""Pre-fentanyl drug-market hubs from the NDIC 2007 HIDTA Drug Market Analyses (section 23).
Markets (primary, secondary, other named hubs; compiled by hand from the reports into
ndic_markets.csv with a verbatim quote and URL for each) are geocoded with the Census 2015
Gazetteer of places and assigned to the county containing the place's internal point.
Closeness = -z(log(1 + minutes)) to the nearest market county, from the road travel-time matrix.
Usage: python3 47_ndic_hubs.py DATA_DIR OUT_DIR MARKETS_CSV
"""
import sys, os, re
import numpy as np, pandas as pd, geopandas as gpd

D, O, M = sys.argv[1], sys.argv[2], sys.argv[3]
mk = pd.read_csv(M)
mk['city'] = mk.city.str.strip(); mk['state'] = mk.state.str.strip().str.upper()
gz = pd.read_csv(os.path.join(D, 'gazetteer', '2015_Gaz_place_national.txt'), sep='\t', dtype={'GEOID': str}, encoding='latin-1')
gz.columns = [c.strip() for c in gz.columns]

def norm(s):
    s = s.lower().replace('saint ', 'st. ').replace('st ', 'st. ').replace('fort ', 'ft. ').replace('ft ', 'ft. ')
    s = re.sub(r'\s*\(balance\)', '', s)
    s = re.sub(r'\s+(city|town|village|borough|cdp|municipality|urban county|city and borough|'
               r'consolidated government|unified government|metropolitan government|metro government|'
               r'louisville/jefferson county metro government|government)$', '', s)
    s = re.sub(r'\s+(city|town|village|borough|cdp)$', '', s)
    return re.sub(r'[^a-z0-9. ]', '', s).strip()

gz['key'] = gz.USPS + '|' + gz.NAME.map(norm)
gz = gz.sort_values(['FUNCSTAT', 'ALAND'], ascending=[True, False]).drop_duplicates('key')   # incorporated (A) first, then largest
SPECIAL = {'louisville': 'louisville/jefferson county', 'nashville': 'nashville-davidson',
           'indianapolis': 'indianapolis', 'lexington': 'lexington-fayette', 'augusta': 'augusta-richmond county',
           'athens': 'athens-clarke county', 'honolulu': 'urban honolulu', 'boise': 'boise city',
           'macon': 'macon-bibb county', 'columbus': 'columbus'}
def key(row):
    c = norm(row.city)
    k = f"{row.state}|{c}"
    if k in set(gz.key):
        return k
    alt = f"{row.state}|{norm(SPECIAL.get(c, c))}"
    return alt if alt in set(gz.key) else None
mk['key'] = mk.apply(key, axis=1)
miss = mk[mk.key.isna()]
if len(miss):
    print('NOT GEOCODED (fix by hand):'); print(miss[['hidta', 'market_type', 'city', 'state']].to_string())
mk = mk.merge(gz[['key', 'NAME', 'GEOID', 'INTPTLAT', 'INTPTLONG']], on='key', how='left')

cty = gpd.read_file(f"zip://{os.path.join(D, 'cb_2015_us_county_500k.zip')}")
cty['fips'] = cty.GEOID.astype(int).replace({46102: 46113})
pts = gpd.GeoDataFrame(mk, geometry=gpd.points_from_xy(mk.INTPTLONG, mk.INTPTLAT), crs=4326).to_crs(cty.crs)
mk = gpd.sjoin(pts, cty[['fips', 'NAME', 'geometry']].rename(columns={'NAME': 'county'}),
               how='left', predicate='within').drop(columns=['geometry', 'index_right'])
# towns that are not Census places: assigned to their county by hand
MANUAL = {('Clifton Park', 'NY'): 36091, ('Amherst', 'NY'): 36029}
for (c, st), f in MANUAL.items():
    mk.loc[(mk.city == c) & (mk.state == st) & mk.fips.isna(), 'fips'] = f
mk.to_csv(os.path.join(O, 'ndic_markets_geocoded.csv'), index=False)

n = np.load(os.path.join(O, 'network.npz'), allow_pickle=True)
fips = n['c_fips']; T = n['T'].astype(float); T = (T + T.T) / 2
idx = {f: i for i, f in enumerate(fips)}
z = lambda x: (x - x.mean()) / x.std()
out = pd.DataFrame({'fips': fips})
reg = mk.report_year <= 2008                  # 2007 reports, 2008 where 2007 lacks a section
sets = {'primary': mk[reg & (mk.market_type == 'primary')].fips, 'secondary': mk[reg & (mk.market_type == 'secondary')].fips,
        'secondary_plus': mk[reg & mk.market_type.isin(['secondary', 'other_named_hub'])].fips,
        'all_named': mk.fips}                  # every named market or hub, 2007-2009
for nm, fs in sets.items():
    cols = sorted({idx[int(f)] for f in fs.dropna() if int(f) in idx})
    out[f'tt_{nm}'] = T[:, cols].min(axis=1)
    out[f'is_{nm}'] = out.fips.isin(fs.dropna().astype(int)).astype(int)
    print(f"{nm}: {len(fs)} markets -> {len(cols)} market counties in the network; median travel time {np.median(out[f'tt_{nm}']):.0f} min")
out['hub_near'] = -z(np.log1p(out.tt_primary))
out['hub2_near'] = -z(np.log1p(out.tt_secondary))
out['hub2x_near'] = -z(np.log1p(out.tt_secondary_plus))
out['huball_near'] = -z(np.log1p(out.tt_all_named))
mf = pd.read_csv(os.path.join(O, 'mail_facilities.csv'))
print('corr(hub_near, mail6_near) =', round(np.corrcoef(out.hub_near, mf.set_index('fips').mail6_near.reindex(out.fips))[0, 1], 3),
      '| corr(hub_near, hub2_near) =', round(np.corrcoef(out.hub_near, out.hub2_near)[0, 1], 3))
out.to_csv(os.path.join(O, 'ndic_hubs.csv'), index=False)
