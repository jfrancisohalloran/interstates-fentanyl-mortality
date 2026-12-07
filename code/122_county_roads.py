"""The placebo-road measure (SCOPING_theory_tests.md, after test 4): county density of limited-access highways that are
not interstates. TIGER 2015 primary roads (all MTFCC S1100) split by route type: interstates (RTTYP I) and everything
else (US and state routes, named turnpikes and expressways: U, S, M, O, C). Each is cut to counties (cb_2015 500k,
equal-area), turned into km per 100 km2, and standardised as log(1 + density) in national SD units, as in
04_simple_measures.py and frame.csv's interstate measure.
Writes data/swan_mech/county_roads.csv (fips, interstate_km, highway_km, area_km2, interstate_t, highway): interstate_t is
the TIGER rebuild of the interstate measure (to check it against frame.csv), highway the placebo.
Usage (repo root):  python -I code/122_county_roads.py
"""
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW, MECH = ROOT / "data" / "raw", ROOT / "data" / "swan_mech"
cty = gpd.read_file(f"zip://{RAW / 'cb_2015_us_county_500k.zip'}").to_crs("EPSG:5070")
cty["fips"] = cty.GEOID.astype(int); cty.loc[cty.fips == 46102, "fips"] = 46113
cty["area_km2"] = cty.area / 1e6
r = gpd.read_file(f"zip://{RAW / 'tl_2015_us_primaryroads.zip'}").to_crs("EPSG:5070")
r["kind"] = np.where(r.RTTYP == "I", "interstate", "highway")
seg = gpd.overlay(r[["kind", "geometry"]], cty[["fips", "geometry"]], how="intersection", keep_geom_type=True)
km = (seg.length / 1e3).groupby([seg.fips, seg.kind]).sum().unstack(fill_value=0)
out = cty[["fips", "area_km2"]].set_index("fips").join(km).fillna(0).rename(columns={"interstate": "interstate_km", "highway": "highway_km"})
z = lambda v: (np.log1p(v) - np.log1p(v).mean()) / np.log1p(v).std()
out["interstate_t"] = z(out.interstate_km / out.area_km2 * 100)
out["highway"] = z(out.highway_km / out.area_km2 * 100)
out.reset_index().to_csv(MECH / "county_roads.csv", index=False)
fr = pd.read_csv(MECH / "frame.csv", usecols=["fips", "interstate"]).drop_duplicates("fips").set_index("fips")
j = out.join(fr, how="inner")
print(out[["interstate_km", "highway_km"]].describe().round(1).to_string())
print("counties with any non-interstate highway:", int((out.highway_km > 0).sum()), "of", len(out))
print("corr(TIGER interstate, frame interstate) =", round(j.interstate_t.corr(j.interstate), 3),
      "| corr(highway placebo, frame interstate) =", round(j.highway.corr(j.interstate), 3))
