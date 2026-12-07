"""Section 34's item 4(b): a place-by-month panel of overdose deaths, and of those involving fentanyl, from three
medical examiners' record-level data, with each place's population and interstate exposure.

Places (where the person lived, except Allegheny):
- Connecticut: its 169 towns. A residence city that is a town's name is that town; any other (a village, a variant
  spelling) is placed by the record's geocoded residence point. Records with neither are dropped.
- Cook County, Illinois: ZIP code tabulation areas (ZCTAs) with at least half their area in the county, by residence ZIP.
- Allegheny County, Pennsylvania: the same, by INCIDENT ZIP, because the current release has no residence ZIPs. The
  incident ZIP is where the examiner received the body (often a hospital), so Allegheny is descriptive only.
Fentanyl: Connecticut's Fentanyl or Fentanyl Analogue flags; Cook's cause-of-death text mentioning FENTAN (fentanyl, its
analogues, carfentanil); Allegheny's drug fields mentioning fentan. Cook's archive holds opioid-related cases only, so
its "all" counts are opioid deaths.
Exposure: interstate kilometres inside each place (TIGER 2015 primary roads, route type I, in an Albers equal-area
projection), their density per km2 of land and water, and whether there are any.
Writes data/me_panel/places.csv (source, place, name, pop, area_km2, interstate_km, density, any_interstate) and
place_month.csv (source, place, month, fent, all), plus counts of dropped records on stdout. Records stay out of git.
Usage (repo root): python -I code/93_me_panel.py
"""
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW, OUT = ROOT / "data" / "raw", ROOT / "data" / "me_panel"
OUT.mkdir(parents=True, exist_ok=True)
EA = "EPSG:5070"
LAST = "2026-10"   # months after this are entry errors

# places ----------------------------------------------------------------------------------------------------------------
towns = gpd.read_file(f"zip://{RAW / 'geo_me' / 'tl_2020_09_cousub.zip'}")
towns = towns[towns.COUSUBFP != "00000"][["GEOID", "NAME", "geometry"]].rename(columns={"GEOID": "place", "NAME": "name"})
pop_t = pd.read_csv(RAW / "geo_me" / "acs_ct_towns_2019.csv", dtype={"geoid": str})
towns = towns.merge(pop_t[["geoid", "pop"]].rename(columns={"geoid": "place"}), on="place").assign(source="CT").to_crs(EA)

counties = gpd.read_file(f"zip://{RAW / 'cb_2015_us_county_500k.zip'}")
counties = counties[counties.GEOID.isin(["17031", "42003"])].to_crs(EA)
zc = gpd.read_file(f"zip://{RAW / 'geo_me' / 'cb_2020_us_zcta520_500k.zip'}",
                   bbox=tuple(counties.to_crs("EPSG:4269").total_bounds)).to_crs(EA)
zc = zc[["ZCTA5CE20", "geometry"]].rename(columns={"ZCTA5CE20": "place"})
zc["zarea"] = zc.area
ov = gpd.overlay(zc, counties[["GEOID", "geometry"]], how="intersection")
ov["share"] = ov.area / ov.zarea
ov = ov[ov.share >= .5][["place", "GEOID"]]
zips = zc.merge(ov, on="place")
zips["source"] = zips.GEOID.map({"17031": "Cook", "42003": "Allegheny"})
pop_z = pd.read_csv(RAW / "geo_me" / "acs_zcta_2022.csv", dtype={"zcta": str}).rename(columns={"zcta": "place"})
zips = zips.merge(pop_z, on="place", how="left").assign(name=lambda d: d.place)[["place", "name", "pop", "source", "geometry"]]
places = pd.concat([towns[["place", "name", "pop", "source", "geometry"]], zips], ignore_index=True)
places = gpd.GeoDataFrame(places, geometry="geometry", crs=EA)
places["area_km2"] = places.area / 1e6

roads = gpd.read_file(f"zip://{RAW / 'tl_2015_us_primaryroads.zip'}", bbox=tuple(places.to_crs("EPSG:4269").total_bounds))
roads = roads[roads.RTTYP == "I"].to_crs(EA)
seg = gpd.overlay(roads[["geometry"]], places[["place", "source", "geometry"]], how="intersection", keep_geom_type=True)
km = seg.assign(km=seg.length / 1e3).groupby(["source", "place"]).km.sum()
places["interstate_km"] = [km.get((s, p), 0.0) for s, p in zip(places.source, places.place)]
places["density"] = places.interstate_km / places.area_km2
places["any_interstate"] = (places.interstate_km > 0).astype(int)

# deaths ----------------------------------------------------------------------------------------------------------------
ct = pd.read_csv(RAW / "me_ct" / "ct_accidental_drug_deaths_2012_2024.csv", dtype=str, keep_default_na=False)
name2town = {n.upper(): p for n, p in zip(towns.name, towns.place)}
city = ct["Residence City"].str.upper().str.strip().where(ct["Residence State"].str.upper().isin(["CT", ""]), "")   # residents
ct["place"] = city.map(name2town)
pt = ct["ResidenceCityGeo"].str.extract(r"\(\s*(-?[\d.]+)\s*,\s*(-?[\d.]+)\s*\)").astype(float)
need = ct.place.isna() & (city != "") & pt[0].notna()
geo = gpd.GeoDataFrame(geometry=gpd.points_from_xy(pt.loc[need, 1], pt.loc[need, 0]), index=pt.index[need], crs="EPSG:4326").to_crs(EA)
hit = gpd.sjoin(geo, towns[["place", "geometry"]], how="left", predicate="within")
ct.loc[hit.index, "place"] = hit.place.groupby(level=0).first()
ct["month"] = pd.to_datetime(ct.Date, format="%m/%d/%Y", errors="coerce").dt.strftime("%Y-%m")
ct["fent"] = ((ct.Fentanyl == "Y") | (ct["Fentanyl Analogue"] == "Y")).astype(int)
print(f"Connecticut: {len(ct)} records; by name {city.isin(name2town).sum()}, by point {need.sum()} "
      f"({hit.place.notna().sum()} inside a town); dropped {ct.place.isna().sum()} (no town) and {ct.month.isna().sum()} (no date)")

ck = pd.read_csv(RAW / "me_cook" / "cook_me_opioid_cases.csv", dtype=str, keep_default_na=False)
ck["place"] = ck.residence_zip.str.strip().str[:5]
txt = ck[["primarycause", "primarycause_linea", "primarycause_lineb", "primarycause_linec", "secondarycause"]].agg(" ".join, axis=1)
ck["fent"] = txt.str.upper().str.contains("FENTAN").astype(int)
ck["month"] = ck.death_date.str[:7]
ck_ok = ck.place.isin(zips.place[zips.source == "Cook"]) & (ck.month <= LAST)
print(f"Cook: {len(ck)} opioid cases; kept {ck_ok.sum()} with a Cook ZCTA residence and a valid date")

al = pd.read_csv(RAW / "me_allegheny" / "allegheny_fatal_accidental_overdoses.csv", dtype=str, keep_default_na=False)
al["place"] = al.incident_zip.str.strip().str[:5]
al["fent"] = al[[f"combined_od{i}" for i in range(1, 11)]].agg(" ".join, axis=1).str.contains("fentan", case=False).astype(int)
al["month"] = al.death_date_and_time.str[:7]
al_ok = al.place.isin(zips.place[zips.source == "Allegheny"]) & (al.month <= LAST)
print(f"Allegheny: {len(al)} deaths; kept {al_ok.sum()} with an Allegheny incident ZCTA and a valid date")

pm = pd.concat([ct[ct.place.notna() & ct.month.notna()].assign(source="CT"), ck[ck_ok].assign(source="Cook"),
                al[al_ok].assign(source="Allegheny")])
pm = pm.groupby(["source", "place", "month"]).agg(fent=("fent", "sum"), all=("fent", "size")).reset_index()
pm.to_csv(OUT / "place_month.csv", index=False)
places.drop(columns="geometry").to_csv(OUT / "places.csv", index=False)
s = places.groupby("source").agg(places=("place", "size"), with_interstate=("any_interstate", "sum"), pop=("pop", "sum"))
print(s.to_string())
print(pm.groupby("source").agg(months=("month", "nunique"), first=("month", "min"), last=("month", "max"),
                               fent=("fent", "sum"), all=("all", "sum")).to_string())
