"""Inputs for section 29's network race (N) and effective distance (E).

Writes data/spread/ (git-ignored: onset comes from the WONDER extracts):
  counties.csv  fips in matrix order; st; Census region; pop2013 (Census estimates); source flags:
                border (contains one of the 28 US-Mexico land ports of entry, BTS), mail (one of the
                six international mail facilities, section 13), hub (NDIC primary market, section
                23), named (any NDIC-named market); heroin markets from recorded heroin deaths (T40.1, WONDER),
                2010-2012: heroin2of3 (at least 10 in at least two of the years; section 30's H in white-powder
                states), heroin3of3 (at least 10 in each year), heroin30 (at least 30 in total, suppressed = 0)
  T.bin         road travel time in minutes between counties, float32, n x n row-major in counties.csv
                order; FAF4 network (out/network.npz), symmetrized as in 31_mail_facilities.py
  onset.csv     fips, arrival (section 14), onset5 / onset10 / onset20 (section 26: first year at or
                after arrival with the lower-bound rate, suppressed = 1, at or above the threshold per
                100,000), onset13 (threshold 10, first year from 2013 on, no arrival condition: E)
Usage (repo root):  python -I code/67_spread_inputs.py
"""
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
RAW, OUT, MECH, D = R / "data" / "raw", R / "out", R / "data" / "mechanism_inputs", R / "data" / "spread"
D.mkdir(parents=True, exist_ok=True)

c = pd.read_csv(OUT / "county_base.csv", usecols=["fips", "st"]).sort_values("fips").reset_index(drop=True)
REGION = {"Northeast": [9, 23, 25, 33, 44, 50, 34, 36, 42],
          "Midwest": [17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46],
          "West": [4, 8, 16, 30, 32, 35, 49, 56, 2, 6, 15, 41, 53]}
c["region"] = c.st.map({s: r for r, ss in REGION.items() for s in ss}).fillna("South")
p = pd.read_csv(RAW / "census_popest" / "popest_county_year.csv", usecols=["fips", "year", "pop_total"])
c["pop2013"] = c.fips.map(p[p.year == 2013].set_index("fips").pop_total)

# sources
ports = pd.read_csv(RAW / "bts_ports.csv")
ports = ports[ports.border == "US-Mexico Border"]
cty = gpd.read_file(f"zip://{RAW / 'cb_2015_us_county_500k.zip'}!cb_2015_us_county_500k.shp")[["GEOID", "geometry"]]
pts = gpd.GeoDataFrame(ports, geometry=gpd.points_from_xy(ports.longitude, ports.latitude), crs="EPSG:4326").to_crs(cty.crs)
hit = gpd.sjoin_nearest(pts.to_crs(5070), cty.to_crs(5070), how="left", distance_col="m")
c["border"] = c.fips.isin(hit.GEOID.astype(int)).astype(int)
c["mail"] = c.fips.isin([36081, 34013, 17031, 12086, 6037, 6081]).astype(int)
h = pd.read_csv(OUT / "ndic_hubs.csv")
c["hub"] = c.fips.isin(h.loc[h.is_primary == 1, "fips"]).astype(int)
c["named"] = c.fips.isin(h.loc[h.is_all_named == 1, "fips"]).astype(int)
her = pd.read_csv(MECH.parent / "wonder_mcd_heroin_t401.tsv", sep="	", dtype=str)
her = her[her.population != "Missing"].astype({"fips": int, "year": int})
her = her[her.year.between(2010, 2012)].assign(d=lambda x: pd.to_numeric(x.deaths, errors="coerce"))   # suppressed -> NaN
hy = her.groupby("fips").agg(y10=("d", lambda v: int((v >= 10).sum())), tot=("d", lambda v: v.fillna(0).sum()))
c["heroin2of3"] = (c.fips.map(hy.y10).fillna(0) >= 2).astype(int)
c["heroin3of3"] = (c.fips.map(hy.y10).fillna(0) >= 3).astype(int)
c["heroin30"] = (c.fips.map(hy.tot).fillna(0) >= 30).astype(int)
c.to_csv(D / "counties.csv", index=False)

n = np.load(OUT / "network.npz", allow_pickle=True)
T = n["T"].astype(np.float64); T = (T + T.T) / 2
o = pd.Series(np.arange(len(n["c_fips"])), index=n["c_fips"])[c.fips].to_numpy()
T[np.ix_(o, o)].astype(np.float32).tofile(D / "T.bin")

def wonder(file, yrs):
    w = pd.read_csv(MECH / file, sep="\t", dtype=str)
    w = w[w.population != "Missing"].astype({"fips": int, "year": int})
    w = w[w.year.isin(yrs) & w.fips.isin(c.fips)]
    pop = pd.to_numeric(w.population, errors="coerce")
    d = pd.to_numeric(w.deaths, errors="coerce").where(w.deaths != "Suppressed", 1)
    return w.assign(rate_lo=d / pop * 1e5)[pop > 0][["fips", "year", "rate_lo"]]
w = pd.concat([wonder("wonder_mcd_synth_t404.tsv", range(2010, 2018)), wonder("wonder_sr_synth_2018_2024.tsv", range(2018, 2025))])
arr = pd.read_csv(OUT / "arrival_dqs.csv").set_index("st").arr_share1
w["arrival"] = (w.fips // 1000).map(arr)
on = pd.DataFrame({"fips": c.fips, "arrival": (c.fips // 1000).map(arr).to_numpy()}).set_index("fips")
for th in (5, 10, 20):
    on[f"onset{th}"] = w[(w.year >= w.arrival) & (w.rate_lo >= th)].groupby("fips").year.min()
on["onset13"] = w[(w.year >= 2013) & (w.rate_lo >= 10)].groupby("fips").year.min()
on.reset_index().to_csv(D / "onset.csv", index=False)

print("counties:", len(c), "| missing pop2013:", int(c.pop2013.isna().sum()), "| regions:", c.region.value_counts().to_dict())
print("sources: border", int(c.border.sum()), "| mail", int(c.mail.sum()), "| hub", int(c.hub.sum()), "| named", int(c.named.sum()),
      "| heroin markets (2 of 3, 3 of 3, 30+):", int(c.heroin2of3.sum()), int(c.heroin3of3.sum()), int(c.heroin30.sum()))
print("border counties:", sorted(c.fips[c.border == 1]), "| port snap distance, max m:", round(float(hit.m.max())))
print("onset counts:", {k: int(on[k].notna().sum()) for k in ["onset5", "onset10", "onset20", "onset13"]})
