"""Section 47, addendum: H4 with DEA's office pies. The division map (180) leaves only 154 frame counties outside Sinaloa
territory, too few to decide whether the interstate effect is confined to it. Figure 1 of the same DEA map
(DEA-DCT-DIR-065-15) gives each of 103 offices a pie of cartel shares (out/supply/dea_office_pies_2015.csv, the), and in 37
of them Sinaloa holds under half. Each county takes the pie of its nearest office (great-circle distance between county
representative points, from the 2023 cartographic boundary file; Connecticut's eight pre-2022 counties, which the frame uses,
from their approximate centres), and S = 1 where Sinaloa holds the largest share of that office's pie, the division map's
"dominant cartel" rule. Writes 174's layout (fips, division = the nearest office, sinaloa_div = S, the 2008 presence flags
from county_cartel_h4.csv), so 174 runs unchanged, plus share_sinaloa and the distance in km. PREDICTIONS (written
2026-11-04, before 174 ran on this file): as 174's, with S from the offices, and read with the suppression simulation as in
47. H4: the interstate effect holds where the nearest office isn't Sinaloa-dominated (95% interval above zero at 5, the same
sign at 1 and 9, and beyond suppression's range), and the moderator is small. O1, the rival: near zero there, with the
moderator above zero. If both the rest's estimate and the moderator sit inside suppression's range, the test can't tell them
apart.
Usage (repo root):  python3 code/177_office_moderator.py COUNTY_SHP_ZIP OUT_CSV
"""
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CT_OLD = {"09001": (41.27, -73.39), "09003": (41.81, -72.73), "09005": (41.79, -73.25), "09007": (41.43, -72.52),
          "09009": (41.35, -72.90), "09011": (41.47, -72.10), "09013": (41.86, -72.34), "09015": (41.83, -71.99)}

g = gpd.read_file(f"zip://{sys.argv[1]}")
g = g[~g.STATEFP.isin(["02", "15", "60", "66", "69", "72", "78"])]
pt = g.to_crs(5070).representative_point().to_crs(4326)
xy = pd.DataFrame({"fips": g.GEOID.to_numpy(), "lat": pt.y.to_numpy(), "lon": pt.x.to_numpy()})
xy = pd.concat([xy, pd.DataFrame([(f, la, lo) for f, (la, lo) in CT_OLD.items()], columns=["fips", "lat", "lon"])], ignore_index=True)

off = pd.read_csv(ROOT / "out" / "supply" / "dea_office_pies_2015.csv", dtype={"fips": str})
off["fips"] = off.fips.str.zfill(5)
sh = [c for c in off.columns if c.startswith("share_")]
off["sinaloa_dominant"] = (off[sh].idxmax(axis=1) == "share_sinaloa").astype(int)
off = off.merge(xy, on="fips", how="left")
print("offices outside the lower 48 and DC, left out:", off[off.lat.isna()].office.tolist())
off = off[off.lat.notna()].reset_index(drop=True)

k = pd.read_csv(ROOT / "out" / "supply" / "county_cartel_h4.csv", dtype={"fips": str}).merge(xy, on="fips", how="left")
assert k.lat.notna().all(), k[k.lat.isna()].fips.tolist()[:10]


def km(lat1, lon1, lat2, lon2):
    p1, p2, dl = np.radians(lat1), np.radians(lat2), np.radians(lon2 - lon1)
    return 6371 * 2 * np.arcsin(np.sqrt(np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2))


D = km(k.lat.to_numpy()[:, None], k.lon.to_numpy()[:, None], off.lat.to_numpy()[None, :], off.lon.to_numpy()[None, :])
j = D.argmin(1)
o = pd.DataFrame({"fips": k.fips, "division": off.office.to_numpy()[j], "sinaloa_div": off.sinaloa_dominant.to_numpy()[j],
                  "fed_2008": k.fed_2008, "gulf_2008": k.gulf_2008, "juarez_2008": k.juarez_2008, "tijuana_2008": k.tijuana_2008,
                  "share_sinaloa": off.share_sinaloa.to_numpy()[j].round(4), "office_km": D[np.arange(len(k)), j].round(1),
                  "sinaloa_div_2015": k.sinaloa_div})
o.to_csv(sys.argv[2], index=False)
print("offices:", len(off), "| Sinaloa-dominant:", int(off.sinaloa_dominant.sum()), "| not:", int((1 - off.sinaloa_dominant).sum()))
print("counties:", len(o), "| S from offices = 0:", int((o.sinaloa_div == 0).sum()), "| states with any:", o[o.sinaloa_div == 0].fips.str[:2].nunique(),
      "| agree with the division map:", round((o.sinaloa_div == o.sinaloa_div_2015).mean(), 3))
print("median distance to the nearest office (km):", o.office_km.median())
