"""County measures for checks 3 and 4 (132, 134, and 80's volume worlds), from out/county_analysis.csv: truck traffic on the
FAF4 network in 2012, and closeness to an interstate. All in SD units:
  tv  log truck-miles per km2 (truck_vmt_density_log), all counties
  ta  log of the highest truck AADT on any link in the county (truck_aadt_max), all counties
  f3  gravity betweenness (f3_gravity_btw, already standardised): modelled through-flow on the network, all counties
  fl  log truck-miles per interstate km, counties with an interstate
  near  minus log road time to the nearest interstate (tt_interstate_log), counties with none: higher is closer
  present  1 if the county has an interstate
Writes out/county_volume.csv.
Usage (repo root):  python3 code/131_county_volume.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
c = pd.read_csv(R / "out" / "county_analysis.csv", usecols=["fips", "interstate_present", "interstate_km", "truck_vmt", "truck_aadt_max", "truck_vmt_density_log", "f3_gravity_btw", "tt_interstate_log"])
z = lambda v: (v - v.mean()) / v.std()
on = c.interstate_present == 1
out = pd.DataFrame({"fips": c.fips, "present": c.interstate_present, "tv": z(c.truck_vmt_density_log), "ta": z(np.log1p(c.truck_aadt_max)), "f3": c.f3_gravity_btw})
out["fl"] = z(np.log1p(c.truck_vmt[on] / c.interstate_km[on])); out["near"] = z(-c.tt_interstate_log[~on])
out.to_csv(R / "out" / "county_volume.csv", index=False)
print(out.describe().T.round(3).to_string()); print(out[["tv", "ta", "f3"]].corr().round(2).to_string())
