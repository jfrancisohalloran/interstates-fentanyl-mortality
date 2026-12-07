"""Groups for the layer test (section 39a): where a county sits in the network's layers.
  hub        a named drug market in the NDIC's 2007 HIDTA Drug Market Analyses (out/ndic_hubs.csv, is_all_named: primary, secondary or other
             named distribution centre), with or without an interstate
  hub_primary, hub_secondary   the primary and secondary markets, named only in the seven states whose reports had market sections
  conn       an interstate, not a hub
  near, far  no interstate, not a hub: the nearer and farther halves by road time to the nearest interstate (tt_interstate_log)
Writes out/county_layer.csv.
Usage (repo root):  python3 code/137_county_layer.py
"""
from pathlib import Path

import pandas as pd

R = Path(__file__).resolve().parents[1]
h = pd.read_csv(R / "out" / "ndic_hubs.csv", usecols=["fips", "is_primary", "is_secondary", "is_all_named"])
c = pd.read_csv(R / "out" / "county_analysis.csv", usecols=["fips", "interstate_present", "tt_interstate_log"]).merge(h, on="fips", how="left").fillna(0)
hub = c.is_all_named == 1; on = (c.interstate_present == 1) & ~hub; off = (c.interstate_present == 0) & ~hub
med = c.tt_interstate_log[off].median()
out = pd.DataFrame({"fips": c.fips, "hub": hub.astype(int), "hub_primary": (c.is_primary == 1).astype(int), "hub_secondary": (c.is_secondary == 1).astype(int),
                    "conn": on.astype(int), "near": (off & (c.tt_interstate_log <= med)).astype(int), "far": (off & (c.tt_interstate_log > med)).astype(int)})
out.to_csv(R / "out" / "county_layer.csv", index=False)
print(out[["hub", "hub_primary", "hub_secondary", "conn", "near", "far"]].sum().to_string())
st = out.fips // 1000
print(out[st.isin([47, 51, 55, 21, 27, 24])].groupby(st)[["hub", "conn", "near", "far"]].sum().to_string())
