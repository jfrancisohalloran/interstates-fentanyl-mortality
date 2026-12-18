"""A first price test of the effective-price reading (section 39): is a dose dearer where the network doesn't land? Ohio's OSAM
reports give street prices by region from consumer interviews (osam_region_prices.csv; reported, not measured). Seven of the
eight regions are named for a metro area that the NDIC's 2007 Ohio HIDTA analysis names as a drug market; Athens (rural
southeast Ohio) is the one without. Predictions:
  O1  Athens reports a higher price per gram than the seven hub regions, for the same drug, unit and report.
  O2  Where a table gives urban and rural prices apart, rural is higher.
The test fails if Athens's price per gram is no higher than the hub regions' (O1).
Method: log price per gram (the midpoint of the printed range, converted within the unit), heroin 2014-2020 and fentanyl 2018-2020, in cells of
report x drug x unit (gram, 1/2 gram and 1/10 gram, the units most regions print); rows flagged printed_doubtful are dropped. The estimate is each
region's mean deviation from its cell mean; p is Athens's rank among the eight regions (a permutation over which region lacks a hub: at best 1/8).
Writes out/halfyear/ohio_prices.csv. Usage (repo root):  python3 code/160_ohio_prices.py [OSAM_CSV]
OSAM_CSV defaults to data/osam_region_prices.csv, which the archive does not include (README.txt).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
f = sys.argv[1] if len(sys.argv) > 1 else str(R / "data" / "osam_region_prices.csv")
d = pd.read_csv(f)
d = d[~d.flag.fillna("").str.contains("printed_doubtful") & d.unit.isin(["gram", "1/2 gram", "1/10 gram"]) & d.grams.notna()]
d = d.assign(lp=np.log((d.usd_per_g_low + d.usd_per_g_high) / 2), cell=d.report + "|" + d.drug + "|" + d.unit)
d = d.groupby(["cell", "drug", "report", "unit", "region"], as_index=False).lp.mean()   # one value per region in a cell
d = d[d.groupby("cell").region.transform("nunique") >= 3]
d["dev"] = d.lp - d.groupby("cell").lp.transform("mean")
rows = []
for drug in ("heroin", "fentanyl", "both"):
    x = d if drug == "both" else d[d.drug == drug]
    m = x.groupby("region").dev.agg(["mean", "size"]).sort_values("mean", ascending=False)
    if "Athens" not in m.index:
        continue
    rank = list(m.index).index("Athens") + 1
    for reg, v in m.iterrows():
        rows.append(dict(drug=drug, region=reg, mean_log_dev=v["mean"], pct=100 * (np.exp(v["mean"]) - 1), cells=int(v["size"]), athens_rank=rank, p=rank / len(m), regions=len(m)))
o = pd.DataFrame(rows); o.to_csv(R / "out" / "halfyear" / "ohio_prices.csv", index=False)
pd.set_option("display.width", 200); print(o.round(3).to_string(index=False))
u = pd.read_csv(f); print(u[u.note.isin(["urban", "rural"])][["report", "region", "drug", "unit", "price_low", "price_high", "note"]].to_string(index=False))
