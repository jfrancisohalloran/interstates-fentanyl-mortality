"""DEA's STRIDE purchases, 1981-2007, matched to counties and to the price test's county groups.

Source: Galenianos and Gavazza's deposit of STRIDE (openICPSR 113059 V2, CC BY 4.0), tidy copy among the downloaded sources
(derived/stride_gg2017/stride_records.csv.gz; README there). Records are not republished one by one: the panel stays among the downloaded sources.

Purchases kept, following the authors' mainSTRIDE.do where it applies: method P (purchase); unit grams; a US state and no
  foreign country; agency other than SP (DC police, which the authors drop); drugs as the authors group them (dr_authors):
  heroin, crack, powder cocaine; and methamphetamine, which the authors do not study; total cost and amount above zero;
  potency at most 100; crack from 1986 on. Price bounds in 1982-84 dollars, from the authors' CPI file (quarterly CPI-U):
  heroin, $3 or more a gram nominal and $7.50 to $10,000 real; cocaine and crack, $3 or more nominal and $2 to $3,000 real;
  methamphetamine, the cocaine bounds (a choice made here, since the authors set none); real cost at most $50,000. Places:
  Nebraska's code NB becomes NE. The city is normalised with 158's norm() and matched to a county through 158's Census lookup
  (state, name); a name it misses is tried in Freylejer and Orr's city_matching.csv, normalised the same way. A county
  outside the paper's frame drops out. Groups: out/county_layer.csv, as in 158: hub (a named market), conn (another county
  with an interstate), near and far (the nearer and farther halves of counties without one). Size and urban share:
  data/mechanism_inputs/frame.csv, the county's log mean white population over the panel's years and its urban share, as 159
  uses them. This script prints counts only. It compares no prices across groups.
Usage:  python -I code/245_stride_panel.py STRIDE_CSV_GZ CPI_DTA LOOKUP_CSV FO_CITY_CSV COUNTY_LAYER_CSV FRAME_CSV OUT_PANEL_CSV OUT_COUNTS_CSV
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

src = {}
exec(open(Path(__file__).with_name("158_doj_panel.py")).read().split("def lookup")[0], src)
norm = src["norm"]
stride, cpif, lkf, fof, layf, framef, outp, outc = sys.argv[1:9]

d = pd.read_csv(stride, dtype=str)
n0 = len(d)
d = d[(d.methacq == "P") & (d.unit == "GMS") & d.state.notna() & d.country.isna() & (d.agency != "SP")
      & d.dr_authors.isin(["heroin", "crack", "powder cocaine", "methamphetamine"])].copy()
for c in ("tcost", "amount", "potency"):
    d[c] = pd.to_numeric(d[c], errors="coerce")
d["year"] = pd.to_numeric(d.year, errors="coerce")
d["month"] = pd.to_numeric(d.month, errors="coerce")
d = d[(d.tcost > 0) & (d.amount > 0) & (d.potency <= 100) & d.year.between(1981, 2007)
      & ~((d.dr_authors == "crack") & (d.year < 1986))]
cpi = pd.read_stata(cpif)
cpi = cpi.assign(year=cpi.date.dt.year, q=cpi.date.dt.quarter).set_index(["year", "q"]).value
d["q"] = ((d.month.clip(1, 12) - 1) // 3 + 1).fillna(1).astype(int)
d["cpi"] = [cpi.get((int(y), int(q)), np.nan) for y, q in zip(d.year, d.q)]
d["pg"] = d.tcost / d.amount
d["rpg"] = d.pg / (d.cpi * 0.01)
d["realcost"] = d.tcost / (d.cpi * 0.01)
coc = d.dr_authors.isin(["crack", "powder cocaine", "methamphetamine"])
ok = (d.pg >= 3) & (d.realcost <= 50000) & np.where(d.dr_authors == "heroin", d.rpg.between(7.5, 10000), d.rpg.between(2, 3000))
n1 = len(d)
d = d[ok].copy()
print(f"STRIDE records {n0:,}; purchases of the four drugs after unit, place, agency and potency filters {n1:,}; within price bounds {len(d):,}")

d["state"] = d.state.str.strip().replace({"NB": "NE"})
d["key"] = d.city.fillna("").map(norm)
lk = pd.read_csv(lkf, dtype={"fips": str}).drop_duplicates(["state", "key"]).set_index(["state", "key"]).fips
fo = pd.read_csv(fof, sep=";", encoding="latin-1", dtype={"FIPS": str})
fo = fo.assign(key=fo.NAME.map(norm), state=fo.ST_ABBREV, pop=pd.to_numeric(fo.POP_2000, errors="coerce"))
fo = fo.sort_values("pop", ascending=False).drop_duplicates(["state", "key"]).set_index(["state", "key"]).FIPS
pairs = list(zip(d.state, d.key))
d["fips"] = [lk.get(p) for p in pairs]
d["match"] = np.where(d.fips.notna(), "census", None)
miss = d.fips.isna()
d.loc[miss, "fips"] = [fo.get(p) for p in zip(d.state[miss], d.key[miss])]
d.loc[miss & d.fips.notna(), "match"] = "freylejer_orr"
print("matched to a county:", d.match.value_counts(dropna=False).to_dict())

lay = pd.read_csv(layf, dtype={"fips": int})
lay["fips"] = lay.fips.map(lambda v: f"{v:05d}")
lay["group"] = lay[["hub", "conn", "near", "far"]].fillna(0).idxmax(axis=1).where(lay.hub.notna())
d = d.merge(lay[["fips", "group"]], on="fips", how="left")
fr = pd.read_csv(framef, usecols=["fips", "year", "wpop", "urban"])
fr["fips"] = fr.fips.map(lambda v: f"{int(v):05d}")
cov = fr.groupby("fips").agg(lpop=("wpop", lambda s: np.log(s.mean())), urban=("urban", "first")).reset_index()
d = d.merge(cov, on="fips", how="left")
inf = d.group.notna()
print(f"in the paper's frame: {inf.sum():,} of {len(d):,} purchases; city-state pairs {d[['state', 'key']].drop_duplicates().shape[0]:,}, "
      f"matched pairs {d[d.fips.notna()][['state', 'key']].drop_duplicates().shape[0]:,}")
d = d[inf].copy()
d["pure_g"] = d.amount * d.potency / 100
d["measured"] = (d.potency_measured == "1") & (d.potency > 0)
keep = ["year", "month", "state", "fips", "group", "lpop", "urban", "dr_authors", "amount", "tcost", "potency", "measured", "pure_g", "pg",
        "rpg", "match", "agency"]
d[keep].to_csv(outp, index=False)

rows = []
for period, lo, hi in (("2000-2007", 2000, 2007), ("1981-2007", 1981, 2007)):
    x = d[d.year.between(lo, hi)]
    for drug, g in list(x.groupby("dr_authors")) + [("all four", x)]:
        for grp in ("hub", "conn", "near", "far"):
            gg = g[g.group == grp]
            rows.append(dict(period=period, drug=drug, group=grp, purchases=len(gg), with_purity=int(gg.measured.sum()),
                             counties=gg.fips.nunique()))
c = pd.DataFrame(rows)
c.to_csv(outc, index=False)
print(c.pivot_table(index=["period", "drug"], columns="group", values="with_purity").reindex(columns=["hub", "conn", "near", "far"]).to_string())
print(c[c.drug == "all four"].pivot_table(index="period", columns="group", values="counties").reindex(columns=["hub", "conn", "near", "far"]).to_string())
