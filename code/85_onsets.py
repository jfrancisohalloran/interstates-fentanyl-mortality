"""Onset years for the spread analyses (sections 29-30), with section 32's size-robust versions.

Same rules as 67_spread_inputs.py for onset5 / onset10 / onset20 (first year at or after the state's arrival with the
lower-bound synthetic-opioid rate, suppressed = 1, at or above the threshold per 100,000) and onset13 (threshold 10, first
year from 2013 on). The size-robust onsets also need a shown count with at least 2 deaths, and exist only for counties of at
least 20,000 people in 2013:
  onset10r  first year at or after arrival;  onset13r  first year from 2013 on.
Reads the two fentanyl WONDER files from WONDER_DIR (real or simulated), counties.csv from SPREAD_DIR and arrival_dqs.csv
from ARRIVAL_CSV; writes OUT_DIR/onset.csv.
Usage: python -I code/85_onsets.py WONDER_DIR SPREAD_DIR ARRIVAL_CSV OUT_DIR
"""
import sys
from pathlib import Path

import pandas as pd

W, S, A, O = (Path(x) for x in sys.argv[1:5])
O.mkdir(parents=True, exist_ok=True)
c = pd.read_csv(S / "counties.csv")

def wonder(file, yrs):
    w = pd.read_csv(W / file, sep="\t", dtype=str)
    w = w[w.population != "Missing"].astype({"fips": int, "year": int})
    w = w[w.year.isin(yrs) & w.fips.isin(c.fips)]
    pop = pd.to_numeric(w.population, errors="coerce")
    cnt = pd.to_numeric(w.deaths, errors="coerce").where(w.deaths != "Suppressed", 1)
    return w.assign(cnt_lo=cnt, rate_lo=cnt / pop * 1e5, shown=w.deaths != "Suppressed")[pop > 0][["fips", "year", "cnt_lo", "rate_lo", "shown"]]

w = pd.concat([wonder("wonder_mcd_synth_t404.tsv", range(2010, 2018)), wonder("wonder_sr_synth_2018_2024.tsv", range(2018, 2025))])
arr = pd.read_csv(A).set_index("st").arr_share1
w["arrival"] = (w.fips // 1000).map(arr)
w["elig"] = w.fips.map(c.set_index("fips").pop2013) >= 20000
robust = w.shown & (w.cnt_lo >= 2) & (w.rate_lo >= 10) & w.elig
on = pd.DataFrame({"fips": c.fips, "arrival": (c.fips // 1000).map(arr).to_numpy()}).set_index("fips")
for th in (5, 10, 20):
    on[f"onset{th}"] = w[(w.year >= w.arrival) & (w.rate_lo >= th)].groupby("fips").year.min()
on["onset13"] = w[(w.year >= 2013) & (w.rate_lo >= 10)].groupby("fips").year.min()
on["onset10r"] = w[(w.year >= w.arrival) & robust].groupby("fips").year.min()
on["onset13r"] = w[(w.year >= 2013) & robust].groupby("fips").year.min()
on.reset_index().to_csv(O / "onset.csv", index=False)
print("onset counts:", {k: int(on[k].notna().sum()) for k in ["onset5", "onset10", "onset20", "onset13", "onset10r", "onset13r"]},
      "| eligible counties:", int((c.pop2013 >= 20000).sum()))
