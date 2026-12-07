"""Section 44, check 2's size check: by year, fentanyl's share of overdose deaths and the share with no named drug (all overdose
deaths minus those with any of T36.0-T50.8), over county-years where all three counts are shown. Prints the table only.
Usage:  python code/167_unspecified_shares.py NEW_EXTRACTS_DIR OD_DIR MECH_DIR
"""
import sys

import pandas as pd

N, O, M = sys.argv[1], sys.argv[2], sys.argv[3]


def rd(d, f, y0, y1):
    x = pd.read_csv(f"{d}/{f}", sep="\t", dtype={"fips": str, "deaths": str})
    x = x[x.year.between(y0, y1)]
    return x.assign(v=pd.to_numeric(x.deaths, errors="coerce"))[["fips", "year", "v"]]


od = pd.concat([rd(O, "wonder_ucd_od_county_year.tsv", 2010, 2017), rd(O, "wonder_sr_od_2018_2024.tsv", 2018, 2024)])
fe = pd.concat([rd(M, "wonder_mcd_synth_t404.tsv", 2010, 2017), rd(M, "wonder_sr_synth_2018_2024.tsv", 2018, 2024)])
nm = pd.concat([rd(N, "wonder_mcd_named_t36_t508.tsv", 2010, 2017), rd(N, "wonder_sr_named_t36_t508_2018_2024.tsv", 2018, 2024)])
d = od.merge(fe, on=["fips", "year"], suffixes=("_od", "_fe")).merge(nm.rename(columns={"v": "v_nm"}), on=["fips", "year"]).dropna()
g = d.groupby("year")[["v_od", "v_fe", "v_nm"]].sum()
print(pd.DataFrame({"fentanyl_share": (g.v_fe / g.v_od).round(3), "no_named_share": ((g.v_od - g.v_nm) / g.v_od).round(3)}).to_string())
