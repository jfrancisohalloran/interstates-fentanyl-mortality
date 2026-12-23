"""County shares of non-Hispanic Black and of Hispanic residents, July 2010, before fentanyl reached any state's drug reports.
Source: Census Bureau, County Population by Characteristics, Vintage 2019 (cc-est2019-alldata.csv), YEAR 3 = July 2010, AGEGRP 0 = all ages.
Read by code/281 (race mode) and by code/107 with COUNTY_RACE set.
Usage: python3 code/280_county_race.py CC_EST2019_CSV FRAME_CSV out/county_race_2010.csv
"""
import sys

import pandas as pd

src, frame, out = sys.argv[1:4]
use = ["STATE", "COUNTY", "YEAR", "AGEGRP", "TOT_POP", "NHBA_MALE", "NHBA_FEMALE", "H_MALE", "H_FEMALE"]
d = pd.read_csv(src, usecols=use, encoding="latin-1", low_memory=False)
d = d[(d.YEAR == 3) & (d.AGEGRP == 0)]
d["fips"] = d.STATE.astype(int) * 1000 + d.COUNTY.astype(int)
d["fips"] = d.fips.replace({46102: 46113})   # Oglala Lakota County, South Dakota, under its earlier code (Shannon)
d["black"] = (d.NHBA_MALE + d.NHBA_FEMALE) / d.TOT_POP
d["hispanic"] = (d.H_MALE + d.H_FEMALE) / d.TOT_POP
assert d.fips.is_unique and d[["black", "hispanic"]].apply(lambda s: s.between(0, 1).all()).all()
f = pd.read_csv(frame, usecols=["fips"]).fips.astype(int).unique()
print("counties in the source", len(d), "; in the frame", len(f), "; frame counties without a value", sorted(set(f) - set(d.fips)))
national = (d.black * d.TOT_POP).sum() / d.TOT_POP.sum(), (d.hispanic * d.TOT_POP).sum() / d.TOT_POP.sum()
print("national shares, Black and Hispanic:", [round(x, 3) for x in national], "(2010 census: 0.122 and 0.163)")
d[["fips", "black", "hispanic"]].sort_values("fips").to_csv(out, index=False, float_format="%.6f")
