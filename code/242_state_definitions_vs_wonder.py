"""Do the states' own fentanyl counts match WONDER's synthetic-opioid counts?

The Supplement says the seven states' definitions were not checked against WONDER. This script checks the five states that publish
every count (Connecticut, Maryland, Minnesota, Tennessee, Virginia): it sums each state's own place counts by year and sets the sum
beside WONDER's state total of drug-poisoning deaths with T40.4, by state of residence, 2014-2024.

Plan and reading rule. The ratio of the state's own total to WONDER's is computed for each state and year
and for 2021-2023 together, the window of the levels models. A ratio between 0.80 and 1.25 in 2021-2023 reads as agreement. A ratio
outside it reads as a different definition, to be named in the Supplement. Maryland counts by place of occurrence and Virginia by
locality of injury, so some gap is expected there; Minnesota's count is T40.4 itself, so it should sit near 1. The check says
nothing about how the counts are spread across counties.

Totals under 10 are not written. Usage:  python -I code/242_state_definitions_vs_wonder.py ANNUAL_CSV WONDER_1999_2020 WONDER_2018_2024 OUT_CSV
"""
import sys
import pandas as pd

annual, w1, w2, out = sys.argv[1:5]
FIPS = {"CT": "09", "MD": "24", "MN": "27", "TN": "47", "VA": "51"}
a = pd.read_csv(annual, dtype={"place": str})
a = a[a.source.isin(FIPS) & a.year.between(2014, 2024)]
assert (a.lo == a.hi).all(), "a state in the list hides counts"
own = a.groupby(["source", "year"]).agg(own=("lo", "sum"), places=("place", "nunique")).reset_index()

def wonder(f):
    w = pd.read_csv(f, sep="\t", dtype=str)
    w["fips"] = w.state.str.extract(r"\((\d\d)\)")
    w["wonder"] = pd.to_numeric(w.deaths.str.replace(",", ""), errors="coerce")
    w["year"] = pd.to_numeric(w.year.str.extract(r"(\d{4})")[0])
    return w[["fips", "year", "wonder"]]

wa, wb = wonder(w1), wonder(w2)
w = pd.concat([wa[wa.year < 2018], wb]).dropna(subset=["year"])
own["fips"] = own.source.map(FIPS)
d = own.merge(w, on=["fips", "year"], how="left")
d["ratio"] = d.own / d.wonder
d.loc[(d.own < 10) | (d.wonder < 10), ["own", "wonder", "ratio"]] = float("nan")
late = d[d.year.between(2021, 2023)].groupby("source").agg(own=("own", "sum"), wonder=("wonder", "sum"), years=("year", "nunique")).reset_index()
late["ratio"] = late.own / late.wonder
late["year"] = "2021-2023"
res = pd.concat([d[["source", "year", "places", "own", "wonder", "ratio"]], late[["source", "year", "own", "wonder", "ratio"]]])
res.to_csv(out, index=False)
print(d.pivot(index="year", columns="source", values="ratio").round(2).to_string())
print(late.round(3).to_string(index=False))
ov = wa[wa.year.between(2018, 2020)].merge(wb, on=["fips", "year"], suffixes=("_final", "_prov"))
ov = ov[ov.fips.isin(FIPS.values())]
print("final against provisional WONDER, 2018-2020, largest gap:", (ov.wonder_final / ov.wonder_prov - 1).abs().max().round(4))
