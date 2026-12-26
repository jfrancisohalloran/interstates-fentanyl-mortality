"""Do the draws for suppressed counts rise after arrival as the true counts do? (Supplement, Section S6)

The imputation (code/84) draws each suppressed count between 1 and 9 from the model and makes no use of the state totals, so those totals can
check it. The true average for a state and year is its published total less its visible county counts, divided by its number of suppressed
counts. Both averages are set out by years since arrival: the calendar year less the year of the state's arrival date.

Reads: IMPUTED_CSV, written by code/84 with MI_CELLS set (by state and year, the number of suppressed counts and their mean draw);
wonder_t404_state_year_1999_2020.tsv and wonder_t404_state_year_2018_2024.tsv in TOTALS_DIR (CDC WONDER, state totals of deaths with T40.4);
the county files and the arrival dates in data/mechanism_inputs.
Prints and writes averages over hundreds of suppressed counts, never one state's or one county's.
Usage: python3.13 -I code/284_imputed_vs_true_average.py IMPUTED_CSV TOTALS_DIR out/imputed_vs_true_average.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

imputed, totals, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
IN = Path("data/mechanism_inputs")
FILES = (("wonder_mcd_synth_t404.tsv", "wonder_t404_state_year_1999_2020.tsv", range(2010, 2018)),
         ("wonder_sr_synth_2018_2024.tsv", "wonder_t404_state_year_2018_2024.tsv", range(2018, 2025)))
county, state = [], []
for c, s, years in FILES:
    x = pd.read_csv(IN / c, sep="\t", dtype=str)
    x = x.assign(year=pd.to_numeric(x.year, errors="coerce"), st=x.fips.astype(int) // 1000, hidden=x.deaths.eq("Suppressed"), n=pd.to_numeric(x.deaths, errors="coerce"))
    county.append(x[x.year.isin(years)][["st", "year", "hidden", "n"]])
    y = pd.read_csv(totals / s, sep="\t", dtype=str)
    y = y.assign(st=pd.to_numeric(y.state.str.extract(r"\((\d{2})\)")[0], errors="coerce"), year=pd.to_numeric(y.year, errors="coerce"),
                 total=pd.to_numeric(y.deaths.str.replace(",", ""), errors="coerce"))
    state.append(y[y.year.isin(years)][["st", "year", "total"]])
k = pd.concat(county).groupby(["st", "year"]).agg(shown=("n", "sum"), hidden=("hidden", "sum")).reset_index()
k = k.merge(pd.concat(state), on=["st", "year"], how="left")
k = k[(k.hidden > 0) & k.total.notna()].assign(true=lambda d: (d.total - d.shown) / d.hidden)
assert k.true.between(1, 9).all()                                  # a suppressed count is 1 to 9, so a true average must be too

m = pd.read_csv(imputed)
arr = pd.read_csv(IN / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist
m["since"] = m.year - np.floor(m.st.map(arr))
m["when"] = np.select([m.since < 0, m.since <= 2, m.since <= 5], ["1 before arrival", "2 the year of arrival and two after", "3 the next three years"], "4 later")
j = m.merge(k[["st", "year", "true"]], on=["st", "year"])
print(f"state-years with suppressed counts: {len(m)}; with a published total: {len(j)}")
mean = lambda d, v: np.average(d[v], weights=d.hidden_cells)
r = pd.DataFrame([{"when": w, "suppressed_counts": int(d.hidden_cells.sum()), "drawn": mean(d, "mean_imputed"), "true": mean(d, "true")} for w, d in j.groupby("when")])
r["five_less_true"] = 5 - r.true
print(r.round(3).to_string(index=False))
print(f"correlation of the two averages across state-years: {np.corrcoef(j.mean_imputed, j.true)[0, 1]:.2f}")
r.to_csv(out, index=False, float_format="%.4f")
