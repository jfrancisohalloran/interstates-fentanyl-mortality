"""Could a fall in reports of other drugs have set the states' arrival dates? (Supplement, Section S5)

A state's arrival date is the first of two half-years in a row in which fentanyl made up 1% or more of its reports of the 50 drugs reported most
often nationally; its date of first appearance is the first half-year at 0.5% or more. That share also rises when laboratories report fewer
other drugs. Here each state's reports of other drugs are held at their average over earlier years, so that only fentanyl's own reports can
move the share, and each state is dated again by the same two rules.

Reads: fentanyl_state_halfyear.csv and top50_state_halfyear.csv in NFLIS_DIR (NFLIS-Drug reports by state and half-year, from DEA's public
query tool); data/mechanism_inputs/arrival_halfyear.csv (the paper's dates and their bootstrap standard deviations, as in Table S45).
Writes one row for each date and each state in the panel, the 48 contiguous states and the District of Columbia: the paper's date, the date with
other drugs' reports held at their 2017-2019 or 2014-2016 average, and the bootstrap standard deviation. Dates only, no numbers of reports.
Usage: python3.13 -I code/283_arrival_dates_other_drugs.py NFLIS_DIR out/arrival_dates_other_drugs.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

src, out = Path(sys.argv[1]), sys.argv[2]
KEY = ["st_fips", "state", "year", "half"]
HELD = {"held_2017_2019": (2017, 2019), "held_2014_2016": (2014, 2016)}

t = pd.read_csv(src / "top50_state_halfyear.csv").merge(pd.read_csv(src / "fentanyl_state_halfyear.csv"), on=KEY, how="left")
t["fent"] = t.fent_category_reports.fillna(0)
t["other"] = t.top50_reports - t.fent
t["h"] = 2 * t.year + t.half - 1                                   # half-years numbered in order
RULES = {"1% of reports, twice in a row": (.01, True, "arr_p1_persist"), "first appearance, 0.5% of reports": (.005, False, "arr_p05")}
a = pd.read_csv("data/mechanism_inputs/arrival_halfyear.csv")
a = a[~a.st_fips.isin([2, 15])]                                    # Alaska and Hawaii are not in the panel
t = t[t.st_fips.isin(a.st_fips) & (t.top50_reports > 0)].sort_values(["st_fips", "h"])


def date(h, share, cut, twice):
    """The middle of the first half-year at the cut or above (for the 1% date, one whose next half-year is there too), in years."""
    at = set(h[share >= cut])
    first = [x for x in sorted(at) if not twice or x + 1 in at]
    return first[0] // 2 + (.75 if first[0] % 2 else .25) if first else np.nan


n = t.groupby("year").other.sum()
print("reports of the other drugs in all these states, against their yearly average in 2017-2019: "
      + ", ".join(f"{y} {n[y] / n.loc[2017:2019].mean():.2f}" for y in range(2016, 2025)))
rows = []
for rule, (cut, twice, col) in RULES.items():
    for st, d in t.groupby("st_fips"):
        h = d.h.to_numpy()
        r = {"rule": rule, "st_fips": st, "state": d.state.iloc[0], "own": date(h, (d.fent / d.top50_reports).to_numpy(), cut, twice)}
        for name, (lo, hi) in HELD.items():
            r[name] = date(h, (d.fent / (d.fent + d.other[d.year.between(lo, hi)].mean())).to_numpy(), cut, twice)
        x = a[a.st_fips == st].iloc[0]
        rows.append(r | {"paper": x[col], "sd": x[col + "_sd"]})
r = pd.DataFrame(rows)
for rule, x in r.groupby("rule", sort=False):
    print(f"\n{rule}: {len(x)} states; the paper's date comes back from the counts in {int((x.own == x.paper).sum())}; dated in 2020: "
          f"{int(x.paper.between(2020, 2021).sum())}; dated later: {', '.join(x.state[x.paper > 2021]) or 'none'}")
    print("  Oregon and Washington:", ", ".join(f"{v:.2f}" for v in x.paper[x.state.isin(["OR", "WA"])]), "(.25 is a year's first half, .75 its second)")
    for name in HELD:
        m = x[name] - x.paper
        far = x[m.abs() > .5]
        print(f"  {name}: same date in {int((m == 0).sum())} of {len(x)}, later in {int((m > 0).sum())}, earlier in {int((m < 0).sum())}; average move "
              f"{m.abs().mean():.3f} years, against an average bootstrap standard deviation of {x.sd.mean():.3f}; more than half a year in {len(far)}: "
              + ", ".join(f"{s} {v:+.1f}" for s, v in zip(far.state, m[far.index])))
r[["rule", "state", "paper", "held_2017_2019", "held_2014_2016", "sd"]].to_csv(out, index=False, float_format="%.4f")
