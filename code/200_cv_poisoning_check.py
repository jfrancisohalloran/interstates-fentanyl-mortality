"""Checks whether drug deaths coded under a cardiovascular underlying cause are large enough, and uneven enough across
states or across the years after fentanyl arrived, to change the paper's results. Fang et al. 2026 found deaths with a
circulatory underlying cause (I00-I99) and accidental drug poisoning (X40-X44) as a contributing cause rising, fastest
after 2014. Every count in the paper uses an overdose underlying cause (Drug/Alcohol Induced Causes D1 to D4), so these
deaths are left out of it.
Inputs: the user's own CDC WONDER downloads, pulled as README.txt describes for the county files but grouped by State,
then Year, and saved as WONDER exports them: tab-separated, with its Notes, State Code, Year Code, Deaths and Population
columns. Multiple Cause of Death 1999-2020 (D77) gives 2010-2017 and Multiple Cause of Death 2018-2024, Single Race (D157)
gives 2018-2024; the 2018-2020 overlap of the two is compared as a check. RAW_DIR holds four files:
  wonder_cv_x40x44_state_year_2010_2020.tsv   D77, years 2010-2020, underlying cause I00-I99, multiple cause X40-X44
  wonder_cv_x40x44_state_year_2018_2024.tsv   D157, years 2018-2024, the same causes
  wonder_od_d1d4_state_year_2010_2020.tsv     D77, years 2010-2020, underlying cause D1 to D4
  wonder_od_d1d4_state_year_2018_2024.tsv     D157, years 2018-2024, underlying cause D1 to D4
Suppressed cells (1-9 deaths) are bounded 1 and 9, with 5 as the middle. STATE_ARRIVAL_CSV has one row per state, with st
(its FIPS code), ab (its abbreviation) and arrival (the year fentanyl arrived there, as the paper dates it); the paper's
run read out/brms_state_slopes_annotated.csv.
Output: OUT_CSV with each state's left-out share before and after arrival, and its overdose growth with and without the
left-out deaths; shares and ratios only, so no count of 1-9 is written. Nothing here is published as a count.
Usage:  python3 -I code/200_cv_poisoning_check.py RAW_DIR STATE_ARRIVAL_CSV OUT_CSV
"""
import os
import sys

import numpy as np
import pandas as pd

raw, arr_f, out_f = sys.argv[1:4]


def load(name):
    d = pd.read_csv(os.path.join(raw, name), sep="\t", dtype=str)
    d = d[d["Notes"].isna() & d["State Code"].notna()].copy()
    d["st"] = d["State Code"].astype(int)
    d["year"] = d["Year Code"].astype(int)
    sup = d["Deaths"].eq("Suppressed")
    n = pd.to_numeric(d["Deaths"], errors="coerce")
    d["lo"], d["mid"], d["hi"] = n.where(~sup, 1), n.where(~sup, 5), n.where(~sup, 9)
    d["pop"] = pd.to_numeric(d["Population"], errors="coerce")
    return d[["st", "year", "lo", "mid", "hi", "pop"]]


cv_a, cv_b = load("wonder_cv_x40x44_state_year_2010_2020.tsv"), load("wonder_cv_x40x44_state_year_2018_2024.tsv")
od_a, od_b = load("wonder_od_d1d4_state_year_2010_2020.tsv"), load("wonder_od_d1d4_state_year_2018_2024.tsv")
for nm, a, b in (("cardiovascular", cv_a, cv_b), ("overdose", od_a, od_b)):
    m = a[a.year >= 2018].merge(b[b.year <= 2020], on=["st", "year"], suffixes=("_a", "_b"))
    print(f"{nm}, 2018-2020 overlap: national {m.mid_a.sum():.0f} in D77 vs {m.mid_b.sum():.0f} in D157; "
          f"cells differing {(m.mid_a != m.mid_b).sum()} of {len(m)}")
cv = pd.concat([cv_a[cv_a.year <= 2017], cv_b])
od = pd.concat([od_a[od_a.year <= 2017], od_b])
d = od.merge(cv, on=["st", "year"], suffixes=("_od", "_cv"))

print("\nNational, by year: overdose-coded deaths, cardiovascular-coded drug deaths (middle; bounds), left-out share of both")
nat = d.groupby("year")[["mid_od", "lo_cv", "mid_cv", "hi_cv"]].sum()
nat["share"] = nat.mid_cv / (nat.mid_od + nat.mid_cv)
for y, r in nat.iterrows():
    print(f"  {y}: {r.mid_od:8.0f}  {r.mid_cv:5.0f} ({r.lo_cv:.0f}-{r.hi_cv:.0f})  {r.share:.2%}")

arr = pd.read_csv(arr_f)[["st", "ab", "arrival"]]
d = d.merge(arr, on="st", how="inner")
rows = []
for (st, ab, a), g in d.groupby(["st", "ab", "arrival"]):
    pre, post = g[g.year < a], g[g.year >= a]
    if len(pre) < 2 or len(post) < 2:
        continue
    sh = lambda x: x.mid_cv.sum() / (x.mid_od.sum() + x.mid_cv.sum())
    rate = lambda x, c: (x.mid_od.sum() + c * x.mid_cv.sum()) / x["pop_od"].sum()
    rows.append(dict(st=st, state=ab, arrival=a, share_pre=sh(pre), share_post=sh(post),
                     share_any_suppressed=bool((g.mid_cv == 5).any() and g.lo_cv.ne(g.hi_cv).any()),
                     growth_od=np.log(rate(post, 0) / rate(pre, 0)), growth_with_cv=np.log(rate(post, 1) / rate(pre, 1))))
s = pd.DataFrame(rows)
s["share_change"] = s.share_post - s.share_pre
s["growth_diff"] = s.growth_with_cv - s.growth_od
s.round(5).to_csv(out_f, index=False)

print(f"\n{len(s)} states with at least two years before and after arrival")
print(f"  left-out share before arrival: median {s.share_pre.median():.2%}, range {s.share_pre.min():.2%} to {s.share_pre.max():.2%}")
print(f"  after arrival: median {s.share_post.median():.2%}, range {s.share_post.min():.2%} to {s.share_post.max():.2%}")
print(f"  change in share: median {s.share_change.median():+.2%}; states where it fell {int((s.share_change < 0).sum())}")
print(f"  overdose growth after arrival, log rate ratio: median {s.growth_od.median():.3f}")
print(f"  adding the left-out deaths changes it by: median {s.growth_diff.median():+.4f}, "
      f"range {s.growth_diff.min():+.4f} to {s.growth_diff.max():+.4f}")
print(f"  correlation of growth with and without them across states: {np.corrcoef(s.growth_od, s.growth_with_cv)[0, 1]:.4f}; "
      f"rank {s.growth_od.rank().corr(s.growth_with_cv.rank()):.4f}")
print(f"  correlation of the share change with arrival year: {s.share_change.corr(s.arrival):+.2f}; "
      f"with overdose growth: {s.share_change.corr(s.growth_od):+.2f}")
