"""A county arrival clock for fentanyl from the Indiana State Police laboratories' own dates, as a second supply-side check on
whether connected counties were reached sooner. Section 35 already asked this with two groups of counties
(99_indiana_supply.R, 103's shift and scale): no head start, with power to see only a full year. This asks it county by
county.

Plan and reading rules, written before the run.
Data: the source folders copy of the laboratory file (md5 d5d877972f09dd7addf2abf3c0dc4563, the same file 96 read). Indiana rows with a county,
Marion County left out because it has its own laboratory, rows marked Withdrawn dropped. A case is one laboratory number, dated by
its earliest submit date. A fentanyl case has fentanyl or an analogue among its drugs. Counties and their interstate density,
population and grouping are 96's INlab places.
Rule for the clock: fentanyl turned up in a few cases a year long before the illicit wave, probably pharmaceutical. So the clock
starts on 2013-01-01 and a county's arrival is the submit date of its third fentanyl case from then on. Counties not reached by
2020-12-31 are censored.
Main model: Cox regression of time to arrival on interstate density (SD within Indiana), log population and the log of one plus
the county's drug cases of 2010-2012, which holds how much the county sends to the laboratory.
Variants: the first case in place of the third; the first case holding heroin and fentanyl together; the third case dated by
report date; the main model without the case-volume control.
Second model, which a larger market cannot produce: among counties with at least 20 fentanyl cases in 2013-2020, the date by which
a quarter of the county's own fentanyl cases had been submitted, regressed on interstate density and log population (HC1).
Reading rules: a county with more seizures reaches its third case sooner, so a hazard ratio above one in the main model alone reads
"sooner or more", as the paper's fixed-line onset does. Connected counties were reached sooner only if the main hazard ratio's 95%
interval lies above one and the second model's slope has a 95% interval below zero. If both intervals include no difference, the
laboratory dates show no head start, and the intervals say how large a head start they could have missed.
Usage: python -I code/237_indiana_county_clock.py LAB_CSV PLACES_CSV OUT_CSV. Output holds model estimates only."""
import sys
import numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.duration.hazard_regression import PHReg

lab_csv, places_csv, out_csv = sys.argv[1:4]
START, END = pd.Timestamp("2013-01-01"), pd.Timestamp("2020-12-31")
il = pd.read_csv(lab_csv, dtype=str)
cf = pd.to_numeric(il.COUNTY_FIPS, errors="coerce")
il = il[(il.STATE == "IN") & cf.notna() & (cf != 97) & ~il.DRUG.fillna("").str.contains("Withdrawn", case=False)].copy()
il["place"] = (18000 + pd.to_numeric(il.COUNTY_FIPS)).astype(int).astype(str)
il["ts"] = pd.to_datetime(il.SUBMIT_DATE, format="%m/%d/%Y", errors="coerce")
il["tr"] = pd.to_datetime(il.REPORT_DATE, format="%m/%d/%Y", errors="coerce")
il["f"] = il.DRUG.str.contains("fentan", case=False, na=False)
il["h"] = il.DRUG.str.contains("heroin", case=False, na=False)
cs = il.groupby("LAB_NUMBER_HASHED").agg(place=("place", "first"), ts=("ts", "min"), tr=("tr", "min"), f=("f", "any"), h=("h", "any")).dropna(subset=["ts"])
P = pd.read_csv(places_csv, dtype={"place": str}); P = P[(P.source == "INlab") & (P["pop"] > 0)].set_index("place")
P["dz"] = (P.density - P.density.mean()) / P.density.std()
P["lpop"] = np.log(P["pop"])
pre = cs[(cs.ts >= "2010-01-01") & (cs.ts < "2013-01-01")].groupby("place").size()
P["lvol"] = np.log1p(pre.reindex(P.index).fillna(0))
rows = []

def clock(sel, datecol, k):
    d = cs[sel & (cs[datecol] >= START) & (cs[datecol] <= END)].sort_values(datecol)
    return d.groupby("place")[datecol].apply(lambda s: s.iloc[k - 1] if len(s) >= k else pd.NaT).reindex(P.index)

def cox(name, arr, cols):
    ev = arr.notna().to_numpy()
    t = ((arr.fillna(END) - START).dt.days / 365.25).to_numpy()
    m = PHReg(t, P[cols].to_numpy(), status=ev.astype(int), ties="efron").fit()
    for c, b, se in zip(cols, m.params, m.bse):
        rows.append(dict(model=name, term=c, b=b, se=se, hr=np.exp(b), lo=np.exp(b - 1.96 * se), hi=np.exp(b + 1.96 * se),
                         z=b / se, n=len(P), events=int(ev.sum()), median_arrival=float(np.nanmedian(2013 + t[ev])) if ev.any() else np.nan))

full = ["dz", "lpop", "lvol"]
cox("main: third fentanyl case, submit date", clock(cs.f, "ts", 3), full)
cox("first fentanyl case", clock(cs.f, "ts", 1), full)
cox("first case with heroin and fentanyl", clock(cs.f & cs.h, "ts", 1), full)
cox("third fentanyl case, report date", clock(cs.f, "tr", 3), full)
cox("main without case volume", clock(cs.f, "ts", 3), ["dz", "lpop"])

# Second model: the date a quarter of the county's own fentanyl cases had been submitted
fc = cs[cs.f & (cs.ts >= START) & (cs.ts <= END)].sort_values("ts")
q25 = fc.groupby("place").ts.apply(lambda s: s.iloc[int(np.ceil(.25 * len(s))) - 1] if len(s) >= 20 else pd.NaT).reindex(P.index)
ok = q25.notna()
y = 2013 + (q25[ok] - START).dt.days / 365.25
m = sm.OLS(y.to_numpy(), sm.add_constant(P.loc[ok, ["dz", "lpop"]]).to_numpy()).fit(cov_type="HC1")
for c, b, se in zip(["const", "dz", "lpop"], m.params, m.bse):
    rows.append(dict(model="own quarter mark, years, counties with 20 or more fentanyl cases", term=c, b=b, se=se, lo=b - 1.96 * se, hi=b + 1.96 * se,
                     z=b / se, n=int(ok.sum()), events=int(ok.sum()), median_arrival=float(y.median())))
out = pd.DataFrame(rows); out.to_csv(out_csv, index=False)
pd.set_option("display.width", 220)
print(out[out.term.isin(["dz", "lpop", "lvol"])].round(3).to_string(index=False))
print("correlation of interstate density with log population:", round(float(np.corrcoef(P.dz, P.lpop)[0, 1]), 2), "and with case volume:", round(float(np.corrcoef(P.dz, P.lvol)[0, 1]), 2))
