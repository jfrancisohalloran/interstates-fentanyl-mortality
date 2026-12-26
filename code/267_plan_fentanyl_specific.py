"""Is the extra height fentanyl's own, or do the routes' counties run higher on every drug death after arrival? In the county
sources with complete counts and a drug-death series without fentanyl after arrival (TN, KY, WI, MN, MD; Virginia's series
stops in 2013), within each state, three Poisson or binomial regressions in 2021-2023, each on the 1947 plan (standardised
within the source) with code/107's "prior+more+1950" controls (log population, log prior drug deaths without fentanyl, Table
1's controls, log 1950 population and growth since 1950), robust SEs, pooled by inverse variance: (1) fentanyl deaths
(code/107's outcome, for reference); (2) drug deaths without fentanyl; (3) fentanyl's share of drug deaths (binomial:
fentanyl deaths out of all drug deaths).
Predictions: if the routes' extra is a fentanyl supply that is denser or more lethal there, (1) is above
zero, (2) near zero and (3) above zero. If the routes' counties are more vulnerable to any drug, (2) is about as large as (1) and
(3) near zero.
Usage (repo root):  python -I code/267_plan_fentanyl_specific.py data/pop1950/cencounts.csv
Writes out/halfyear/plan_fentanyl_specific.csv.
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]


def mod(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "code" / file)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


ss = mod("ss", "103_unsup_shift_scale.py")
bl = mod("bl", "105_unsup_baseline.py")
FR = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "frame.csv", usecols=["fips", "econ_distress", "rx_log", "ntl", "urban", "density"])
FR = FR.drop_duplicates("fips").assign(place=lambda d: d.fips.astype(str)).set_index("place").drop(columns="fips")
PL = pd.read_csv(ROOT / "out" / "plan1947.csv").assign(place=lambda d: d.fips.astype(str)).set_index("place").plan47
cc = pd.read_csv(sys.argv[1], dtype={"fips": str})
cc = cc[~cc.fips.str.endswith("000") & ~cc.fips.str.contains(r"\.")]
P50 = pd.to_numeric(cc.set_index(cc.fips.astype(int).astype(str)).pop1950, errors="coerce")
LATE = [2021, 2022, 2023]
sh = ss.load_real(ss.shells(2023))
rows = []
for s in ["TN", "KY", "WI", "MN", "MD"]:
    z = sh[s]; p = z["p"].reset_index(drop=True)
    keep = (p.place.map(PL).notna() & p.place.map(P50).gt(0)).to_numpy()
    Y, E = z["Y"][keep], z["E"][keep]; t = np.floor(z["t"]).astype(int); p = p[keep].reset_index(drop=True)
    v = p.place.map(PL).to_numpy(float); plan = (v - v.mean()) / v.std()
    l50 = np.log(p.place.map(P50).to_numpy(float))   # growth since 1950 is log population less this, so with both in the model it is held constant too
    nf = bl.before[s].unstack()
    have = [y for y in LATE if y in nf.columns]
    if len(have) < len(LATE):
        print(s, "lacks drug deaths without fentanyl in", sorted(set(LATE) - set(have))); continue
    pre = [y for y in range(2005, 2024) if y + 1 <= p.arrival.iloc[0]]
    b = nf.reindex(index=p.place, columns=pre)
    yrs = b.notna().any().sum()
    prior = np.log1p(b.fillna(0).sum(1).to_numpy() / (p["pop"].to_numpy() / 1e5 * max(yrs, 1)))
    late = np.isin(t, LATE)
    fen = Y[:, late].sum(1); off = np.log(E[:, late].sum(1))
    non = nf.reindex(index=p.place, columns=LATE).fillna(0).sum(1).to_numpy()
    X = np.column_stack([np.ones(len(p)), plan, np.log(p["pop"]), prior, FR.reindex(p.place).to_numpy(float), l50])
    ok = np.isfinite(X).all(1)
    for name, fit in (("fentanyl deaths", lambda: sm.GLM(fen[ok], X[ok], family=sm.families.Poisson(), offset=off[ok])),
                      ("drug deaths without fentanyl", lambda: sm.GLM(non[ok], X[ok], family=sm.families.Poisson(), offset=off[ok])),
                      ("fentanyl share of drug deaths", lambda: sm.GLM(np.column_stack([fen, non])[ok & (fen + non > 0)], X[ok & (fen + non > 0)],
                                                                        family=sm.families.Binomial()))):
        m = fit().fit(cov_type="HC0")
        rows.append(dict(source=s, outcome=name, b=m.params[1], se=m.bse[1], n=int(m.nobs), fen=int(fen[ok].sum()), non=int(non[ok].sum())))
r = pd.DataFrame(rows)
for name in r.outcome.unique():
    x = r[r.outcome == name]; w = 1 / x.se ** 2
    rows.append(dict(source="pooled", outcome=name, b=(w * x.b).sum() / w.sum(), se=1 / np.sqrt(w.sum()), n=int(x.n.sum()),
                     fen=int(x.fen.sum()), non=int(x.non.sum())))
r = pd.DataFrame(rows).assign(z=lambda d: d.b / d.se)
r.to_csv(ROOT / "out" / "halfyear" / "plan_fentanyl_specific.csv", index=False)
print(r.round(3).to_string(index=False))
