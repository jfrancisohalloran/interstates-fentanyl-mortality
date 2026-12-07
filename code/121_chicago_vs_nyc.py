"""Test 1's follow-up in Tennessee and Kentucky (SCOPING_theory_tests.md): mail access against the eastern wave, on
counts with little or no suppression. In both states the nearest international mail centre is Chicago's, and nearness to
Chicago runs against nearness to New York (Tennessee, r = -0.47) or apart from it (Kentucky, r = -0.03), so the two can
be told apart, as in Florida (119_florida_mail_wave.py).

Groups: counties above the state's median of nearness to Chicago's centre (log road minutes, T.bin), residualised on
nearness to New York City, log population and urbanicity, against those below; and, the other way round, nearness to New
York residualised on nearness to Chicago, log population and urbanicity. Each grouping is fitted with
103_unsup_shift_scale.py's shift and scale (fentanyl deaths by year: Tennessee 2013-2023, Kentucky 2011-2018 and
2021-2023 with hidden counts of 1-4 at 2.5); p from 999 permutations of the labels within the state, intervals from 499
resamples. Mail-order supply predicts a positive shift for the Chicago grouping; the eastern wave, for the New York one.
Writes out/halfyear/chicago_vs_nyc.csv.
Usage (repo root):  python -I code/121_chicago_vs_nyc.py
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("ss", ROOT / "code" / "103_unsup_shift_scale.py")
ss = importlib.util.module_from_spec(spec); spec.loader.exec_module(ss)
c = pd.read_csv(ROOT / "data" / "spread" / "counties.csv"); n = len(c); ix = pd.Series(np.arange(n), index=c.fips)
T = np.fromfile(ROOT / "data" / "spread" / "T.bin", dtype=np.float32).reshape(n, n)
near_chi = pd.Series(-np.log1p(T[:, ix[17031]]), index=c.fips)
near_nyc = pd.Series(-np.log1p(T[:, ix[[36005, 36047, 36061, 36081, 36085]].to_numpy()].min(1)), index=c.fips)
urban = pd.read_csv(ROOT / "data" / "swan_mech" / "frame.csv", usecols=["fips", "urban"]).drop_duplicates("fips").set_index("fips").urban

sh = ss.load_real(ss.shells(2023))
rng = np.random.default_rng(20261104)
rows = []
for s in ("TN", "KY"):
    z = sh[s]; p = z["p"]; f = p.place.astype(int)
    keep = f.isin(near_chi.index).to_numpy()
    z = dict(z, Y=z["Y"][keep], E=z["E"][keep]); f = f[keep]
    a, b = near_chi[f].to_numpy(), near_nyc[f].to_numpy()
    base = [np.ones(len(f)), np.log(p["pop"].to_numpy(float)[keep]), f.map(urban).fillna(0).to_numpy()]
    for name, y, other in (("nearer Chicago (mail centre), New York held", a, b), ("nearer New York, Chicago held", b, a)):
        X = np.column_stack(base + [other])
        r = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
        lab = r > np.median(r)
        sft, lsc = ss.one(z, lab)
        pm = np.array([ss.one(z, rng.permutation(lab)) for _ in range(999)])
        ic, ir = np.where(lab)[0], np.where(~lab)[0]
        bs = np.array([ss.one(dict(z, Y=z["Y"][idx], E=z["E"][idx]), np.r_[np.ones(len(ic), bool), np.zeros(len(ir), bool)])
                       for idx in (np.r_[rng.choice(ic, len(ic)), rng.choice(ir, len(ir))] for _ in range(499))])
        rows.append(dict(state=s, grouping=name, counties=int(len(lab)), shift_years=sft, shift_lo=np.quantile(bs[:, 0], .05),
                         shift_hi=np.quantile(bs[:, 0], .95), p_earlier=(1 + np.sum(pm[:, 0] >= sft)) / 1000,
                         scale=np.exp(lsc), p_deeper=(1 + np.sum(pm[:, 1] >= lsc)) / 1000))
        print(rows[-1])
out = pd.DataFrame(rows)
out.to_csv(ROOT / "out" / "halfyear" / "chicago_vs_nyc.csv", index=False)
print(out.round(3).to_string(index=False))
