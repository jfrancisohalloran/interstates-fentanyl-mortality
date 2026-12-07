"""Test 1's follow-up in Florida (SCOPING_theory_tests.md): did fentanyl rise first near Miami's international mail
centre, as mail-order supply predicts, or first in the north, as a wave coming down from New York predicts? In Florida
the two point in opposite directions (Miami is the far south). Miami is also a big drug hub and port, so "south first"
can't separate mail from hub; "north first" counts against mail.

Data: the Florida Medical Examiners Commission's fentanyl deaths (cause of death; fentanyl analogues added from 2016,
when the reports list them apart), by ME district and half-year, 2014-2024 (data/raw/fl_me_reports/,
63_pull_florida_me.py): the first half from each interim report, the second as the annual minus the interim.
Each district's rise: the first half-year at which its deaths over the trailing year (two half-years) reach 25% of their
own maximum. Its distances (population-weighted over its counties, T.bin road minutes): to Miami-Dade, home of the mail
centre, and to New York City.
Statistic: Spearman rho of the rise against travel time to Miami (mail-first: positive; New York wave: negative), over
the districts with at least 100 fentanyl deaths in the window; p by permutation (9,999 shuffles).
Simulation (sim): synthetic half-yearly deaths for the real districts and populations, with a take-off 0.5 years later per
SD of travel time to Miami (south), 0.5 years earlier per SD (north), or neither (null); the threshold for each tail is
the null world's 5th/95th percentile.
Usage (repo root):  python -I code/119_florida_mail_wave.py real out/halfyear/florida_mail_wave.csv
                    python -I code/119_florida_mail_wave.py sim out/halfyear/florida_mail_wave_sim.csv 2000
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
FL, SP = ROOT / "data" / "raw" / "fl_me_reports", ROOT / "data" / "spread"
NYC = [36005, 36047, 36061, 36081, 36085]
PERIODS = [(y, h) for y in range(2014, 2025) for h in (1, 2)]


def districts():
    m = pd.read_csv(FL / "fl_me_district_counties.csv")
    c = pd.read_csv(SP / "counties.csv"); n = len(c); ix = pd.Series(np.arange(n), index=c.fips)
    T = np.fromfile(SP / "T.bin", dtype=np.float32).reshape(n, n)
    m = m[m.county_fips.isin(ix.index)].copy()
    m["pop"] = m.county_fips.map(c.set_index("fips").pop2013)
    m["tt_miami"] = T[ix[m.county_fips].to_numpy(), ix[12086]]
    m["tt_nyc"] = T[ix[m.county_fips].to_numpy()][:, ix[NYC].to_numpy()].min(1)
    w = lambda g, v: np.average(g[v], weights=g["pop"])
    return m.groupby("me_district").apply(lambda g: pd.Series({"pop": g["pop"].sum(), "tt_miami": w(g, "tt_miami"),
                                                                "tt_nyc": w(g, "tt_nyc")}), include_groups=False)


def series():
    d = pd.read_csv(FL / "fl_me_fentanyl_district_year.csv")
    d = d[d.data_year.between(2014, 2024)].copy()
    inc = d.fentanyl_includes_analogs.fillna(0).astype(bool) if "fentanyl_includes_analogs" in d else False
    d["v"] = d.fentanyl_cause.fillna(0) + np.where(inc, 0, d.fentanyl_analog_cause.fillna(0))
    a = d.pivot_table(index=["me_district", "data_year"], columns="edition_type", values="v", aggfunc="sum")
    out = {}
    for (k, y), r in a.iterrows():
        out[(k, y, 1)] = r.get("interim", np.nan); out[(k, y, 2)] = r.get("annual", np.nan) - r.get("interim", np.nan)
    s = pd.Series(out).unstack([1, 2]).reindex(columns=pd.MultiIndex.from_tuples(PERIODS))
    return s.clip(lower=0)


def rise(Y):
    """First half-year index at which the trailing two-period sum reaches 25% of its maximum (rows: districts)."""
    R = np.full(Y.shape, np.nan); R[:, 1:] = Y[:, 1:] + Y[:, :-1]
    ok = R >= .25 * np.nanmax(R, axis=1, keepdims=True)
    return np.argmax(np.nan_to_num(ok, nan=0).astype(bool), axis=1) / 2.


def real(out, n=9999):
    D = districts(); S = series().reindex(D.index)
    keep = S.sum(1) >= 100
    D, S = D[keep], S[keep]
    r = rise(S.fillna(0).to_numpy(float))
    rho = stats.spearmanr(r, D.tt_miami).statistic
    rng = np.random.default_rng(20261102)
    null = np.array([stats.spearmanr(rng.permutation(r), D.tt_miami).statistic for _ in range(n)])
    res = pd.DataFrame({"district": D.index, "rise_year": 2014 + r, "tt_miami_min": D.tt_miami.round(), "tt_nyc_min": D.tt_nyc.round(),
                        "pop2013": D["pop"].astype(int)})
    res.to_csv(out, index=False)
    print(res.sort_values("tt_miami_min").to_string(index=False))
    print(f"districts {len(r)}; rho(rise, travel time to Miami) = {rho:+.3f}; p (mail-first, rho > 0) = {(1 + np.sum(null >= rho)) / (1 + n):.4f};"
          f" p (New York first, rho < 0) = {(1 + np.sum(null <= rho)) / (1 + n):.4f}")


def sim(out, reps):
    rng = np.random.default_rng(20261103)
    D = districts(); S = series().reindex(D.index); D = D[S.sum(1) >= 100]
    t = np.array([y + (h - .5) / 2 for y, h in PERIODS])
    zt = ((D.tt_miami - D.tt_miami.mean()) / D.tt_miami.std()).to_numpy()
    rows = []
    for world, sh in (("null", 0), ("south", .5), ("north", -.5)):
        for r in range(reps):
            d0 = 2016 + rng.normal(0, .8, len(D)) + sh * zt   # take-off; south: later the farther from Miami
            pl = 30 * np.exp(rng.normal(0, .5, len(D)))
            mu = D["pop"].to_numpy()[:, None] / 1e5 * (.5 + pl[:, None] / (1 + np.exp(-(t[None, :] - d0[:, None]) / .8))) / 2
            Y = rng.poisson(mu * rng.gamma(5, .2, mu.shape)).astype(float)
            rows.append(dict(world=world, rep=r, rho=stats.spearmanr(rise(Y), D.tt_miami).statistic))
    d = pd.DataFrame(rows); d.to_csv(out, index=False)
    q = d[d.world == "null"].rho.quantile([.05, .95])
    print(f"null 5th/95th percentiles {q.iloc[0]:+.3f} / {q.iloc[1]:+.3f}")
    print(d.groupby("world").rho.agg(mean="mean", above_95=lambda v: (v > q.iloc[1]).mean(), below_5=lambda v: (v < q.iloc[0]).mean()).round(3).to_string())


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "real":
        real(a[1])
    else:
        sim(a[1], int(a[2]))
