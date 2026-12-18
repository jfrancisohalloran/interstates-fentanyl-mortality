"""A test of the reading that speed matters when a drug has to build a market, and not
when it replaces what an existing market sells. Predictions:

  M1  Fentanyl where there was little heroin market before arrival: within states, interstate density with size held brings take-off
      earlier (a negative slope, in years per SD). Where heroin was established, no slope. Low minus established is negative.
  M2  Fentanyl in black-tar states, where powder fentanyl can't be cut into solid tar heroin and came largely as counterfeit pills
      (Ciccarone, 2017; Shover et al., 2020): a negative slope. In white-powder states, none.
  M3  Other supplies on the same test. Heroin, timed where its rise falls inside 2010-2024 (mostly places where it was new): a negative
      slope, as in Kentucky. Stimulants without fentanyl in white-powder states, where methamphetamine was new: negative; in black-tar
      states, where it was established: none. Cocaine without fentanyl, established everywhere: none.
  The reading fails for fentanyl if M1 and M2 show no negative slope where fentanyl had a market to build. It fails as a general
  claim if no new supply in M3 shows a lead, which would make Kentucky's heroin an exception.

  Also Griliches's (1957) third parameter, the slope of the rise: years from 25% to 75% of the own peak, on interstate density with size
  held. The specification's question was "faster growth".

Timing as in 127_timing_variance.py: the date a county's deaths first reach 25% (50%) of its own peak, timed only where that line is at least
10 deaths, so no crossing is hidden. Series without fentanyl are differences of two suppressed series, set to the midpoint of their bounds
(the largest error is 4 deaths). Regressions are within state, SEs clustered by state. The simulator is 127's, per outcome: each county's
own plateau, its state's median real take-off, gamma(20) noise (and Poisson alone), counts of 1-9 hidden, 200 replicates; worlds null
(within-state SD a year), lead (and half a year earlier per SD of interstate density) and steep (the rise 15% faster per SD).
Heroin-market and market-type codes: counties.csv's heroin2of3 (at least 10 heroin deaths in two of 2010-2012) and
heroin_market_state.csv (section 17).
Writes out/halfyear/market_building.csv and market_building_sim.csv.
Usage (repo root):  python -I code/135_market_building.py [REPS]
"""
import importlib.util
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("tvar", ROOT / "code" / "127_timing_variance.py")
tvar = importlib.util.module_from_spec(spec); spec.loader.exec_module(tvar)
M, X = tvar.M, Path(os.environ.get("WONDER_X", ROOT / "data" / "wonder_x"))
YEARS, T0 = tvar.YEARS, tvar.YEARS + .5


def series(W, d, f1, f2):
    rows = []
    for f, yrs in ((f1, range(2010, 2018)), (f2, range(2018, 2025))):
        x = pd.read_csv(d / f, sep="\t", dtype=str)
        x = x[x.year.astype(int).isin(yrs) & (x.population != "Missing")]
        rows.append(pd.DataFrame({"fips": x.fips.astype(int), "year": x.year.astype(int), "s": x.deaths == "Suppressed", "v": pd.to_numeric(x.deaths, errors="coerce")}))
    w = pd.concat(rows).assign(lo=lambda d: d.v.where(~d.s, 1), hi=lambda d: d.v.where(~d.s, 9))
    g = w.groupby(["fips", "year"])[["lo", "hi"]].sum(min_count=1)
    return [g[c].unstack().reindex(index=W["fips"], columns=YEARS).to_numpy(float) for c in ("lo", "hi")]


def outcomes(W):
    """Each outcome as (Y with NaN where hidden, hide rule): totals keep WONDER's suppression; series without fentanyl are midpoints."""
    out = {"fentanyl": W["blocks"][0]["Y"]}
    for name, d, a, b, fa, fb in (("heroin", M, "wonder_mcd_heroin_t401.tsv", "wonder_sr_heroin_2018_2024.tsv", "wonder_mcd_heroin_and_fent_t401_x_t404.tsv", "wonder_sr_heroin_and_fent_2018_2024.tsv"),
                                  ("stimulants", X, "wonder_mcd_stim_t436.tsv", "wonder_sr_stim_2018_2024.tsv", "wonder_mcd_stim_and_fent_t436_x_t404.tsv", "wonder_sr_stim_and_fent_2018_2024.tsv"),
                                  ("cocaine", X, "wonder_mcd_cocaine_t405.tsv", "wonder_sr_cocaine_2018_2024.tsv", "wonder_mcd_cocaine_and_fent_t405_x_t404.tsv", "wonder_sr_cocaine_and_fent_2018_2024.tsv")):
        rl, rh = series(W, d, a, b); ql, qh = series(W, d, fa, fb)
        out[name] = np.where(rl == rh, rl, np.nan)
        lo, hi = np.maximum(0, rl - np.minimum(qh, rh)), np.maximum(0, rh - ql)
        out[f"{name} without fentanyl"] = (lo + hi) / 2
        if name == "heroin":
            hmid = (rl + rh) / 2
    return out, hmid


def groups(W, hmid):
    c = pd.read_csv(tvar.SP / "counties.csv").set_index("fips")
    mk = pd.read_csv(ROOT / "data" / "heroin_market_state.csv").set_index("st")
    est = pd.Series(W["fips"]).map(c.heroin2of3).fillna(0).to_numpy() == 1
    pre = np.array([np.nanmean(hmid[i, :max(int(np.floor(a)) - 2010, 1)]) for i, a in enumerate(W["arrival"])]) / W["pop"] * 1e5   # heroin rate before arrival
    white = pd.Series(W["g"]).map(mk.white).to_numpy()
    return dict(all=np.ones(len(est), bool), heroin_established=est, heroin_none=~est, white_powder=white == 1, black_tar=white == 0), np.log1p(np.nan_to_num(pre))


def fit(T, W, k, extra=None):
    """Within-state OLS of T on log population and interstate density (and an interaction), SEs clustered by state."""
    k = k & np.isfinite(T)
    if k.sum() < 12:
        return None
    g = W["g"][k]; inv = np.unique(g, return_inverse=True)[1]; n = np.bincount(inv)
    if (n >= 2).sum() < 3:
        return None
    dm = lambda v: v - (np.bincount(inv, v) / n)[inv]
    cols = [np.log(W["pop"][k]), W["interstate"][k]] + ([] if extra is None else [e[k] for e in extra])
    Xd = np.column_stack([dm(c.astype(float)) for c in cols]); yd = dm(T[k])
    A = np.linalg.pinv(Xd.T @ Xd); b = A @ Xd.T @ yd; e = yd - Xd @ b
    S = sum(np.outer(Xd[g == u].T @ e[g == u], Xd[g == u].T @ e[g == u]) for u in np.unique(g))
    return b, np.sqrt(np.diag(A @ S @ A)), int(k.sum())


def stats(W, Ys, grp, mk_cols):
    """Real or simulated statistics: interstate slopes on take-off by subset, interactions, and the duration of the rise."""
    out = {}
    for name, Y in Ys.items():
        for q in (.25, .5):
            T, left, elig = tvar.take_off(Y, T0, q, 10, 5.)
            out[(name, q, "timed")] = (np.isfinite(T).sum(), np.nan, left.sum())
            for sname, msk in grp.items():
                r = fit(T, W, msk)
                if r is not None:
                    out[(name, q, f"slope: {sname}")] = (r[0][1], r[1][1], r[2])
            for tag, h in mk_cols.items():
                r = fit(T, W, grp["all"], [h, h * W["interstate"], h * np.log(W["pop"])])
                if r is not None:
                    out[(name, q, f"difference: {tag}")] = (r[0][3], r[1][3], r[2])
        T25, _, _ = tvar.take_off(Y, T0, .25, 10, 5.); T75, _, _ = tvar.take_off(Y, T0, .75, 30, 5.)
        dur = T75 - T25
        for sname in ("all", "white_powder", "black_tar"):
            r = fit(dur, W, grp[sname])
            if r is not None:
                out[(name, .25, f"duration slope: {sname}")] = (r[0][1], r[1][1], r[2])
        out[(name, .25, "duration mean")] = (np.nanmean(dur), np.nan, int(np.isfinite(dur).sum()))
    return out


def draw(W, pl, dates, world, kappa, rng, mt):
    n = len(W["g"]); iz = W["interstate"]
    d = dates + rng.normal(0, 1, n) - (.5 * iz if world == "lead" else 0)
    s = .8 * (np.exp(-.15 * iz) if world == "steep" else 1.)
    base = .8 * np.exp(rng.normal(0, .3, n))
    m = np.array([tvar.MT.get(int(v), 1.) for v in YEARS]) / 1.65 if mt else np.ones(len(YEARS))
    L = 1 / (1 + np.exp(-(T0[None, :] - d[:, None]) / (s[:, None] if np.ndim(s) else s)))
    noise = rng.gamma(kappa, 1 / kappa, (n, len(YEARS))) if np.isfinite(kappa) else 1.
    y = rng.poisson(W["pop"][:, None] / 1e5 * (base[:, None] + pl[:, None] * m[None, :] * L) * noise).astype(float)
    y[(y >= 1) & (y <= 9)] = np.nan
    return y


def main(reps):
    W, U, Z = tvar.load()
    Ys, hmid = outcomes(W)
    grp, hpre = groups(W, hmid)
    mk_cols = {"heroin established minus none": grp["heroin_established"].astype(float), "heroin rate before arrival (per log unit)": hpre,
               "white-powder minus black-tar": grp["white_powder"].astype(float)}
    real = stats(W, Ys, grp, mk_cols)
    rows = [dict(outcome=k[0], q=k[1], stat=k[2], b=v[0], se=v[1], n=v[2]) for k, v in real.items()]
    r = pd.DataFrame(rows).assign(z=lambda d: d.b / d.se)
    r.to_csv(ROOT / "out" / "halfyear" / "market_building.csv", index=False)
    pd.set_option("display.width", 200); pd.set_option("display.max_rows", 300)
    print(r.round(3).to_string(index=False), flush=True)
    rng = np.random.default_rng(20261103); sim = []
    for name, Y in Ys.items():
        T, _, _ = tvar.take_off(Y, T0, .25, 10, 5.)
        st = pd.Series(T).groupby(W["g"]).median(); dates = pd.Series(W["g"]).map(st).fillna(np.nanmedian(T)).to_numpy() + .879   # logistic centre
        pl = np.maximum(-np.sort(-np.nan_to_num(np.where(np.isnan(Y), 5., Y)), axis=1)[:, :3].mean(1) / W["pop"] * 1e5, .2)
        for kappa in (20., np.inf):
            for world in ("null", "lead", "steep"):
                acc = {}
                for _ in range(reps):
                    y = draw(W, pl, dates, world, kappa, rng, name == "fentanyl")
                    for k, v in stats(W, {name: y}, grp, mk_cols).items():
                        acc.setdefault(k, []).append(v[0])
                for k, v in acc.items():
                    v = np.array(v, float)
                    sim.append(dict(outcome=k[0], q=k[1], stat=k[2], world=world, kappa=kappa, mean=np.nanmean(v), lo=np.nanquantile(v, .025), hi=np.nanquantile(v, .975), reps=reps))
                print(name, kappa, world, flush=True)
                pd.DataFrame(sim).to_csv(ROOT / "out" / "halfyear" / "market_building_sim.csv", index=False)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200)
