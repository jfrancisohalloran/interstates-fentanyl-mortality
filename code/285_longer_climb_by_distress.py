"""How much of the timing leads by county size and by roads would a longer climb in more distressed counties produce by itself? (Supplement, S6)

A date set at a share of a county's own peak comes later where deaths kept climbing (code/239 shows it for roads). Smaller counties are more
distressed, and so are counties with less interstate at the same 1950 size. A climb that lengthens with economic distress can therefore make
larger counties, and counties with more interstate, look as if deaths had started there sooner. Take-off dates are code/127's and the
regressions are those of code/260 and code/262, all within states.

growth   Did deaths grow more after 2018 in more distressed counties? The change in the log death rate from 2016-2018 to 2021-2023 per tenfold
         population, per SD of interstate density and per SD of distress together, in every county: deaths in the later years out of the deaths
         in both periods, as a binomial share with state effects, errors clustered by state (a Poisson model with county and state-by-period
         effects gives the same estimates). A suppressed count takes the true average of its state and year, the published total less the
         visible counts over the number of suppressed ones, or 3 where the total is itself suppressed.
noise    How large is the year-to-year noise beyond chance? The gamma shape K that fits the change from one year to the next (a smaller K is more
         noise): in large counties from 2021 to 2022, then by size of the county's counts and pair of years.
sim      Counties simulated on the real places, levels and suppression rule. The start depends on the state and on chance alone, and the climb after
         2018 is higher with distress by growth's estimate. The paper's regressions on those counties show what the measure returns when no trait
         moves the start; the real slope less that is what is left. Then the start itself is estimated: twelve more worlds move one unknown each,
         up or down (the start, or the climb after 2018, by size, by interstate density or by distress), and the unknowns that fit the slopes of six
         dates and the growth together are solved by generalised least squares, with intervals widened where the fit is poor. It is solved six
         times, each time around the last solution, because the slopes do not change with the unknowns along straight lines.
         The start is the middle of the first rise; the rise has the same shape everywhere, so a lead in one is a lead in the other.
         LAG is the years from the state's date to the average start, K the gamma shape (code/127 uses 5, which is more noise than counties with 20 or
         more deaths a year show). DRAWS is the number of
         simulations of each world, a tenth of it for the first five solutions. The paper uses 10,000: with 400 the estimated start still moves by
         0.1 years or more with the random numbers. WORKERS=4 in the environment runs four worlds side by side and gives the same file.
         Rows of kind "regression" give the real slope, the mean and the middle 95% of the simulated ones (same_start, low, high), what is left, and
         as_large, the share of simulations with a lead at least as large as the real one. Rows of kind "start" give the estimate (left), its 95%
         interval (low, high), the misfit (a chi-squared on 15 degrees of freedom, so about 15 where the fit is good), the factor by which the
         interval is widened for it, and the interval without the widening (low_plain, high_plain). Rows of kind "moves" give the years by which
         each threshold moves, per unit of a trait, with a start one year earlier (earlier_start) and with a climb longer by 0.1 in logs (longer_climb).
summary  The ranges over the settings run.
Reads the files of code/260, out/plan1947.csv, and the two CDC WONDER files of state totals of deaths with T40.4 in TOTALS_DIR.
Prints and writes estimates only, never counts of deaths.
Usage, with OMP_NUM_THREADS=1:
  python3.13 -I code/285_longer_climb_by_distress.py growth TOTALS_DIR out/longer_climb/growth.csv
  python3.13 -I code/285_longer_climb_by_distress.py noise
  python3.13 -I code/285_longer_climb_by_distress.py sim LAG K DRAWS out/longer_climb/growth.csv out/longer_climb/lag2_k20.csv
  python3.13 -I code/285_longer_climb_by_distress.py summary out/longer_climb/lag*.csv
The paper's four files: LAG 2 and 3 with K 20 and 150, DRAWS 10000. Each takes about 15 minutes on a laptop, or 5 with WORKERS=4.
"""
import importlib.util
import os
import sys
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd

MODE, ARG = sys.argv[1], sys.argv[2:]
if MODE == "summary":
    r = pd.concat([pd.read_csv(f) for f in ARG])
    for (what, at), x in r[r.kind == "regression"].groupby(["what", "at"], sort=False):
        print(f"{what:44s} at {at} of peak: real {x.real.iloc[0]:+.3f} | with the same start for all {x.same_start.max():+.3f} to {x.same_start.min():+.3f} "
              f"| left {x.left.max():+.3f} to {x.left.min():+.3f} | share of the real slope {(x.same_start / x.real).min():.0%} to {(x.same_start / x.real).max():.0%} "
              f"| a lead as large in {x.as_large.min():.1%} to {x.as_large.max():.1%} of {x.draws.iloc[0]:,.0f} simulations")
    for what, x in r[r.kind == "start"].groupby("what", sort=False):
        print(f"start, {what}: " + "; ".join(f"LAG {a.lag:g}, K {a.k:g}: {a.left:+.2f} ({a.low:+.2f} to {a.high:+.2f}; not widened {a.low_plain:+.2f} to {a.high_plain:+.2f})"
                                             for a in x.itertuples()))
    x = r[r.kind == "start"].drop_duplicates(["lag", "k"])
    print("misfit on 15 degrees of freedom: " + "; ".join(f"LAG {a.lag:g}, K {a.k:g}: {a.misfit:.1f}, intervals widened {a.widened:.2f} times" for a in x.itertuples()))
    sys.exit()

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("p", ROOT / "code" / "260_timing_pop1950.py")
p = importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
tv, W = p.tv, p.load_wonder()
YEARS, Y0, g, pop, fips = tv.YEARS, W["blocks"][0]["Y"], W["g"], W["pop"], pd.Series(W["fips"])
t, gi = YEARS + .5, np.unique(g, return_inverse=True)[1]
EARLY, LATE = np.isin(YEARS, (2016, 2017, 2018)), np.isin(YEARS, (2021, 2022, 2023))
distress = fips.map(pd.read_csv(p.M / "frame.csv", usecols=["fips", "econ_distress"]).groupby("fips").econ_distress.mean()).to_numpy(float)
distress = (distress - np.nanmean(distress)) / np.nanstd(distress)
size, roads = np.log10(pop), W["interstate"]
TRAITS, NAMES = np.column_stack([size, roads, distress]), ["per tenfold population", "per SD of interstate density", "per SD of distress"]
STATE = (g[:, None] == np.unique(g)[None, :]).astype(float)


def binomial_share(a, b, k):
    """The later deaths' share of both periods' deaths on the traits and state effects: the change in the log rate per unit of each trait."""
    k = k & np.isfinite(TRAITS).all(1) & (a + b > 0)
    k &= STATE[:, STATE[k].sum(0) > 1].sum(1) > 0                  # a state with one county carries no information
    st = STATE[k][:, STATE[k].sum(0) > 0]
    M, n, y = np.column_stack([TRAITS[k], st]), (a + b)[k], b[k] / (a + b)[k]
    be = np.zeros(M.shape[1])
    for _ in range(50):
        q = 1 / (1 + np.exp(-np.clip(M @ be, -30, 30)))
        H = np.linalg.pinv(M.T @ (M * (n * q * (1 - q))[:, None]))
        step = H @ M.T @ (n * (y - q)); be = be + step
        if np.abs(step[:3]).max() < 1e-8:
            break
    e = (n * (y - q))[:, None] * M
    B = np.array([e[g[k] == s].sum(0) for s in np.unique(g[k])])
    return be[:3], np.sqrt(np.diag(H @ (B.T @ B) @ H))[:3], int(k.sum())


if MODE == "growth":
    folder, out, F = Path(ARG[0]), Path(ARG[1]), Y0.copy()
    for name, years in (("wonder_t404_state_year_1999_2020.tsv", range(2010, 2018)), ("wonder_t404_state_year_2018_2024.tsv", range(2018, 2025))):
        x = pd.read_csv(folder / name, sep="\t", dtype=str)
        x = x.assign(st=pd.to_numeric(x.state.str.extract(r"\((\d{2})\)")[0], errors="coerce"), year=pd.to_numeric(x.year, errors="coerce"),
                     total=pd.to_numeric(x.deaths.str.replace(",", ""), errors="coerce"))
        total = x[x.st.notna() & x.year.isin(years)].set_index(["st", "year"]).total
        for year in years:
            j = year - YEARS[0]
            for s in np.unique(g):
                i = np.flatnonzero((g == s) & np.isnan(Y0[:, j]))
                if len(i):
                    n = total.get((s, year), np.nan)
                    F[i, j] = np.clip((n - np.nansum(Y0[g == s, j])) / len(i), 1, 9) if np.isfinite(n) else 3.
    seen = (np.isfinite(Y0[:, EARLY | LATE]).all(1) & (Y0[:, EARLY].mean(1) >= 10) & (Y0[:, LATE].mean(1) >= 10))
    rows = []
    for lab, k in (("every county", np.ones(len(g), bool)), ("counties with visible counts only", seen)):
        b, se, n = binomial_share(F[:, EARLY].sum(1), F[:, LATE].sum(1), k)
        rows += [{"counties": lab, "n": n, "trait": w, "change": x, "se": s} for w, x, s in zip(NAMES, b, se)]
    r = pd.DataFrame(rows); print(r.round(3).to_string(index=False))
    out.parent.mkdir(parents=True, exist_ok=True); r.to_csv(out, index=False, float_format="%.5f")

if MODE == "noise":
    a, b = Y0[:, 2021 - YEARS[0]], Y0[:, 2022 - YEARS[0]]
    for m in (50, 100):
        k = (a >= m) & (b >= m)
        r = np.log(b[k] / a[k])
        r = r - pd.Series(r).groupby(g[k]).transform("mean").to_numpy()
        v = r.var() * k.sum() / (k.sum() - len(np.unique(g[k]))) - np.mean(1 / a[k] + 1 / b[k])
        print(f"{int(k.sum())} counties with {m} or more deaths in both years: variance beyond chance {v:.4f}, so K is about {2 / v:.0f}")
    for lo, hi in ((20, 35), (35, 50), (50, 100), (100, np.inf)):
        for first in (2018, 2020, 2021, 2022):
            a, b = Y0[:, first - YEARS[0]], Y0[:, first + 1 - YEARS[0]]
            k = np.isfinite(a) & np.isfinite(b); k[k] = (np.sqrt(a[k] * b[k]) >= lo) & (np.sqrt(a[k] * b[k]) < hi)      # by the middle of the two counts
            r = np.log(b[k] / a[k])
            r = r - pd.Series(r).groupby(g[k]).transform("mean").to_numpy()
            v = r.var() * k.sum() / (k.sum() - len(np.unique(g[k]))) - np.mean(1 / a[k] + 1 / b[k])
            print(f"{lo} to {hi:g} deaths a year, {first} to {first + 1}: {int(k.sum())} counties, K is about {2 / v:.0f}")

if MODE != "sim":
    sys.exit()
lag, K, draws, out = float(ARG[0]), float(ARG[1]), int(ARG[2]), Path(ARG[4])
gr = pd.read_csv(ARG[3]).query("counties == 'every county'")
GROWTH, GROWTH_SE, BASE = gr.change.to_numpy(), gr.se.to_numpy(), round(float(gr.change.iloc[2]), 2)
cen = pd.read_csv(ROOT / "data/pop1950/cencounts.csv", dtype={"fips": str})
cen = cen[~cen.fips.str.endswith("000") & ~cen.fips.str.contains(r"\.")].assign(fips=lambda d: d.fips.astype(int)).set_index("fips")
size50 = pd.to_numeric(fips.replace(p.RECODE).map(cen.pop1950), errors="coerce").to_numpy(float)
size50 = np.log10(np.where(size50 > 0, size50, np.nan))
plan = fips.map(pd.read_csv(ROOT / "out/plan1947.csv").set_index("fips").plan47).to_numpy(float)
MODELS = {"tenfold larger population": ([size, roads], 0), "interstate density, 1950 size held": ([roads, size50], 0), "1947 plan, 1950 size held": ([plan, size50], 0),
          "tenfold larger, distress held": ([size, roads, distress], 0), "interstate density, 1950 size, distress held": ([roads, size50, distress], 0),
          "1947 plan, 1950 size, distress held": ([plan, size50, distress], 0)}
MODELS = {k: (np.column_stack(x), j) for k, (x, j) in MODELS.items()}
OWN = {"own25": "25%", "own50": "50%"}
DATES = ("own25", "own50", "to18_50", "rate3", "rate5", "rate10")


def reach(Y, line):
    """The date a count first reaches a line of its own, by a straight line between years; only lines that could never be hidden."""
    V = np.where(np.isnan(Y), -np.inf, Y)
    ok = (V >= line[:, None]) & (line >= 10)[:, None]
    f = ok.argmax(1); i = np.flatnonzero(ok.any(1) & (f > 0)); T = np.full(len(Y), np.nan)
    before = np.where(np.isnan(Y[i, f[i] - 1]), 5., Y[i, f[i] - 1])
    T[i] = t[f[i] - 1] + np.clip((line[i] - before) / np.maximum(Y[i, f[i]] - before, 1e-9), 0, 1)
    return T


def dates(Y):
    """25% and 50% of the county's own peak, 50% of its peak to 2018, and 3, 5 and 10 deaths per 100,000."""
    n = int((YEARS <= 2018).sum())
    own = {f"own{int(100 * q)}": tv.take_off(Y, t, q, 10, 5.)[0] for q in (.25, .5)}
    return own | {"to18_50": tv.take_off(Y[:, :n], t[:n], .5, 10, 5.)[0]} | {f"rate{r}": reach(Y, r * pop / 1e5) for r in (3, 5, 10)}


def slopes(y, X):
    """Least squares within states."""
    k = np.isfinite(y) & np.isfinite(X).all(1)
    n = np.maximum(np.bincount(gi[k], minlength=gi.max() + 1), 1)
    dm = lambda u: u - (np.bincount(gi[k], u, minlength=len(n)) / n)[gi[k]]
    return np.linalg.lstsq(np.column_stack([dm(X[k, i]) for i in range(X.shape[1])]), dm(y[k]), rcond=None)[0]


arrival = pd.Series(g).map(pd.read_csv(p.M / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist).to_numpy(float)
level = tv.plateau(W)[:, None] * np.array([tv.MT.get(int(y), 1.) for y in YEARS]) / 1.65          # code/127's plateau and its calendar path
later = np.interp(YEARS, [2018, 2019, 2020, 2021, 2022, 2023, 2024], [0, .45, .5, .85, 1, 1.1, 1])   # how the gap by distress grew by year
X0 = np.where(np.isfinite(TRAITS), TRAITS - np.nanmean(TRAITS, 0), 0.)
same = np.array([0, 0, 0, 0, 0, BASE])                             # the start by each trait, in years; the climb after 2018 by each, in logs
move = np.array([.6, .25, .4, .2, .1, .15])                         # how far each unknown is moved, up and down
WORKERS = int(os.environ.get("WORKERS", 1))


def world(th, n, regressions=False):
    """n simulations with the six unknowns at th: the slopes of the six dates, the growth in the average death rates, and the paper's regressions if wanted."""
    climb, got, paper, expected = np.exp((X0 @ th[3:])[:, None] * (later - 1)), [], [], 0.
    for r in range(n):
        rng = np.random.default_rng([20261224 + int(lag), r])      # every world starts simulation r from the same random numbers, so that less of a difference is chance
        start = arrival + lag + rng.normal(0, 1, len(g)) + X0 @ th[:3]
        rate = .8 * np.exp(rng.normal(0, .3, len(g)))[:, None] + level * climb / (1 + np.exp(-(t - start[:, None]) / .8))
        expected = expected + rate / n
        y = rng.poisson(pop[:, None] / 1e5 * rate * rng.gamma(K, 1 / K, rate.shape)).astype(float)
        y[(y >= 1) & (y <= 9)] = np.nan
        D = dates(y)
        got.append(np.concatenate([slopes(D[k], TRAITS) for k in DATES]))
        if regressions:
            paper.append({(m, k): slopes(D[k], X)[j] for m, (X, j) in MODELS.items() for k in OWN})
    return np.array(got), binomial_share(*(expected[:, v].sum(1) * pop for v in (EARLY, LATE)), np.ones(len(g), bool))[0], pd.DataFrame(paper)


def solve(th, n):
    """The unknowns that fit the 21 real slopes best, from n simulations at th and n at a move either side of it for each unknown, their covariance, the misfit
    and how the slopes move with each unknown."""
    places = [(th + m, n) for m in (np.zeros(6), *np.diag(move), *-np.diag(move))]
    if WORKERS > 1:
        with get_context("fork").Pool(WORKERS) as pool:
            runs = pool.starmap(world, places, chunksize=1)
    else:
        runs = [world(*x) for x in places]
    means = np.array([np.r_[got.mean(0), growth] for got, growth, _ in runs])
    A = ((means[1:7] - means[7:]) / (2 * move[:, None])).T
    y = np.r_[np.concatenate([slopes(real[k], TRAITS) for k in DATES]), GROWTH] - means[0]
    V = np.zeros((21, 21)); V[:18, :18] = np.cov(runs[0][0].T); V[18:, 18:] = np.diag(GROWTH_SE ** 2); Vi = np.linalg.inv(V)
    C = np.linalg.inv(A.T @ Vi @ A); step = C @ A.T @ Vi @ y; e = y - A @ step
    return th + step, C, e @ Vi @ e, A


real, paper, rows = dates(Y0), world(same, draws, True)[2], []
for n, (X, j) in MODELS.items():
    for k, at in OWN.items():
        b, s = slopes(real[k], X)[j], paper[(n, k)]
        rows.append({"kind": "regression", "what": n, "at": at, "real": b, "same_start": s.mean(), "low": s.quantile(.025), "high": s.quantile(.975),
                     "left": b - s.mean(), "as_large": (s <= b).mean()})
path = [same]
for n in [max(400, draws // 10)] * 5 + [draws]:                    # each time around the last solution, until it settles
    th, C, misfit, A = solve(path[-1], n); path.append(th)
wide = max(1., np.sqrt(misfit / (21 - 6)))                         # intervals widened where the six unknowns fit the 21 slopes poorly
timed = np.where(np.isfinite(real["own50"]), 1., np.nan)
given50 = np.column_stack([roads, size50])                         # interstate density given 1950 size also works through today's size and distress
through = np.r_[slopes(timed * size, given50)[0], 1, slopes(timed * distress, given50)[0], 0, 0, 0]
for n, L in {"tenfold larger population": np.eye(6)[0], "interstate density": np.eye(6)[1], "distress": np.eye(6)[2], "interstate density, 1950 size held": through}.items():
    h = 1.96 * wide * np.sqrt(L @ C @ L)
    rows.append({"kind": "start", "what": n, "left": L @ th, "low": L @ th - h, "high": L @ th + h, "misfit": misfit, "widened": wide,
                 "low_plain": L @ th - h / wide, "high_plain": L @ th + h / wide})
for j, n in enumerate(("tenfold larger population", "interstate density", "distress")):
    for i, at in enumerate(("25%", "50%", "50% of the peak to 2018", "3 per 100,000", "5 per 100,000", "10 per 100,000")):
        rows.append({"kind": "moves", "what": n, "at": at, "earlier_start": -A[3 * i + j, j], "longer_climb": .1 * A[3 * i + j, 3 + j]})
r = pd.DataFrame(rows); r.insert(0, "lag", lag); r.insert(1, "k", K); r.insert(2, "draws", draws)
pd.set_option("display.width", 200); print(f"larger counties' start at each solution {np.round([x[0] for x in path[1:]], 3)}; the last solution {th.round(3)}, misfit {misfit:.0f} on 15 degrees of freedom; "
                                         f"through today's size {through[0]:.3f} and distress {through[2]:.3f}")
print(r.round(4).to_string(index=False))
out.parent.mkdir(parents=True, exist_ok=True); r.to_csv(out, index=False, float_format="%.5f")
