"""Section 30 tests F and W.

Effective distance as in 69_effective_distance.py (section 29): road network, P(i, j) = pop(j) exp(-T(i, j) / tau)
over the counties within CUT minutes of i, link length 1 - ln P. Sample: counties with at least 10,000 people in 2013
and a road link within the cut-off. Onset: the first year from 2013 with the lower-bound rate at or above 10 per
100,000 (data/spread/onset.csv, onset13).
H  established heroin markets in white-powder states: at least 10 recorded heroin deaths in at least two of
   2010-2012 (67_spread_inputs.py). Sensitivities: the each-year rule, the 30-or-more-in-total rule, H without its
   members within 60 minutes of black-tar territory, H without the mail-facility counties.
B  the 17 US-Mexico port-of-entry counties.
F-check  rho(H) - rho(B), a design check.
F2  holds if both parts do (cut-off 120 minutes).
    (a) 1,000 matched placebo sets. Hubs in random order; each hub with a same-state candidate within 0.10 log 2013
    population is replaced by one of its three nearest candidates (drawn without replacement within a set); the
    others (and the mail-facility hubs) are kept. Candidates exclude every county meeting any of the three heroin
    rules, plus Philadelphia and Suffolk County, MA. For each set P, rho(H) and rho(P) are computed over the same
    counties (the sample minus H and P, reachable from H, B and P); p = (1 + #{rho(P) >= rho(H)}) / 1001 < .05.
    (b) rho(H) - rho(BIG) > 0, BIG the same number of the most populous white-powder counties, over the sample minus
    H and BIG; one-sided p from 999 state-bootstrap draws < .05.
W   yhat = min(aE + bE D(H), aW + bW D(B)), a in [2000, 2040], b >= 0, cut-off 180 minutes; censored least squares
    (onset 2013 left-censored, never right-censored at 2025) by alternating assignment from 81 starts; a wave
    assigned fewer than 10 counties is absent. Bootstrap draws and cross-validation folds refit from the
    full-sample estimates plus the whole grid.
    W2  leave-one-state-out: the 90% state-bootstrap interval of RMSE(two waves) - RMSE(one wave with a ceiling,
        min(a + b D(H), c), 27 starts) lies below 0, over held-out counties reachable from H.
    W1  W2 holds; the western spread, bW x (90th - 10th percentile of D(B) over west-assigned counties), is at
        least 2 years with its 5th bootstrap percentile (999 state draws) above 1 year; and at least 75% of
        black-tar counties go west and at least 90% of white-powder counties go east.
Writes out/followup_F_tests.csv, out/followup_F_placebo.csv, out/followup_W_tests.csv and
out/followup_W_boundary.csv (shares by state; no counts).
Usage (repo root):  python -I code/70_spread_followups.py
The test functions take onset years as arguments, so simulations can call them (dry runs: SPREAD_DIR, SPREAD_OUT,
SPREAD_FAST).
"""
import itertools
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.optimize import minimize
from scipy.sparse.csgraph import dijkstra

R = Path(__file__).resolve().parents[1]
D = Path(os.environ.get("SPREAD_DIR", R / "data" / "spread"))
OUT = Path(os.environ.get("SPREAD_OUT", R / "out"))
NDRAW, NBOOT = (20, 20) if os.environ.get("SPREAD_FAST") else (1000, 999)
ROB = os.environ.get("ONSET_RULE") == "robust"   # section 32a: size-robust onsets (85_onsets.py), counties of 20,000+
Y13, Y10, MINPOP = ("onset13r", "onset10r", 20000) if ROB else ("onset13", "onset10", 10000)
WORKERS = int(os.environ.get("SPREAD_WORKERS", max(1, (os.cpu_count() or 2) - 2)))
SEED_F, SEED_W1, SEED_W2, SEED_FB = 20261030, 20261031, 20261032, 20261033

c = pd.read_csv(D / "counties.csv"); n = len(c)
hm = pd.read_csv(R / "out" / "heroin_market_state.csv").set_index("st")
white = c.st.map(hm.white).to_numpy(); straddle = c.st.map(hm.straddle).to_numpy()
T = np.fromfile(D / "T.bin", dtype=np.float32).reshape(n, n).astype(np.float64)
on = pd.read_csv(D / "onset.csv").set_index("fips").loc[c.fips]
pop = c.pop2013.to_numpy(float); st = c.st.to_numpy(); lp = np.log(pop)
B = np.flatnonzero(c.border == 1); BRONX = np.flatnonzero(c.fips == 36005); MAIL = set(np.flatnonzero(c.mail == 1).tolist())
H0 = np.flatnonzero((c.heroin2of3 == 1) & (white == 1))
edge = H0[T[np.ix_(H0, np.flatnonzero(white == 0))].min(1) <= 60]
HS = {"main": H0, "H_each_year": np.flatnonzero((c.heroin3of3 == 1) & (white == 1)),
      "H_total30": np.flatnonzero((c.heroin30 == 1) & (white == 1)), "H_no_edge": np.setdiff1d(H0, edge),
      "H_no_mail": np.setdiff1d(H0, list(MAIL))}
EXCL = set(np.flatnonzero(((c.heroin2of3 == 1) | (c.heroin3of3 == 1) | (c.heroin30 == 1)) & (white == 1)).tolist()) \
    | set(np.flatnonzero(c.fips.isin([42101, 25025])).tolist())

_G, _D = {}, {}
def graph(tau=120, cut=120):
    if (tau, cut) not in _G:
        i, j = np.nonzero((T <= cut) & ~np.eye(n, dtype=bool))
        w = pop[j] * np.exp(-T[i, j] / tau)
        p = w / np.bincount(i, weights=w, minlength=n)[i]
        _G[tau, cut] = sparse.csr_matrix((1 - np.log(p), (i, j)), shape=(n, n))
        _D[tau, cut] = dijkstra(_G[tau, cut], directed=True)
    return _G[tau, cut], _D[tau, cut]

def sample(G, min_pop=MINPOP):
    return np.flatnonzero((pop >= min_pop) & (np.diff(G.indptr) > 0))

def sp(d, y):
    return stats.spearmanr(d, y).statistic

# F ---------------------------------------------------------------------------------------------------------------
def candidates(Hset, cal=0.10):
    return {h: [] if h in MAIL else sorted((x for x in np.flatnonzero(st == st[h]) if x not in EXCL and abs(lp[x] - lp[h]) <= cal),
                                           key=lambda x: abs(lp[x] - lp[h])) for h in Hset}

def placebo(Hset, near, rng):
    used, out = set(), []
    for h in rng.permutation(Hset):
        cand = [x for x in near[h] if x not in used][:3]
        if not cand:
            out.append(h); continue
        x = cand[rng.integers(len(cand))]; used.add(x); out.append(x)
    return np.array(out)

def f_tests(y, Dall, G, Hset, draws, rng, min_pop=MINPOP, white_only=False, cal=0.10):
    """F-check and F2 for onset years y (length n, never = 2025)."""
    near = candidates(Hset, cal)
    dH, dB = Dall[Hset].min(0), Dall[B].min(0)
    k = sample(G, min_pop); k = np.setdiff1d(k[np.isfinite(dH[k]) & np.isfinite(dB[k])], Hset)
    if white_only:
        k = k[white[k] == 1]
    rP, rH = np.empty(draws), np.empty(draws)
    for r in range(draws):
        P = placebo(Hset, near, rng); dP = Dall[P].min(0)
        kk = k[~np.isin(k, P) & np.isfinite(dP[k])]
        rP[r], rH[r] = sp(dP[kk], y[kk]), sp(dH[kk], y[kk])
    p1 = (1 + (rP >= rH).sum()) / (1 + draws)
    return dict(check=sp(dH[k], y[k]) - sp(dB[k], y[k]), rho_H=sp(dH[k], y[k]), rho_B=sp(dB[k], y[k]), rho_H_paired=rH.mean(),
                rho_P=rP.mean(), diff_mean=(rH - rP).mean(), p_one_sided=p1, holds=bool(p1 < 0.05),
                swappable=sum(1 for h in Hset if near[h]), hubs=len(Hset), n=len(k)), rP

def biggest(Hset):   # the len(Hset) most populous counties in white-powder states
    w = np.flatnonzero(white == 1)
    return w[np.argsort(-pop[w], kind="stable")[:len(Hset)]]

def f_big(y, Dall, G, Hset, draws, rng, min_pop=MINPOP):
    """rho(H) - rho(BIG) over the sample minus H and BIG; one-sided p from a state bootstrap."""
    BIG = biggest(Hset); dH, dG, dB = Dall[Hset].min(0), Dall[BIG].min(0), Dall[B].min(0)
    k = sample(G, min_pop); k = np.setdiff1d(k[np.isfinite(dH[k]) & np.isfinite(dG[k]) & np.isfinite(dB[k])], np.union1d(Hset, BIG))
    d0 = sp(dH[k], y[k]) - sp(dG[k], y[k]); states = np.unique(st[k]); by = {x: k[st[k] == x] for x in states}
    bd = np.array([sp(dH[kk], y[kk]) - sp(dG[kk], y[kk]) for kk in
                   (np.concatenate([by[x] for x in rng.choice(states, len(states))]) for _ in range(draws))])
    return dict(diff=d0, ci90_lo=np.quantile(bd, 0.05), ci90_hi=np.quantile(bd, 0.95), p_one_sided=(bd <= 0).mean(),
                shared=len(np.intersect1d(Hset, BIG)), n=len(k))

# W ---------------------------------------------------------------------------------------------------------------
def resid(yh, y, s):   # s: 0 observed (2014-2024), 1 left-censored (2013), 2 right-censored (never)
    return np.where(s == 2, np.minimum(yh - 2025, 0), np.where(s == 1, np.maximum(yh - 2013, 0), yh - y))

def wt(a, b, d):   # wave arrival a + b d; unreachable counties are never reached, even when b = 0
    fin = np.isfinite(d)
    return np.where(fin, a + b * np.where(fin, d, 0), np.inf)

def line_fit(d, y, s, x0):
    ok = np.isfinite(d); d, y, s = d[ok], y[ok], s[ok]
    f = lambda p: (resid(p[0] + p[1] * d, y, s) ** 2).sum()
    return minimize(f, x0, method="L-BFGS-B", bounds=[(2000, 2040), (0, None)]).x

def const_fit(y, s, c0):
    f = lambda p: (resid(np.full(len(y), p[0]), y, s) ** 2).sum()
    return minimize(f, [c0], method="L-BFGS-B", bounds=[(2000, 2040)]).x[0]

def predict(p, DE, DW, ceiling):
    return wt(p[0], p[1], DE), (np.full(len(DE), p[2]) if ceiling else wt(p[2], p[3], DW))

def fit(DE, DW, y, s, starts, ceiling=False, iters=50):
    best = None
    for p0 in starts:
        p = np.array(p0, float)
        for _ in range(iters):
            tE, tW = predict(p, DE, DW, ceiling); east = tE <= tW
            new = p.copy()
            if east.sum() >= 2:
                new[:2] = line_fit(DE[east], y[east], s[east], p[:2])
            if (~east).sum() >= 2:
                if ceiling:
                    new[2] = const_fit(y[~east], s[~east], p[2])
                else:
                    new[2:] = line_fit(DW[~east], y[~east], s[~east], p[2:])
            done = np.allclose(new, p, atol=1e-7); p = new
            if done:
                break
        yh = np.minimum(*predict(p, DE, DW, ceiling))
        L = (resid(yh, y, s) ** 2)[np.isfinite(yh)].sum()
        if best is None or L < best[1]:
            best = (p, L)
    return best[0]

def grid(DE, DW, ceiling=False):
    sE = 10 / np.percentile(DE[np.isfinite(DE)], 95)
    if ceiling:
        return [(aE, m * sE, cc, 0.0) for aE, m, cc in itertools.product((2012, 2014, 2016), (0.5, 1, 2), (2016, 2019, 2022))]
    sW = 10 / np.percentile(DW[np.isfinite(DW)], 95)
    return [(aE, mE * sE, aW, mW * sW) for aE, aW, mE, mW in itertools.product((2012, 2014, 2016), (2016, 2019, 2022), (0.5, 1, 2), (0.5, 1, 2))]

def spread(p, DE, DW):   # western spread in years; a wave with fewer than 10 counties is absent
    tE, tW = predict(p, DE, DW, False); west = ~(tE <= tW)
    if west.sum() < 10:
        return 0.0
    return float(p[3] * np.subtract(*np.percentile(DW[west], [90, 10])))

def _boot(args):
    DE, DW, y, s, idxs, starts = args
    return [spread(fit(DE[ii], DW[ii], y[ii], s[ii], starts), DE[ii], DW[ii]) for ii in idxs]

def _fold(args):
    DE, DW, y, s, tr, te, st2, st1 = args
    a2 = fit(DE[tr], DW[tr], y[tr], s[tr], st2); a1 = fit(DE[tr], DW[tr], y[tr], s[tr], st1, ceiling=True)
    return (resid(np.minimum(*predict(a2, DE[te], DW[te], False)), y[te], s[te]),
            resid(np.minimum(*predict(a1, DE[te], DW[te], True)), y[te], s[te]))

def w_tests(y, s, DE, DW, stk, wk, nboot, pool, boot=True):
    """W fit, W1 and W2 for onset years y with censoring codes s over the sample (stk states, wk market type)."""
    p = fit(DE, DW, y, s, grid(DE, DW))
    tE, tW = predict(p, DE, DW, False); east = tE <= tW
    out = dict(aE=p[0], bE=p[1], aW=p[2], bW=p[3], share_east=east.mean(), blacktar_to_west=(~east)[wk == 0].mean(),
               white_to_east=east[wk == 1].mean(), spread_west=spread(p, DE, DW), n=len(y))
    out["shares_hold"] = bool(out["blacktar_to_west"] >= 0.75 and out["white_to_east"] >= 0.90)
    if not boot:
        return out, east
    st2 = [tuple(p)] + grid(DE, DW)
    q1 = fit(DE, DW, y, s, grid(DE, DW, ceiling=True), ceiling=True); st1 = [tuple(q1)] + grid(DE, DW, ceiling=True)
    out.update(one_wave_aE=q1[0], one_wave_bE=q1[1], one_wave_ceiling=q1[2])
    states = np.unique(stk); by = {x: np.flatnonzero(stk == x) for x in states}
    rng = np.random.default_rng(SEED_W1)
    draws = [np.concatenate([by[x] for x in rng.choice(states, len(states))]) for _ in range(nboot)]
    chunks = [draws[i::WORKERS] for i in range(WORKERS)]
    sb = np.concatenate([np.array(r) for r in pool.map(_boot, [(DE, DW, y, s, ch, st2) for ch in chunks if ch])])
    out.update(spread_p5=np.percentile(sb, 5), spread_holds=bool(out["spread_west"] >= 2 and np.percentile(sb, 5) > 1))
    folds = [(DE, DW, y, s, stk != x, (stk == x) & np.isfinite(DE), st2, st1) for x in states if ((stk == x) & np.isfinite(DE)).any()]
    res = list(pool.map(_fold, folds))
    lab = np.concatenate([np.full(len(r[0]), x) for x, r in zip([x for x in states if ((stk == x) & np.isfinite(DE)).any()], res)])
    e2, e1 = np.concatenate([r[0] for r in res]), np.concatenate([r[1] for r in res])
    rm = lambda m: np.sqrt(np.mean(e2[m] ** 2)) - np.sqrt(np.mean(e1[m] ** 2))
    labs = np.unique(lab); byl = {x: np.flatnonzero(lab == x) for x in labs}
    rng2 = np.random.default_rng(SEED_W2)
    bd = np.array([rm(np.concatenate([byl[x] for x in rng2.choice(labs, len(labs))])) for _ in range(nboot)])
    out.update(w2_diff=rm(np.arange(len(lab))), w2_ci90_lo=np.quantile(bd, 0.05), w2_ci90_hi=np.quantile(bd, 0.95),
               rmse_two=np.sqrt(np.mean(e2 ** 2)), rmse_one=np.sqrt(np.mean(e1 ** 2)))
    out["W2_holds"] = bool(out["w2_ci90_hi"] < 0)
    out["W1_holds"] = bool(out["W2_holds"] and out["spread_holds"] and out["shares_hold"])
    return out, east

def w_data(y_all, tau=120, cut=180, Hset=None, east_src=None):
    G, Dall = graph(tau, cut)
    E = (H0 if Hset is None else Hset) if east_src is None else east_src
    k = sample(G)
    DE, DW = Dall[E].min(0)[k], Dall[B].min(0)[k]
    keep = np.isfinite(DE) | np.isfinite(DW); k, DE, DW = k[keep], DE[keep], DW[keep]
    o = y_all[k]
    s = np.where(np.isnan(o), 2, np.where(o == 2013, 1, 0)); y = np.where(np.isnan(o), 2025, o)
    return k, DE, DW, y, s

if __name__ == "__main__":
    y13 = on[Y13].to_numpy(float)
    F, FP = [], []
    rngF, rngB = np.random.default_rng(SEED_F), np.random.default_rng(SEED_FB)
    for vn, kw in (("main", {}), ("white_powder_only", dict(white_only=True)), ("tau60", dict(tau=60)), ("tau240", dict(tau=240)),
                   ("cut180", dict(cut=180))) + ((("all_counties", dict(min_pop=0)),) if not ROB else ()) + (("onset_with_arrival", dict(ycol=Y10)),
                   ("H_each_year", dict(Hkey="H_each_year")), ("H_total30", dict(Hkey="H_total30"))):
        tau, cut, Hkey, ycol = kw.pop("tau", 120), kw.pop("cut", 120), kw.pop("Hkey", "main"), kw.pop("ycol", Y13)
        G, Dall = graph(tau, cut); yv = on[ycol].fillna(2025).to_numpy(float)
        r, rP = f_tests(yv, Dall, G, HS[Hkey], NDRAW, rngF, **kw)
        if not kw.get("white_only"):   # part (b): rho(H) - rho(BIG), BIG the same number of the most populous white-powder counties
            rb = f_big(yv, Dall, G, HS[Hkey], NBOOT, rngB, **kw)
            r.update(big_diff=rb["diff"], big_ci90_lo=rb["ci90_lo"], big_ci90_hi=rb["ci90_hi"], big_p_one_sided=rb["p_one_sided"],
                     big_shared=rb["shared"], big_n=rb["n"])
            r["F2_holds"] = bool(r["holds"] and rb["p_one_sided"] < 0.05)
        F.append(dict(variant=vn, **r)); FP.append(pd.DataFrame({"variant": vn, "draw": np.arange(len(rP)), "rho_P": rP}))
        print("F", vn, {k_: round(v, 4) if isinstance(v, float) else v for k_, v in r.items()}, flush=True)
    pd.DataFrame(F).to_csv(OUT / "followup_F_tests.csv", index=False); pd.concat(FP).to_csv(OUT / "followup_F_placebo.csv", index=False)

    Wr = []
    with ProcessPoolExecutor(WORKERS) as pool:
        for vn, kw in (("main", {}), ("cut120", dict(cut=120)), ("tau60", dict(tau=60)), ("tau240", dict(tau=240)),
                       ("H_each_year", dict(Hset=HS["H_each_year"])), ("H_total30", dict(Hset=HS["H_total30"])),
                       ("H_no_edge", dict(Hset=HS["H_no_edge"])), ("H_no_mail", dict(Hset=HS["H_no_mail"]))):
            k, DE, DW, y, s = w_data(y13, **kw)
            r, east = w_tests(y, s, DE, DW, st[k], white[k], NBOOT, pool)
            Wr.append(dict(variant=vn, **r)); print("W", vn, {k_: round(v, 4) if isinstance(v, float) else v for k_, v in r.items()}, flush=True)
            if vn == "main":
                alt = white.copy(); alt[straddle == 1] = 1
                Wr.append(dict(variant="MN_LA_white (shares only)", blacktar_to_west=(~east)[alt[k] == 0].mean(),
                               white_to_east=east[alt[k] == 1].mean(), n=len(k)))
                pd.DataFrame({"st": st[k], "white": white[k], "east": east}).groupby("st").agg(
                    white=("white", "first"), share_east=("east", "mean"), counties=("east", "size")).reset_index().to_csv(
                    OUT / "followup_W_boundary.csv", index=False)
        k, DE, DW, y, s = w_data(y13, east_src=BRONX)
        r, _ = w_tests(y, s, DE, DW, st[k], white[k], NBOOT, None, boot=False)
        Wr.append(dict(variant="bronx_east", **r))
    pd.DataFrame(Wr).to_csv(OUT / "followup_W_tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    print(pd.DataFrame(F).round(4).to_string(index=False)); print(pd.DataFrame(Wr).round(4).to_string(index=False))
