"""Check 1 for the "harder, not sooner" framing: how much of the differences in when fentanyl took off sit between states, and
how much within them?

Timing. A place's take-off is the date its deaths first reach Q of its own peak (25%; 50% as a sensitivity), interpolated
between periods. The rule is relative to the place's own peak, so a taller curve doesn't cross it sooner. A place is timed
only if Q x peak is at least MINTHR, so that the crossing is never hidden: 10 on WONDER (counts of 1-9 are suppressed),
5 in the state counts (Wisconsin and Kentucky hide 1-4), 2.5 in the ZIP areas (no hiding). Places already past the line in
the first period are left-censored and dropped (counted).

Sets. WONDER: all counties, 2010-2024 (WONDER7: the same, only the seven states below). UNSUP: Tennessee, Virginia,
Wisconsin, Kentucky, Minnesota and Maryland's counties and Connecticut's towns, through 2023. ZIP: ZIP areas in seven
counties, with the county in place of the state.

Decomposition. One-way random-effects (ANOVA) estimates: SD between states, SD within. Also people-weighted SDs; WONDER's
nested sums of squares (nine Census divisions, states within them, counties within states); take-off against the state's
half-year arrival date; adjacent counties' absolute gap, same state against across a state line; and, within states, take-off
on log population and interstate density, and among counties with no interstate on the travel time to the nearest county
with one (T.bin).

Simulator. On the real places, populations, plateaus (each place's top three years) and hiding rules, with the shape of
80_validate_table1.R: base + plateau x logistic((t - d) / 0.8) x the 2020-24 factor, Poisson with gamma(K, 1/K) noise by year.
d = the state's arrival date + LAG + sigma N(0, 1). Worlds: same (one national date, nothing between or within); sigma in
0, .25, ..., 2 (states differ as dated; sigma is the real within-state SD; sigma = 0 is the no-real-differences floor for
"within"); lead and size (sigma = 1, and take-off half a year earlier per SD of interstate density, or of log population).
K = 5 is the project's simulators' noise; K = 20 and Poisson alone (K = inf) leave more of the real spread as signal.

Modes:  real OUT_DIR     writes timing_variance_real.csv, timing_variance_states.csv, timing_variance_regs.csv
        sim OUT_CSV REPS SEED   writes each world's mean and 95% band for every statistic
Usage (repo root):  python -I code/127_timing_variance.py real out/halfyear
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
M, SP = ROOT / "data" / "mechanism_inputs", ROOT / "data" / "spread"
spec = importlib.util.spec_from_file_location("ss", ROOT / "code" / "103_unsup_shift_scale.py")
ss = importlib.util.module_from_spec(spec); spec.loader.exec_module(ss)
YEARS = np.arange(2010, 2025)
MT = dict(zip(range(2020, 2025), (1.4, 1.6, 1.65, 1.65, 1.1)))
SEVEN = {47, 51, 55, 21, 27, 24, 9}
UNSUP = ["TN", "VA", "WI", "KY", "MN", "MD", "CT"]
ZIPS = ["Cook", "SanDiego", "Marion", "Allegheny", "Milwaukee", "Cuyahoga", "Pima"]
SPECS = [("WONDER", .25, 10), ("WONDER", .5, 10), ("WONDER7", .25, 10), ("WONDER7", .5, 10), ("UNSUP", .25, 5), ("UNSUP", .5, 5), ("UNSUP", .25, 10), ("ZIP", .25, 2.5), ("ZIP", .5, 2.5)]
DIVISION = {}
for d, sts in {"New England": (9, 23, 25, 33, 44, 50), "Middle Atlantic": (34, 36, 42), "East North Central": (17, 18, 26, 39, 55), "West North Central": (19, 20, 27, 29, 31, 38, 46),
               "South Atlantic": (10, 11, 12, 13, 24, 37, 45, 51, 54), "East South Central": (1, 21, 28, 47), "West South Central": (5, 22, 40, 48), "Mountain": (4, 8, 16, 30, 32, 35, 49, 56), "Pacific": (6, 41, 53)}.items():
    for s in sts:
        DIVISION[s] = d


def load():
    fr = pd.read_csv(M / "frame.csv", usecols=["fips", "st", "interstate"]).drop_duplicates("fips").sort_values("fips").reset_index(drop=True)
    arr = pd.read_csv(M / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist
    rows = []
    for f, yrs in (("wonder_mcd_synth_t404.tsv", range(2010, 2018)), ("wonder_sr_synth_2018_2024.tsv", range(2018, 2025))):
        x = pd.read_csv(M / f, sep="\t", dtype=str)
        x = x[x.year.astype(int).isin(yrs) & (x.population != "Missing")]
        rows.append(pd.DataFrame({"fips": x.fips.astype(int), "year": x.year.astype(int), "d": pd.to_numeric(x.deaths, errors="coerce"), "pop": pd.to_numeric(x.population, errors="coerce")}))
    w = pd.concat(rows)
    Y = w.groupby(["fips", "year"]).d.sum(min_count=1).unstack().reindex(index=fr.fips, columns=YEARS).to_numpy(float)   # NaN: suppressed
    pop = fr.fips.map(w.groupby("fips")["pop"].mean()).to_numpy(float)
    ok = np.isfinite(pop) & (pop > 0) & fr.st.isin(arr.index).to_numpy()
    fr, Y, pop = fr[ok].reset_index(drop=True), Y[ok], pop[ok]
    imin = fr.interstate.min()
    c = pd.read_csv(SP / "counties.csv"); n = len(c)
    T = np.fromfile(SP / "T.bin", dtype=np.float32).reshape(n, n)
    has = c.fips.isin(fr.fips[fr.interstate > imin + 1e-9]).to_numpy()
    tt = pd.Series(T[:, has].min(1), index=c.fips)
    del T
    W = dict(name="WONDER", g=fr.st.to_numpy(), pop=pop, arrival=fr.st.map(arr).to_numpy(float), blocks=[dict(Y=Y, t=YEARS + .5, idx=np.arange(len(fr)), hide=(1, 9), fill=5., year=YEARS)],
             fips=fr.fips.to_numpy(), interstate=fr.interstate.to_numpy(float), any=(fr.interstate > imin + 1e-9).to_numpy(), tt=fr.fips.map(tt).to_numpy(float), div=fr.st.map(DIVISION).to_numpy())
    sh = ss.load_real(ss.shells(2023))
    def build(name, srcs, grp):
        ps, blocks, at = [], [], 0
        for s in srcs:
            z = sh[s]; p = z["p"]; k = len(p)
            y = z["Y"]; t = z["t"]
            blocks.append(dict(Y=y, t=t, idx=np.arange(at, at + k), hide=(1, 4) if s in ("WI", "KY") else None, fill=2.5, year=np.floor(t).astype(int), monthly=z["dt"] < 1, dt=z["dt"], src=s))
            ps.append(p.assign(g=s if grp else p.state)); at += k
        P = pd.concat(ps, ignore_index=True)
        out = dict(name=name, g=P.g.to_numpy(), pop=P["pop"].to_numpy(float), arrival=P.arrival.to_numpy(float), blocks=blocks, interstate=P.dens_z.to_numpy(float), any=P.any_interstate.to_numpy() == 1, src=P.source.to_numpy())
        return out
    return W, build("UNSUP", UNSUP, False), build("ZIP", ZIPS, True)


def rolling(y, t, dt):
    """Monthly counts to trailing-12-month sums, dated at the window's centre."""
    c = np.cumsum(y, axis=1); s = np.full(y.shape, np.nan); s[:, 11] = c[:, 11]; s[:, 12:] = c[:, 12:] - c[:, :-12]
    return s[:, 11:], t[11:] - 5.5 * dt


def take_off(Y, t, q, minthr, fill):
    """Y (places, periods), NaN where hidden. T (NaN if not timed), left-censored flags, and who reaches the threshold."""
    V = np.where(np.isnan(Y), -np.inf, Y)
    peak = V.max(1); thr = q * peak
    elig = thr >= minthr
    ok = (V >= thr[:, None]) & elig[:, None]
    f = ok.argmax(1); has = ok.any(1); left = has & (f == 0)
    T = np.full(len(Y), np.nan)
    i = np.flatnonzero(has & ~left); fi = f[i]
    prev = Y[i, fi - 1]; prev = np.where(np.isnan(prev), fill, prev); cur = Y[i, fi]
    T[i] = t[fi - 1] + np.clip((thr[i] - prev) / np.maximum(cur - prev, 1e-9), 0, 1) * (t[fi] - t[fi - 1])
    return T, left, elig


def timing(D, q, minthr, Ys=None):
    T = np.full(len(D["g"]), np.nan); left = np.zeros(len(D["g"]), bool); elig = left.copy()
    for b, y in zip(D["blocks"], Ys if Ys is not None else [b["Y"] for b in D["blocks"]]):
        t = b["t"]
        if b.get("monthly"):
            y, t = rolling(y, t, b["dt"])
        T[b["idx"]], left[b["idx"]], elig[b["idx"]] = take_off(y, t, q, minthr, b["fill"])
    return T, left, elig


def vc(T, g, pop=None):
    """ANOVA variance components on the timed places (groups of two or more)."""
    k = np.isfinite(T); u, inv = np.unique(g[k], return_inverse=True); x = T[k]
    n = np.bincount(inv); keep = n[inv] >= 2
    if keep.sum() < 3 or (n >= 2).sum() < 2:
        return dict(n=int(k.sum()), groups=int((n >= 2).sum()), sd_between=np.nan, sd_within=np.nan, share_between=np.nan, sd_total=np.nan, sd_between_w=np.nan, sd_within_w=np.nan)
    x, inv = x[keep], np.unique(inv[keep], return_inverse=True)[1]
    n = np.bincount(inv); m = np.bincount(inv, x) / n; N, K = len(x), len(n); gm = x.mean()
    msw = ((x - m[inv]) ** 2).sum() / (N - K); msb = (n * (m - gm) ** 2).sum() / (K - 1); n0 = (N - (n ** 2).sum() / N) / (K - 1)
    sb2 = max((msb - msw) / n0, 0)
    out = dict(n=int(k.sum()), groups=K, sd_between=np.sqrt(sb2), sd_within=np.sqrt(msw), share_between=sb2 / (sb2 + msw), sd_total=x.std())
    w = pop[k][keep]; mw = np.bincount(inv, w * x) / np.bincount(inv, w); gw = (w * x).sum() / w.sum()
    out.update(sd_between_w=np.sqrt((w * (mw[inv] - gw) ** 2).sum() / w.sum()), sd_within_w=np.sqrt((w * (x - mw[inv]) ** 2).sum() / w.sum()))
    return out


NB = None


def border(T, D):
    """Adjacent counties' mean absolute gap in take-off, same state against across a state line."""
    a, b = T[NB[0]], T[NB[1]]; k = np.isfinite(a) & np.isfinite(b)
    same = D["g"][NB[0]] == D["g"][NB[1]]; gap = np.abs(a - b)
    return dict(gap_same=gap[k & same].mean() if (k & same).any() else np.nan, gap_cross=gap[k & ~same].mean() if (k & ~same).any() else np.nan, pairs_same=int((k & same).sum()), pairs_cross=int((k & ~same).sum()))


def slopes(T, D):
    """Within groups, take-off on log population and interstate density, together and alone (years per unit)."""
    k = np.isfinite(T); inv = np.unique(D["g"][k], return_inverse=True)[1]; n = np.bincount(inv)
    dm = lambda v: v - (np.bincount(inv, v) / n)[inv]
    y, lp, iz = dm(T[k]), dm(np.log(D["pop"][k])), dm(D["interstate"][k])
    b = np.linalg.solve(np.array([[lp @ lp, lp @ iz], [lp @ iz, iz @ iz]]), np.array([lp @ y, iz @ y]))
    return dict(b_logpop=b[0], b_interstate=b[1], b_logpop_alone=lp @ y / (lp @ lp), b_interstate_alone=iz @ y / (iz @ iz))


def stats(D, q, minthr, Ys=None, sevens=False):
    T, left, elig = timing(D, q, minthr, Ys)
    if sevens:
        keep = np.isin(D["g"], list(SEVEN)); T = np.where(keep, T, np.nan); left = left & keep; elig = elig & keep
    out = vc(T, D["g"], D["pop"]); out.update(left=int(left.sum()), eligible=int(elig.sum()), gap_arrival=np.nanmean(T - D["arrival"]))
    out.update(slopes(T, D))
    k = np.isfinite(T)
    out["r_arrival"] = np.corrcoef(T[k], D["arrival"][k])[0, 1] if k.sum() > 2 and np.std(D["arrival"][k]) > 0 else np.nan
    if D["name"] == "WONDER" and not sevens:
        out.update(border(T, D))
    return out, T


def plateau(D):
    """Each place's top three years of counts per 100,000 (hidden at the block's fill), in year terms."""
    pl = np.zeros(len(D["g"]))
    for b in D["blocks"]:
        y = np.where(np.isnan(b["Y"]), b["fill"], b["Y"]).astype(float)
        if b.get("monthly"):
            yr = b["year"]; years = np.unique(yr); y = np.column_stack([y[:, yr == v].sum(1) for v in years])
        top = -np.sort(-y, axis=1)[:, :3].mean(1)
        pl[b["idx"]] = top / D["pop"][b["idx"]] * 1e5
    return np.maximum(pl, .2)


def draw(D, pl, world, lag, sigma, kappa, rng):
    Ys = []
    date0 = np.nanmean(D["arrival"])
    d = (np.full(len(D["g"]), date0) if world == "same" else D["arrival"]) + lag + (sigma * rng.normal(0, 1, len(D["g"])) if sigma > 0 else 0)
    if world == "lead":   # connected places take off half a year earlier per SD of interstate density
        d = d - .5 * D["interstate"]
    if world == "size":   # bigger places take off half a year earlier per SD of log population
        lp = np.log(D["pop"]); d = d - .5 * (lp - lp.mean()) / lp.std()
    base = .8 * np.exp(rng.normal(0, .3, len(D["g"])))
    for b in D["blocks"]:
        i = b["idx"]; t = b["t"]; yr = b["year"]; years = np.unique(yr); dt = b.get("dt", 1.)
        m = np.array([MT.get(int(v), 1.) for v in yr]) / 1.65
        L = 1 / (1 + np.exp(-(t[None, :] - d[i, None]) / .8))
        rate = base[i, None] + pl[i, None] * m[None, :] * L
        noise = rng.gamma(kappa, 1 / kappa, (len(i), len(years)))[:, np.searchsorted(years, yr)] if np.isfinite(kappa) else 1.
        y = rng.poisson(D["pop"][i, None] / 1e5 * dt * rate * noise).astype(float)
        if b["hide"]:
            lo, hi = b["hide"]; h = (y >= lo) & (y <= hi)
            y[h] = np.nan if D["name"] == "WONDER" else b["fill"]
        Ys.append(y)
    return Ys


def regs(D, T, tag):
    """Within groups: take-off on log population and on interstate density; with no interstate, on travel time."""
    rows = []
    def ols(x, names, k):
        g = D["g"][k]; y = T[k]; X = x[k]
        dm = lambda v: v - pd.Series(v).groupby(g).transform("mean").to_numpy()
        yd = dm(y); Xd = np.column_stack([dm(X[:, j]) for j in range(X.shape[1])])
        A = np.linalg.pinv(Xd.T @ Xd); b = A @ Xd.T @ yd; e = yd - Xd @ b
        S = sum(np.outer(Xd[g == u].T @ e[g == u], Xd[g == u].T @ e[g == u]) for u in np.unique(g))
        se = np.sqrt(np.diag(A @ S @ A)); r2 = 1 - (e ** 2).sum() / (yd ** 2).sum()
        return [dict(set=tag, model="+".join(names), term=n, b=b[j], se=se[j], z=b[j] / se[j], r2_within=r2, n=int(k.sum())) for j, n in enumerate(names)]
    lp = np.log(D["pop"]); iz = D["interstate"]; f = np.isfinite(T)
    z = lambda v, m: (v - v[m].mean()) / v[m].std()
    for names, cols in ((["log_pop"], [lp]), (["interstate_sd"], [iz]), (["log_pop", "interstate_sd"], [lp, iz])):
        rows += ols(np.column_stack(cols), names, f)
    if "tt" in D:
        n = ~D["any"] & np.isfinite(D["tt"])
        tz = z(D["tt"], n)
        rows += ols(np.column_stack([lp, tz]), ["log_pop", "tt_nearest_interstate_sd"], f & n)
    return rows


def real(outdir):
    global NB
    W, U, Z = load()
    q = pd.read_csv(M / "neighbours_queen.csv"); ix = pd.Series(np.arange(len(W["fips"])), index=W["fips"])
    q = q[q.i.isin(ix.index) & q.j.isin(ix.index) & (q.i < q.j)]; NB = (ix[q.i].to_numpy(), ix[q.j].to_numpy())
    bases = {"WONDER": W, "WONDER7": W, "UNSUP": U, "ZIP": Z}
    rows, reg = [], []
    for name, Q, mt in SPECS:
        D = bases[name]; s, T = stats(D, Q, mt, sevens=name == "WONDER7")
        s.update(set=name, q=Q, minthr=mt, places=int(np.isin(D["g"], list(SEVEN)).sum()) if name == "WONDER7" else len(D["g"]),
                 people_share=D["pop"][np.isfinite(T)].sum() / D["pop"].sum() if name != "WONDER7" else D["pop"][np.isfinite(T)].sum() / D["pop"][np.isin(D["g"], list(SEVEN))].sum())
        rows.append(s); reg += regs(D, T, f"{name} q={Q} min={mt}")
        print(name, Q, mt, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in s.items()}, flush=True)
        if name == "WONDER":   # nested sums of squares, and the state table for the figure
            k = np.isfinite(T); d = pd.DataFrame({"T": T[k], "st": D["g"][k], "div": D["div"][k], "white": np.nan})
            gm = d["T"].mean(); ss_t = ((d["T"] - gm) ** 2).sum()
            md = d.groupby("div")["T"].transform("mean"); ms = d.groupby("st")["T"].transform("mean")
            mk = pd.read_csv(ROOT / "data" / "heroin_market_state.csv").set_index("st").white   # white-powder and black-tar states (section 17)
            mm = d.assign(w=d.st.map(mk).fillna(-1)).groupby("w")["T"].transform("mean")
            rows.append(dict(set="WONDER nested", q=Q, minthr=mt, n=int(k.sum()), ss_division=((md - gm) ** 2).sum() / ss_t, ss_state_in_division=((ms - md) ** 2).sum() / ss_t, ss_within_state=((d["T"] - ms) ** 2).sum() / ss_t,
                             ss_heroin_market=((mm - gm) ** 2).sum() / ss_t))
            print(rows[-1], flush=True)
            y = np.where(np.isnan(W["blocks"][0]["Y"]), 5., W["blocks"][0]["Y"])
            pooled = pd.DataFrame(y).groupby(W["g"]).sum()
            Tst, _, _ = take_off(pooled.to_numpy(float), YEARS + .5, Q, 0, 5.)
            tb = pd.DataFrame({"st": pooled.index, "T_pooled": Tst}).merge(d.groupby("st")["T"].agg(n="size", T_q25=lambda v: v.quantile(.25), T_median="median", T_q75=lambda v: v.quantile(.75), T_min="min", T_max="max").reset_index(), on="st", how="left")
            tb["arrival"] = tb.st.map(pd.read_csv(M / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist); tb["state"] = tb.st.map(pd.read_csv(M / "arrival_halfyear.csv").set_index("st_fips").state)
            tb["q"] = Q; tb["division"] = tb.st.map(DIVISION)
            f = Path(outdir) / "timing_variance_states.csv"
            tb.to_csv(f, mode="a" if Q != .25 else "w", header=Q == .25, index=False)
            rows.append(dict(set="WONDER states pooled", q=Q, n=int(tb.T_pooled.notna().sum()), sd_pooled_takeoff=tb.T_pooled.std(), sd_arrival=tb.arrival.std(), r_pooled_arrival=tb[["T_pooled", "arrival"]].corr().iloc[0, 1],
                             slope_pooled_on_arrival=np.polyfit(tb.dropna(subset=["T_pooled"]).arrival, tb.dropna(subset=["T_pooled"]).T_pooled, 1)[0], arrival_min=tb.arrival.min(), arrival_max=tb.arrival.max()))
            print(rows[-1], flush=True)
    # overdispersion: 2022 against the mean of 2021 and 2023, in big places on the plateau; an upper bound on the noise, since real curves bend
    y = W["blocks"][0]["Y"]; a, b, c = y[:, 11], y[:, 12], y[:, 13]; mu = (a + b + c) / 3; k = np.isfinite(a + b + c) & (mu >= 30)
    e2 = (b - (a + c) / 2) ** 2 / 1.5
    rows.append(dict(set="WONDER overdispersion 2021-23", n=int(k.sum()), one_over_kappa=np.mean((e2[k] - mu[k]) / mu[k] ** 2)))
    print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(Path(outdir) / "timing_variance_real.csv", index=False)
    pd.DataFrame(reg).to_csv(Path(outdir) / "timing_variance_regs.csv", index=False)
    pd.set_option("display.width", 220); pd.set_option("display.max_rows", 100)
    print(pd.DataFrame(reg).round(3).to_string(index=False))


def sim(out, reps, seed):
    global NB
    rng = np.random.default_rng(seed)
    W, U, Z = load()
    q = pd.read_csv(M / "neighbours_queen.csv"); ix = pd.Series(np.arange(len(W["fips"])), index=W["fips"])
    q = q[q.i.isin(ix.index) & q.j.isin(ix.index) & (q.i < q.j)]; NB = (ix[q.i].to_numpy(), ix[q.j].to_numpy())
    pls = {id(D): plateau(D) for D in (W, U, Z)}
    worlds = [("same", 0.)] + [("sigma", s) for s in (0., .25, .5, .75, 1., 1.25, 1.5, 2.)] + [("lead", 1.), ("size", 1.)]
    rows = []
    bases = {"WONDER": W, "UNSUP": U, "ZIP": Z}
    for kappa in (5., 20., np.inf):
        for lag in (2, 3):
            for w, s in worlds:
                acc = {}
                for r in range(reps):
                    ys = {k: draw(D, pls[id(D)], w, lag, s, kappa, rng) for k, D in bases.items()}
                    for name, Q, mt in SPECS:
                        D = bases["WONDER" if name == "WONDER7" else name]
                        v, _ = stats(D, Q, mt, ys["WONDER" if name == "WONDER7" else name], sevens=name == "WONDER7")
                        for k, x in v.items():
                            acc.setdefault((name, Q, mt, k), []).append(x)
                for (name, Q, mt, k), x in acc.items():
                    x = np.array(x, float)
                    rows.append(dict(set=name, q=Q, minthr=mt, world=w, sigma=s, kappa=kappa, lag=lag, stat=k, mean=np.nanmean(x), lo=np.nanquantile(x, .025), hi=np.nanquantile(x, .975), reps=reps))
                print(kappa, lag, w, s, flush=True)
                pd.DataFrame(rows).to_csv(out, index=False)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "real":
        real(a[1])
    else:
        sim(a[1], int(a[2]), int(a[3]))
