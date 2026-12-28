"""Section 35: earlier or deeper, separated. Within each source both groups share one smooth curve f (a penalised cubic
B-spline in time, on the log scale) and the connected group gets its own shift and scale:
    log rate_g(t) = f(t + shift * c_g) + log(scale) * c_g,   c_g = 1 for the connected group.
A positive shift means the connected places reached each level of the curve that many years earlier; scale is their
rate relative to the rest's at the same point of the curve (above 1: deeper). The shift is found by profiling the
Poisson likelihood over a grid (coarse, then fine); the null comes from permuting the labels across places within the
source (group sizes kept), and intervals from resampling places within each group.

Sources (data/unsup/ from 96_unsup_panels.py): fentanyl deaths by month for the record-level counties' ZIP areas (Cook,
San Diego, Marion, Allegheny, Milwaukee, Cuyahoga, Pima) and Connecticut's towns; by year for Tennessee's, Virginia's
Wisconsin's, Kentucky's, Minnesota's and Maryland's counties (hidden counts of 1-4 at 2.5; Kentucky has no county
table for 2019-2020); and the supply side, Indiana's lab cases by quarter: fentanyl cases with all cases as the exposure (Lake and
Porter left out: their cases fall away after 2007 as another lab takes them). SS_GROUP=mail instead splits each state's
counties at the median of mail access (test 1) residualised on log population and urbanicity. Groupings: any interstate; interstate
density residualised on log population, split at the median (adj); and for ZIP areas and towns, residualised on log
population and log distance from the centre (adjc).
Modes:
  real OUT_CSV [NPERM] [NBOOT] [LAST]     the real fits (LAST: last year, default 2023; 2019 drops the 2020-23 surge)
  sim OUT_CSV WORLD LAG REPS SEED         synthetic counts on the real places (worlds: null, lead, later, deep, shallow,
                                          size; take-off LAG years after the arrival date), fits only (no permutations)
Usage (repo root):  python -I code/103_unsup_shift_scale.py real out/halfyear/unsup_shift_scale.csv 499 199
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import BSpline

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data" / "unsup"
MONTHLY = {"Cook": "2014-08", "SanDiego": "2005-01", "Marion": "2010-04", "Allegheny": "2008-01", "Milwaukee": "2005-01",
           "Cuyahoga": "2014-01", "Pima": "2017-01", "CT": "2012-01"}
END = {"Marion": 2017, "Allegheny": 2017}
ANNUAL = {"TN": 2013, "VA": 2010, "WI": 2010, "KY": 2011, "MN": 2011, "MD": 2010}
GAP = {"KY": {2019, 2020}}   # years a source does not report: left out of its series, not counted as zeros
SETS = {"ZIP areas within a county": ["Cook", "SanDiego", "Marion", "Allegheny", "Milwaukee", "Cuyahoga", "Pima"],
        "counties and towns across a state": ["TN", "VA", "CT", "WI", "KY", "MN", "MD"], "supply: Indiana labs": ["INlab"]}
LAB_OUT = {"18089", "18127"}   # Lake, Porter


GROUP_VAR = __import__("os").environ.get("SS_GROUP", "density")   # "mail": test 1's mail access (county sources only)


def hc1(model):
    """Fit a GLM with HC1 standard errors. For a GLM statsmodels returns HC0 under either name, so the factor n / (n - k) is applied here."""
    f = model.fit(cov_type="HC0"); n = model.exog.shape[0]; k = np.linalg.matrix_rank(model.exog)
    assert k == model.exog.shape[1] and n > k, ("redundant or too many columns", n, k)
    before = np.sqrt(np.diag(np.asarray(f.cov_params())))
    f._results.cov_params_default = f._results.cov_params_default * (n / (n - k))   # f is a wrapper, and setting it there would change nothing
    assert np.allclose(np.asarray(f.bse), before * np.sqrt(n / (n - k))), "the factor did not reach the standard errors"
    return f


def groups(p):
    if GROUP_VAR == "mail":   # counties above the median of mail access residualised on log population and urbanicity
        t1 = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "test1_county.csv").set_index("fips")
        fr = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "frame.csv", usecols=["fips", "urban"]).drop_duplicates("fips").set_index("fips")
        f = p.place.astype(int)
        X = np.column_stack([np.ones(len(p)), np.log(p["pop"].to_numpy(float)), f.map(fr.urban).fillna(0).to_numpy()])
        y = f.map(t1["mail"]).fillna(t1["mail"].median()).to_numpy(float)
        r = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
        return {"adj": r > np.median(r)}
    any_ = p.any_interstate.to_numpy() == 1
    lp = np.log(p["pop"].to_numpy(float))
    out = {"any": any_}
    for name, cols in (("adj", [lp]), ("adjc", [lp, np.log1p(p.dist_km.to_numpy(float))] if p.dist_km.notna().all() else None)):
        if cols is None:
            continue
        X = np.column_stack([np.ones(len(p))] + cols)
        y = p.density.to_numpy(float)
        r = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
        out[name] = r > np.median(r)
    return out


def shells(last):
    pl = pd.read_csv(D / "places.csv", dtype={"place": str})
    out = {}
    for s in (list(ANNUAL) if GROUP_VAR == "mail" else list(MONTHLY) + list(ANNUAL) + ["INlab"]):
        p = pl[(pl.source == s) & (pl["pop"] > 0)]
        if s == "INlab":
            p = p[~p.place.isin(LAB_OUT)]
        p = p.reset_index(drop=True)
        if s in MONTHLY:
            per = pd.period_range(MONTHLY[s], f"{min(END.get(s, last), last)}-12", freq="M").astype(str).tolist()
            t, dt = np.array([int(m[:4]) + (int(m[5:]) - .5) / 12 for m in per]), 1 / 12
        elif s in ANNUAL:
            per = [y for y in range(ANNUAL[s], last + 1) if y not in GAP.get(s, ())]; t, dt = np.array(per) + .5, 1.
        else:
            per = [f"{y}Q{q}" for y in range(2007, min(last, 2020) + 1) for q in range(1, 5)]
            t, dt = np.array([int(x[:4]) + (int(x[5]) - .5) / 4 for x in per]), .25
        out[s] = dict(p=p, per=per, t=t, dt=dt, labs=groups(p))
    return out


def load_real(sh):
    mo = pd.read_csv(D / "monthly.csv", dtype={"place": str})
    an = pd.read_csv(D / "annual.csv", dtype={"place": str})
    lab = pd.read_csv(D / "in_lab.csv", dtype={"place": str})
    for s, z in sh.items():
        if s in MONTHLY:
            y = mo[mo.source == s].pivot_table(index="place", columns="month", values="n", aggfunc="sum")
        elif s in ANNUAL:
            y = an[an.source == s].assign(v=lambda d: (d.lo + d.hi) / 2).pivot_table(index="place", columns="year", values="v",
                                                                                     aggfunc="sum")   # WI's hidden 1-4 at 2.5
        else:
            y = lab.pivot_table(index="place", columns="quarter", values="fent", aggfunc="sum")
            e = lab.pivot_table(index="place", columns="quarter", values="cases", aggfunc="sum")
            z["E"] = e.reindex(index=z["p"].place, columns=z["per"]).fillna(0).to_numpy(float)
        z["Y"] = y.reindex(index=z["p"].place, columns=z["per"]).fillna(0).to_numpy(float)
        if s != "INlab":
            z["E"] = np.repeat(z["p"]["pop"].to_numpy(float)[:, None] / 1e5 * z["dt"], len(z["per"]), axis=1)
    return sh


def basis(x, lo, hi, step):
    m = max(int(round((hi - lo) / step)) + 1, 4)
    kn = np.r_[[lo] * 3, np.linspace(lo, hi, m), [hi] * 3]
    return BSpline.design_matrix(np.clip(x, lo, hi), kn, 3).toarray()


def irls(X, y, off, pen, it=60):
    """Penalised Poisson regression; pen is the penalty matrix (zero rows for unpenalised columns)."""
    b = np.zeros(X.shape[1]); b[:-1] = np.log(max(y.sum(), .5) / np.exp(off).sum())
    for _ in range(it):
        eta = np.clip(X @ b + off, -30, 30); mu = np.exp(eta)
        z = eta - off + (y - mu) / mu
        A = X.T @ (mu[:, None] * X) + pen
        nb = np.linalg.solve(A, X.T @ (mu * z))
        if np.max(np.abs(nb - b)) < 1e-7:
            b = nb; break
        b = nb
    mu = np.exp(np.clip(X @ b + off, -30, 30))
    dev = 2 * np.sum(np.where(y > 0, y * np.log(np.where(y > 0, y, 1) / mu), 0) - (y - mu))
    return b, dev + b @ pen @ b


def fit(t, yc, yr, ec, er, step):
    """Shift (years, positive: connected earlier) and log scale for one pair of group series."""
    lo, hi = t.min() - 3.5, t.max() + 3.5
    y = np.r_[yr, yc]; off = np.log(np.maximum(np.r_[er, ec], 1e-12))
    keep = np.r_[er, ec] > 0
    k = basis(t[:1], lo, hi, step).shape[1]
    Dm = np.diff(np.eye(k), 2, axis=0); pen = np.zeros((k + 1, k + 1)); pen[:k, :k] = Dm.T @ Dm
    def prof(s):
        X = np.column_stack([np.r_[basis(t, lo, hi, step), basis(t + s, lo, hi, step)], np.r_[np.zeros(len(t)), np.ones(len(t))]])
        return irls(X[keep], y[keep], off[keep], pen)
    grid = np.arange(-3, 3.001, .25)
    d = [prof(s)[1] for s in grid]
    s0 = grid[int(np.argmin(d))]
    fine = np.arange(s0 - .25, s0 + .2501, 1 / 24)
    fine = fine[(fine >= -3) & (fine <= 3)]
    r = [prof(s) for s in fine]
    j = int(np.argmin([x[1] for x in r]))
    return float(fine[j]), float(r[j][0][-1])


def series(z, lab):
    L = lab.astype(float)
    return (L @ z["Y"], (1 - L) @ z["Y"], L @ z["E"], (1 - L) @ z["E"])


def one(z, lab):
    yc, yr, ec, er = series(z, lab)
    return fit(z["t"], yc, yr, ec, er, 2. if z["dt"] < 1 else 3.)


def real(out, nperm, nboot, last):
    rng = np.random.default_rng(20261103)
    sh = load_real(shells(last))
    rows, perm = [], {}
    for s, z in sh.items():
        for g, lab in z["labs"].items():
            sft, lsc = one(z, lab)
            pm = np.array([one(z, rng.permutation(lab)) for _ in range(nperm)])
            ic, ir = np.where(lab)[0], np.where(~lab)[0]
            bs = []
            for _ in range(nboot):
                idx = np.r_[rng.choice(ic, len(ic)), rng.choice(ir, len(ir))]
                zb = dict(z, Y=z["Y"][idx], E=z["E"][idx])
                bs.append(one(zb, np.r_[np.ones(len(ic), bool), np.zeros(len(ir), bool)]))
            bs = np.array(bs)
            perm[(s, g)] = pm
            rows.append(dict(source=s, grouping=g, shift=sft, scale=np.exp(lsc), n_conn=int(lab.sum()), n_rest=int((~lab).sum()),
                             shift_lo=np.quantile(bs[:, 0], .05), shift_hi=np.quantile(bs[:, 0], .95),
                             scale_lo=np.exp(np.quantile(bs[:, 1], .05)), scale_hi=np.exp(np.quantile(bs[:, 1], .95)),
                             p_shift=(1 + np.sum(pm[:, 0] >= sft)) / (1 + nperm), p_scale=(1 + np.sum(pm[:, 1] >= lsc)) / (1 + nperm),
                             p_shift_low=(1 + np.sum(pm[:, 0] <= sft)) / (1 + nperm), p_scale_low=(1 + np.sum(pm[:, 1] <= lsc)) / (1 + nperm)))
            print(f"{s:10s} {g:5s} shift {sft:+.2f} y [{rows[-1]['shift_lo']:+.2f}, {rows[-1]['shift_hi']:+.2f}] p {rows[-1]['p_shift']:.3f}"
                  f" | scale {np.exp(lsc):.2f} [{rows[-1]['scale_lo']:.2f}, {rows[-1]['scale_hi']:.2f}] p {rows[-1]['p_scale']:.3f}", flush=True)
    r = pd.DataFrame(rows)
    for name, srcs in SETS.items():   # mean over the set's sources, against the same permutations combined by index
        for g in ("any", "adj", "adjc"):
            x = r[(r.source.isin(srcs)) & (r.grouping == g)]
            if x.empty:
                continue
            pm = np.mean([perm[(s, g)] for s in x.source], axis=0)
            ms, ml = x["shift"].mean(), np.log(x.scale).mean()
            rows.append(dict(source=f"mean: {name}", grouping=g, shift=ms, scale=np.exp(ml), n_conn=len(x),
                             p_shift=(1 + np.sum(pm[:, 0] >= ms)) / (1 + nperm), p_scale=(1 + np.sum(pm[:, 1] >= ml)) / (1 + nperm),
                             p_shift_low=(1 + np.sum(pm[:, 0] <= ms)) / (1 + nperm), p_scale_low=(1 + np.sum(pm[:, 1] <= ml)) / (1 + nperm)))
    pd.DataFrame(rows).assign(last_year=last).to_csv(out, index=False)
    print(pd.DataFrame(rows[len(r):]).round(3).to_string(index=False))


def sim(out, world, lag, reps, seed):
    """Fentanyl counts drawn as in 98_unsup_timing.py (deaths) or 99_indiana_supply.R (lab share), then fitted."""
    rng = np.random.default_rng(seed)
    sh = load_real(shells(2023))
    zs = lambda v: (v - v.mean()) / v.std()
    rows = []
    for r in range(reps):
        for s, z in sh.items():
            p = z["p"]; k = len(p); zd = zs(p.density.to_numpy(float)); zp = zs(np.log(p["pop"].to_numpy(float)))
            d = lag + rng.normal(0, 1.2, k) - .5 * zd * (world == "lead") + .5 * zd * (world == "later") - .5 * zp * (world == "size")
            m = np.exp(rng.normal(0, .5, k) + .12 * zd * (world == "deep") - .12 * zd * (world == "shallow"))
            L = 1 / (1 + np.exp(-(z["t"][None, :] - p.arrival.iloc[0] - d[:, None]) / .8))
            if s == "INlab":
                share = .0015 * np.exp(rng.normal(0, .5, k))[:, None] + .05 * m[:, None] * L
                Y = rng.binomial(z["E"].astype(int), np.minimum(share * rng.gamma(5, .2, z["E"].shape), 1)).astype(float)
            else:
                rate = .5 + 30 * m[:, None] * L
                Y = rng.poisson(z["E"] * rate * rng.gamma(5, .2, z["E"].shape)).astype(float)
            zz = dict(z, Y=Y)
            for g in ("any", "adj"):
                sft, lsc = one(zz, z["labs"][g])
                rows.append(dict(world=world, lag=lag, rep=r, source=s, grouping=g, shift=sft, log_scale=lsc))
    pd.DataFrame(rows).to_csv(out, index=False)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "real":
        real(a[1], int(a[2]) if len(a) > 2 else 499, int(a[3]) if len(a) > 3 else 199, int(a[4]) if len(a) > 4 else 2023)
    else:
        sim(a[1], a[2], float(a[3]), int(a[4]), int(a[5]))
