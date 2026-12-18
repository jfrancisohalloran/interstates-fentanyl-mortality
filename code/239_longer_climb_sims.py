"""Timing against a place's own peak removes the bias of a fixed line, but it has a mirror bias: a place whose curve climbs for
longer reaches 25% of its own peak later, though it started on the same date. The state counts say connected places' curves
did keep climbing (the gradient widens from 2016-17 to 2021-23). This script asks what the paper's two timing methods return
in worlds built that way, and whether a longer climb could hide a real head start.

Worlds, on the real places, populations and hiding rules. Each place's curve is base + plateau x logistic((t - mid) / s).
  lead    connected places start LEAD years earlier per SD of interstate density (0, 0.25 or 0.5);
  climb   their rise time s is exp(CLIMB) times longer per SD (0, 0.05, 0.1, 0.2, 0.3), with the start of the curve, the date it reaches
          5% of its plateau, held where it was: mid = d + (s - 0.8) x log(19). So with LEAD = 0 every place starts together and
          connected places reach their peak later.
The world with both at 0 is the no-difference world; LEAD = 0.5 and CLIMB = 0 is the paper's head-start world.

Modes:
  own OUT_CSV WORLD REPS SEED   127's own-peak take-off (its simulator's draw, with the two terms above): the within-state slope of
                                take-off on interstate density with log population held, per replicate, on WONDER at 25% and 50% of
                                peak and on the seven states' counts at 25%; lag 2 and 3 years, sigma 1, gamma noise 5.
  ss OUT_CSV WORLD REPS SEED    103's shift-and-scale fit (its simulator's draw, with the two terms above and, where CLIMB > 0, a
                                plateau 12% higher per SD): shift and log scale by source and grouping, per replicate; lag 2.
  widen OUT_CSV                 with no noise: how much the log gap per SD between connected and other places widens from
                                2016-17 to 2021-23 under each CLIMB, for a place in a state dated at the seven states' mean.
  rise OUT_CSV                  the real counts: the years a place takes from 25% to 50% of its own peak, regressed within states on
                                interstate density with log population held. The own mode records the same slope in every world, so
                                the real one says how much longer connected places climbed, in the worlds' own units.
  summary DIR OUT_CSV           means and percentiles by world from DIR/own_*.csv and DIR/ss_*.csv.
WORLD is an index into WORLDS. Run from the paper folder on the cluster, where data/unsup, data/mechanism_inputs and data/spread are.
Every output holds statistics by world, no counts.
"""
import glob
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
WORLDS = [(0., 0.), (.5, 0.), (0., .1), (0., .2), (0., .3), (.5, .1), (.5, .2), (.5, .3), (.25, .2), (0., .05), (.5, .05), (.25, .05), (.25, .1), (.25, 0.)]   # (LEAD, CLIMB)
L19 = np.log(19.)


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, ROOT / "code" / file)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def own(out, w, reps, seed):
    tv = load("tv", "127_timing_variance.py")
    lead, climb = WORLDS[w]; rng = np.random.default_rng(seed)
    W, U, Z = tv.load()
    q = pd.read_csv(tv.M / "neighbours_queen.csv"); ix = pd.Series(np.arange(len(W["fips"])), index=W["fips"])
    q = q[q.i.isin(ix.index) & q.j.isin(ix.index) & (q.i < q.j)]; tv.NB = (ix[q.i].to_numpy(), ix[q.j].to_numpy())
    pls = {id(D): tv.plateau(D) for D in (W, U)}

    def draw(D, pl, lag):   # 127's draw, world "sigma" at sigma = 1 and kappa = 5, with the lead and the longer climb
        n = len(D["g"]); z = D["interstate"]
        d = D["arrival"] + lag + rng.normal(0, 1, n) - lead * z
        s = .8 * np.exp(climb * z); mid = d + (s - .8) * L19
        base = .8 * np.exp(rng.normal(0, .3, n)); Ys = []
        for b in D["blocks"]:
            i = b["idx"]; t = b["t"]; yr = b["year"]; years = np.unique(yr); dt = b.get("dt", 1.)
            m = np.array([tv.MT.get(int(v), 1.) for v in yr]) / 1.65
            L = 1 / (1 + np.exp(-(t[None, :] - mid[i, None]) / s[i, None]))
            rate = base[i, None] + pl[i, None] * m[None, :] * L
            noise = rng.gamma(5., 1 / 5., (len(i), len(years)))[:, np.searchsorted(years, yr)]
            y = rng.poisson(D["pop"][i, None] / 1e5 * dt * rate * noise).astype(float)
            if b["hide"]:
                lo, hi = b["hide"]; h = (y >= lo) & (y <= hi)
                y[h] = np.nan if D["name"] == "WONDER" else b["fill"]
            Ys.append(y)
        return Ys

    rows = []
    for lag in (2, 3):
        for r in range(reps):
            ys = {"WONDER": draw(W, pls[id(W)], lag), "UNSUP": draw(U, pls[id(U)], lag)}
            Ts = {}
            for name, Q, mt in (("WONDER", .25, 10), ("WONDER", .5, 10), ("UNSUP", .25, 5), ("UNSUP", .5, 5)):
                D = W if name == "WONDER" else U
                v, Ts[name, Q] = tv.stats(D, Q, mt, ys[name])
                rows.append(dict(lead=lead, climb=climb, lag=lag, rep=r, set=name, q=Q, n=v.get("n"), b_interstate=v["b_interstate"],
                                 b_interstate_alone=v["b_interstate_alone"], b_logpop=v["b_logpop"]))
            for name, D in (("WONDER", W), ("UNSUP", U)):   # the climb itself: years from 25% to 50% of peak, on interstate density
                rise = Ts[name, .5] - Ts[name, .25]; v = tv.slopes(rise, D)
                rows.append(dict(lead=lead, climb=climb, lag=lag, rep=r, set=name + ", years from 25% to 50%", q=np.nan, n=int(np.isfinite(rise).sum()),
                                 b_interstate=v["b_interstate"], b_interstate_alone=v["b_interstate_alone"], b_logpop=v["b_logpop"]))
        pd.DataFrame(rows).to_csv(out, index=False)


def rise_real(out):
    """In the real counts: does the time a place takes from 25% to 50% of its own peak grow with interstate density, within states?"""
    tv = load("tv", "127_timing_variance.py")
    W, U, Z = tv.load(); rows = []
    for name, D, mt in (("WONDER", W, 10), ("UNSUP", U, 5)):
        T25, _, _ = tv.timing(D, .25, mt); T50, _, _ = tv.timing(D, .5, mt)
        for lab, y in (("years from 25% to 50%", T50 - T25), ("take-off at 25%, same places", np.where(np.isfinite(T50), T25, np.nan)),
                       ("take-off at 50%, same places", np.where(np.isfinite(T25), T50, np.nan))):
            k = np.isfinite(y); inv = np.unique(D["g"][k], return_inverse=True)[1]; n = np.bincount(inv)
            dm = lambda v: v - (np.bincount(inv, v) / n)[inv]
            yy, lp, iz = dm(y[k]), dm(np.log(D["pop"][k])), dm(D["interstate"][k])
            X = np.column_stack([lp, iz]); b = np.linalg.solve(X.T @ X, X.T @ yy); e = yy - X @ b
            V = np.linalg.inv(X.T @ X) * (e @ e) / (k.sum() - len(n) - 2)
            rows.append(dict(set=name, outcome=lab, places=int(k.sum()), states=len(n), b_interstate=b[1], se=np.sqrt(V[1, 1]), b_logpop=b[0], se_logpop=np.sqrt(V[0, 0]),
                             mean=float(np.mean(y[k]))))
    r = pd.DataFrame(rows); r.to_csv(out, index=False); pd.set_option("display.width", 220); print(r.round(3).to_string(index=False))


def shift_scale(out, w, reps, seed):
    ss = load("ss", "103_unsup_shift_scale.py")
    lead, climb = WORLDS[w]; rng = np.random.default_rng(seed); lag = 2.
    sh = ss.load_real(ss.shells(2023))
    zs = lambda v: (v - v.mean()) / v.std()
    rows = []
    for r in range(reps):
        for s, z in sh.items():
            if s == "INlab":
                continue
            p = z["p"]; k = len(p); zd = zs(p.density.to_numpy(float))
            d = lag + rng.normal(0, 1.2, k) - lead * zd
            sc = .8 * np.exp(climb * zd); mid = d + (sc - .8) * L19
            m = np.exp(rng.normal(0, .5, k) + .12 * zd * (climb > 0))
            L = 1 / (1 + np.exp(-(z["t"][None, :] - p.arrival.iloc[0] - mid[:, None]) / sc[:, None]))
            Y = rng.poisson(z["E"] * (.5 + 30 * m[:, None] * L) * rng.gamma(5, .2, z["E"].shape)).astype(float)
            zz = dict(z, Y=Y)
            for g in ("any", "adj"):
                sft, lsc = ss.one(zz, z["labs"][g])
                rows.append(dict(lead=lead, climb=climb, lag=lag, rep=r, source=s, grouping=g, shift=sft, log_scale=lsc))
        pd.DataFrame(rows).to_csv(out, index=False)


def widen(out):
    rows = []
    for climb in (0., .05, .1, .2, .3):
        for lag in (2., 3.):
            for arrival in (2014.25, 2015.25, 2016.25):
                def lg(t, z):
                    s = .8 * np.exp(climb * z); mid = arrival + lag + (s - .8) * L19
                    return np.log(.8 / 30 + 1 / (1 + np.exp(-(t - mid) / s)))   # base 0.8 against a plateau of 30 per 100,000
                gap = lambda t: lg(t, .5) - lg(t, -.5)
                early = np.mean([gap(t) for t in (2016.5, 2017.5)]); late = np.mean([gap(t) for t in (2021.5, 2022.5, 2023.5)])
                rows.append(dict(climb=climb, lag=lag, arrival=arrival, gap_2016_17=early, gap_2021_23=late, widening=late - early))
    r = pd.DataFrame(rows); r.to_csv(out, index=False); print(r.round(3).to_string(index=False))


def summary(d, out):
    rows = []
    fo = glob.glob(f"{d}/own_*.csv")
    if fo:
        o = pd.concat([pd.read_csv(f) for f in fo], ignore_index=True)
        for (lead, climb, lag, st, q), x in o.groupby(["lead", "climb", "lag", "set", "q"], dropna=False):
            b = x.b_interstate.dropna()
            rows.append(dict(method="own peak, years later per SD", lead=lead, climb=climb, lag=lag, set=st, grouping="", q=q, reps=len(b), mean=b.mean(),
                             sd=b.std(), p05=b.quantile(.05), p95=b.quantile(.95)))
    fs = glob.glob(f"{d}/ss_*.csv")
    if fs:
        s = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
        sets = {"states": ["TN", "VA", "CT", "WI", "KY", "MN", "MD"], "ZIP areas": ["Cook", "SanDiego", "Marion", "Allegheny", "Milwaukee", "Cuyahoga", "Pima"]}
        for name, srcs in sets.items():
            m = s[s.source.isin(srcs)].groupby(["lead", "climb", "rep", "grouping"])[["shift", "log_scale"]].mean().reset_index()
            for g, x in m.groupby("grouping"):
                nul = x[(x.lead == 0) & (x.climb == 0)]
                for (lead, climb), h in x.groupby(["lead", "climb"]):
                    rows.append(dict(method="shift and scale, shift in years (positive is earlier)", lead=lead, climb=climb, lag=2, set=name, grouping=g, q=np.nan,
                                     reps=len(h), mean=h["shift"].mean(), sd=h["shift"].std(), p05=h["shift"].quantile(.05), p95=h["shift"].quantile(.95),
                                     share_earlier=(h["shift"] > nul["shift"].quantile(.95)).mean() if len(nul) else np.nan,
                                     share_later=(h["shift"] < nul["shift"].quantile(.05)).mean() if len(nul) else np.nan,
                                     mean_scale=np.exp(h.log_scale.mean())))
    r = pd.DataFrame(rows); r.to_csv(out, index=False)
    pd.set_option("display.width", 250); print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "own":
        own(a[1], int(a[2]), int(a[3]), int(a[4]))
    elif a[0] == "ss":
        shift_scale(a[1], int(a[2]), int(a[3]), int(a[4]))
    elif a[0] == "widen":
        widen(a[1])
    elif a[0] == "rise":
        rise_real(a[1])
    else:
        summary(a[1], a[2])
