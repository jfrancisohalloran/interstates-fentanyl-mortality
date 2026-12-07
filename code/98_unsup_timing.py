"""Section 35's timing test M2: did the connected places show fentanyl's rise first, in sources whose timing has never
been looked at? The M1 statistic of 94_me_timing.py, on the unsuppressed panels of data/unsup/ (96_unsup_panels.py).

Main sources (fentanyl deaths): San Diego, Marion IN, Cuyahoga, Pima and Milwaukee by month (ZIP areas), and Tennessee by
year (counties). Santa Clara's records begin after its arrival date, so its trailing 12-month sum starts too late
(2019-04) to time the rise; it is shown only against the arrival date. Secondary (M2b, broader outcomes by year): North Carolina (heroin or fentanyl), New
York (any opioid), Pennsylvania (all drugs; hidden counts of 1-5 at 3) and Nashville (all drugs). Allegheny's residence
ZIPs are reported on their own, since its incident ZIPs were shown in section 34; Connecticut, Cook (M1) and Virginia
(V2) are left out. Windows: each source's first full month or year through 2023 (Marion and Allegheny 2017, NY 2021).
Groups within a source: "connected", places with any interstate, against the rest ("any"); and, size-adjusted, places
above the source's median of interstate density residualised on log population against those below ("adj").
Signal: monthly, a group's pooled deaths over the trailing 12 months, and its signal month the first at which that sum
reaches Q of its own maximum in the window (as M1); yearly, the year at which the group's deaths first reach that level,
interpolated linearly within the year. For M2b the level is the group's mean before the arrival date plus Q of its rise
from there to its maximum (all-drug deaths start far above 25% of their peak). Q = 25% (50% as a sensitivity).
M2 = mean over the main sources of signal(rest) - signal(connected), in years; M2' the same with the "adj" groups.
p: the share of permutations (labels shuffled across places within each source, keeping each group's size) with a
mean lead at least as large: (1 + count) / (1 + N).

Modes:
  real OUT_CSV [N]                     the real statistics (N permutations, default 9999), each source's lead and each
                                       group's signal against the state's arrival date
  sim OUT_CSV WORLD LAG REPS SEED [N]  synthetic deaths on the real places (populations, exposures): no effect (null),
                                       connected places earlier (lead: 0.5 years per SD of interstate density), deeper
                                       (deep: plateau 12% higher per SD) or bigger places earlier (size: 0.5 years per SD
                                       of log population); take-off centred LAG years after the arrival date (1, 0, -1)
Usage (repo root):  python -I code/98_unsup_timing.py real out/halfyear/unsup_timing.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data" / "unsup"
MONTHLY = {"SanDiego": ("2005-01", "2023-12"), "SantaClara": ("2018-05", "2023-12"), "Marion": ("2010-04", "2017-12"),
           "Cuyahoga": ("2014-01", "2023-12"), "Pima": ("2017-01", "2023-12"), "Milwaukee": ("2005-01", "2023-12"),
           "Allegheny": ("2008-01", "2017-12")}
ANNUAL = {"TN": (2013, 2023), "NC": (2011, 2023), "NY": (2010, 2021), "PA": (2012, 2023), "Nashville": (2010, 2023)}
MAIN = ["SanDiego", "Marion", "Cuyahoga", "Pima", "Milwaukee", "TN"]
BROAD = ["NC", "NY", "PA", "Nashville"]
BASE = {"fentanyl": .5, "illicit opioids": 3, "any opioid": 5, "all drugs": 12}   # sim: per 100,000 a year before take-off


def groups(pl):
    any_ = pl.any_interstate.to_numpy() == 1
    x = np.log(pl["pop"].to_numpy(float))
    X = np.column_stack([np.ones_like(x), x])
    r = pl.density.to_numpy(float) - X @ np.linalg.lstsq(X, pl.density.to_numpy(float), rcond=None)[0]
    return {"any": any_, "adj": r > np.median(r)}


def sig_month(G, q):
    """First month index (in years) at which the trailing 12-month sum reaches q of its maximum; G is (k, months)."""
    C = np.cumsum(G, axis=1)
    R = np.full(G.shape, np.nan)
    R[:, 11] = C[:, 11]
    R[:, 12:] = C[:, 12:] - C[:, :-12]
    return np.argmax(R >= q * np.nanmax(R, axis=1, keepdims=True), axis=1) / 12


def sig_year(G, q, pre):
    """Year (fractional index) at which G first reaches its level: base + q (max - base), base the mean over the years
    flagged `pre` (none: 0), interpolated linearly from the year before."""
    base = G[:, pre].mean(axis=1) if pre.any() else np.zeros(len(G))
    thr = base + q * (G.max(axis=1) - base)
    j = np.argmax(G >= thr[:, None], axis=1)
    i = np.arange(len(G))
    lo, hi = G[i, np.maximum(j - 1, 0)], G[i, j]
    return np.where(j > 0, j - 1 + (thr - lo) / np.where(hi > lo, hi - lo, 1), 0.)


def lead(src, Y, L, q):
    """Y: (places, periods); L: (n, places) booleans. Rest minus connected signal, in years."""
    L = L.astype(float)
    if src in MONTHLY:
        f = lambda G: sig_month(G, q)
    else:
        pre = ARR_PRE[src] if src in BROAD else np.zeros(Y.shape[1], bool)
        f = lambda G: sig_year(G, q, pre)
    return f((1 - L) @ Y) - f(L @ Y)


def perms(lab, n, rng):
    return lab[np.argsort(rng.random((n, len(lab))), axis=1)]


def test(panels, srcs, which, q, n, rng):
    obs = {s: float(lead(s, panels[s][0], panels[s][1][which][None, :], q)[0]) for s in srcs}
    pm = np.mean([lead(s, panels[s][0], perms(panels[s][1][which], n, rng), q) for s in srcs], axis=0)
    m = np.mean(list(obs.values()))
    return m, obs, (1 + np.sum(pm >= m - 1e-12)) / (1 + n)


def shells():
    pl = pd.read_csv(D / "places.csv", dtype={"place": str})
    out = {}
    for s in list(MONTHLY) + list(ANNUAL):
        p = pl[(pl.source == s) & (pl["pop"] > 0)].reset_index(drop=True)
        if s in MONTHLY:
            per = pd.period_range(*MONTHLY[s], freq="M").astype(str).tolist()
            t = np.array([int(m[:4]) + (int(m[5:]) - .5) / 12 for m in per])
        else:
            per = list(range(ANNUAL[s][0], ANNUAL[s][1] + 1)); t = np.array(per) + .5
        out[s] = (p, per, t)
    return out


SH = shells()
ARR_PRE = {s: np.array([y + 1 <= SH[s][0].arrival.iloc[0] for y in SH[s][1]]) for s in ANNUAL}


def load_real():
    mo = pd.read_csv(D / "monthly.csv", dtype={"place": str}); an = pd.read_csv(D / "annual.csv", dtype={"place": str})
    panels = {}
    for s, (p, per, t) in SH.items():
        if s in MONTHLY:
            y = mo[mo.source == s].pivot_table(index="place", columns="month", values="n", aggfunc="sum")
        else:
            a = an[an.source == s].assign(v=lambda d: (d.lo + d.hi) / 2)
            y = a.pivot_table(index="place", columns="year", values="v", aggfunc="sum")
        panels[s] = (y.reindex(index=p.place, columns=per).fillna(0).to_numpy(float), groups(p))
    return panels


def real(out, n):
    rng = np.random.default_rng(20261051)
    panels = load_real()
    rows = []
    for which in ("any", "adj"):
        for q in (.25, .5):
            for name, srcs in (("M2", MAIN), ("M2b", BROAD), ("Allegheny (residence ZIP)", ["Allegheny"])):
                m, obs, p = test(panels, srcs, which, q, n, rng)
                rows.append(dict(stat=name + ("'" if which == "adj" else ""), grouping=which, q=q, source="+".join(srcs),
                                 value=m, p=p))
                if len(srcs) > 1:
                    rows += [dict(stat="lead (years)", grouping=which, q=q, source=s, value=v, p=np.nan) for s, v in obs.items()]
    for s, (p, per, t) in SH.items():   # each group's signal against the state's arrival date (years), "any" groups, Q 25%
        Y, labs = panels[s]
        lab = labs["any"][None, :].astype(float)
        for g, G in (("connected", lab @ Y), ("rest", (1 - lab) @ Y)):
            v = sig_month(G, .25)[0] if s in MONTHLY else sig_year(G, .25, ARR_PRE[s] if s in BROAD else np.zeros(len(per), bool))[0]
            rows.append(dict(stat=f"{g} signal minus arrival (years)", grouping="any", q=.25, source=s,
                             value=t[0] + v - p.arrival.iloc[0], p=np.nan))
    pd.DataFrame(rows).to_csv(out, index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False))


def sim(out, world, lag, reps, seed, n):
    rng = np.random.default_rng(seed)
    z = lambda v: (v - v.mean()) / v.std()
    pre = {s: (p, t, groups(p), z(p.density.to_numpy(float)), z(np.log(p["pop"].to_numpy(float))),
               BASE[p.outcome.iloc[0]]) for s, (p, per, t) in SH.items()}
    rows = []
    for r in range(reps):
        panels = {}
        for s, (p, t, labs, zd, zp, b0) in pre.items():
            k = len(p)
            d = lag + rng.normal(0, 1.2, k) - (world == "lead") * .5 * zd - (world == "size") * .5 * zp
            plateau = 30 * np.exp(rng.normal(0, .5, k) + (world == "deep") * .12 * zd)
            base = b0 * np.exp(rng.normal(0, .5, k)) if s in BROAD else np.full(k, b0)
            rate = base[:, None] + plateau[:, None] / (1 + np.exp(-(t[None, :] - p.arrival.iloc[0] - d[:, None]) / .8))
            per_year = 12 if s in MONTHLY else 1
            Y = rng.poisson(p["pop"].to_numpy(float)[:, None] / 1e5 * rate / per_year * rng.gamma(5, .2, (k, len(t)))).astype(float)
            if s == "PA":
                Y[(Y >= 1) & (Y <= 5)] = 3
            panels[s] = (Y, labs)
        for which in ("any", "adj"):
            m, obs, pv = test(panels, MAIN, which, .25, n, rng)
            mb, _, pb = test(panels, BROAD, which, .25, n, rng)
            rows.append(dict(world=world, lag=lag, rep=r, grouping=which, M2=m, p=pv, M2b=mb, p_b=pb,
                             **{f"lead_{s}": v for s, v in obs.items()}))
    pd.DataFrame(rows).to_csv(out, index=False)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "real":
        real(a[1], int(a[2]) if len(a) > 2 else 9999)
    else:
        sim(a[1], a[2], float(a[3]), int(a[4]), int(a[5]), int(a[6]) if len(a) > 6 else 999)
