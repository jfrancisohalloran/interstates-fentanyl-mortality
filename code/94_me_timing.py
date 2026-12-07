"""Section 34's item 4(b): did the places on the interstates show fentanyl's rise first? A monthly version of V2 on
medical examiners' record-level deaths, which are not suppressed (data/me_panel/, from 93_me_panel.py).

Sources: Connecticut's towns and Cook County's ZCTAs, by residence; Allegheny County by incident ZIP, descriptive only.
Window: each source's first full month through 2023-12 (Connecticut 2012-01, Cook 2014-08, Allegheny 2008-01).
Groups within a source: "connected", places with any interstate inside them, against the rest ("any"); and,
size-adjusted, places above the source's median of interstate density residualised on log population against those
below ("adj"). Places without a population are left out.
Signal: a group's pooled fentanyl deaths summed over the trailing 12 months; its signal month is the first month that
sum reaches Q of its own maximum in the window (Q = 25%; 50% as a sensitivity).
M1 = mean over Connecticut and Cook of signal(rest) - signal(connected), in months; M1' the same with the "adj" groups.
p: the share of permutations (labels shuffled across places within each source, keeping each group's size) with a
mean lead at least as large: (1 + count) / (1 + N).

Modes:
  real OUT_CSV [N]                   the real statistics (N permutations, default 9999), each source's leads and each
                                     group's signal month against the state's arrival date
  sim OUT_CSV WORLD LAG REPS SEED [N]  synthetic monthly deaths for the real places (populations, exposures) with no
                                     effect (null), connected places earlier (lead: take-off 0.5 years earlier per SD of
                                     interstate density), deeper (deep: plateau 12% higher per SD) or bigger places earlier
                                     (size: 0.5 years per SD of log population); take-off centred LAG years after the
                                     arrival date (1, 0, -1), as in 80_validate_table1.R; one row per replicate with p.
                                     Added 2026-10-30: later (take-off 0.5 years later per SD), and LAG 2 or 3 (real
                                     take-offs come about two years after the dated arrival).
Usage (repo root):  python -I code/94_me_timing.py real out/halfyear/me_timing.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "data" / "me_panel"
WIN = {"CT": ("2012-01", "2023-12"), "Cook": ("2014-08", "2023-12"), "Allegheny": ("2008-01", "2023-12")}
ARRIVAL = {"CT": 2014.25, "Cook": 2016.25, "Allegheny": 2015.25}   # ds-core v5 half-year dates: CT, IL, PA
MAIN = ["CT", "Cook"]


def months(src):
    a, b = WIN[src]
    return pd.period_range(a, b, freq="M").astype(str).tolist()


def groups(pl):
    """Boolean 'connected' labels for one source: any interstate, and size-adjusted (above the median residual)."""
    any_ = pl.any_interstate.to_numpy() == 1
    x = np.log(pl["pop"].to_numpy(float))
    X = np.column_stack([np.ones_like(x), x])
    beta = np.linalg.lstsq(X, pl.density.to_numpy(float), rcond=None)[0]
    r = pl.density.to_numpy(float) - X @ beta
    return {"any": any_, "adj": r > np.median(r)}


def signal(G, q):
    """First month index at which the trailing 12-month sum reaches q of its maximum; G is (k, months)."""
    C = np.cumsum(G, axis=1)
    R = np.full(G.shape, np.nan)
    R[:, 11] = C[:, 11]
    R[:, 12:] = C[:, 12:] - C[:, :-12]
    ok = R >= q * np.nanmax(R, axis=1, keepdims=True)
    return np.argmax(ok, axis=1)


def leads(Y, lab, q):
    """Y: (places, months) counts; lab: (k, places) booleans. Returns rest minus connected signal, in months."""
    L = lab.astype(float)
    return signal((1 - L) @ Y, q) - signal(L @ Y, q)


def perm_labels(lab, n, rng):
    return np.array([rng.permutation(lab) for _ in range(n)])


def test(panels, which, q, n, rng):
    """M (mean lead over MAIN), each source's lead and the permutation p for the grouping `which`."""
    obs, perm = {}, []
    for s in MAIN:
        Y, labs = panels[s]
        lab = labs[which]
        obs[s] = float(leads(Y, lab[None, :], q)[0])
        perm.append(leads(Y, perm_labels(lab, n, rng), q))
    m, pm = np.mean(list(obs.values())), np.mean(perm, axis=0)
    return m, obs, (1 + np.sum(pm >= m)) / (1 + n)


def load_real():
    pl = pd.read_csv(P / "places.csv", dtype={"place": str})
    pm = pd.read_csv(P / "place_month.csv", dtype={"place": str})
    panels, info = {}, {}
    for s in WIN:
        p = pl[(pl.source == s) & (pl["pop"] > 0)].reset_index(drop=True)
        ms = months(s)
        y = pm[(pm.source == s) & pm.month.isin(ms)].pivot_table(index="place", columns="month", values="fent", aggfunc="sum")
        Y = y.reindex(index=p.place, columns=ms).fillna(0).to_numpy()
        panels[s] = (Y, groups(p)); info[s] = (p, ms)
    return panels, info


def real(out, n):
    rng = np.random.default_rng(20261035)
    panels, info = load_real()
    rows = []
    for which in ("any", "adj"):
        for q in (.25, .5):
            m, obs, p = test(panels, which, q, n, rng)
            rows.append(dict(stat="M1" if which == "any" else "M1'", grouping=which, q=q, source="CT+Cook", value=m, p=p))
            for s in MAIN:
                rows.append(dict(stat="lead (months)", grouping=which, q=q, source=s, value=obs[s], p=np.nan))
        Y, labs = panels["Allegheny"]   # descriptive: incident ZIP
        for q in (.25, .5):
            lab = labs[which]
            o = float(leads(Y, lab[None, :], q)[0]); pp = leads(Y, perm_labels(lab, n, rng), q)
            rows.append(dict(stat="lead (months), incident ZIP", grouping=which, q=q, source="Allegheny", value=o,
                             p=(1 + np.sum(pp >= o)) / (1 + n)))
    for s in WIN:   # each group's signal month against the state's arrival date (years)
        Y, labs = panels[s]; ms = info[s][1]
        for which in ("any",):
            lab = labs[which][None, :]
            for g, sig in (("connected", signal(lab.astype(float) @ Y, .25)[0]), ("rest", signal((1 - lab) @ Y, .25)[0])):
                t = int(ms[sig][:4]) + (int(ms[sig][5:]) - .5) / 12
                rows.append(dict(stat=f"{g} signal minus arrival (years)", grouping=which, q=.25, source=s,
                                 value=t - ARRIVAL[s], p=np.nan))
    pd.DataFrame(rows).to_csv(out, index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False))


def sim(out, world, lag, reps, seed, n):
    """Synthetic monthly fentanyl deaths on the real places; the statistic and test are the real ones."""
    rng = np.random.default_rng(seed)
    pl = pd.read_csv(P / "places.csv", dtype={"place": str})
    rows = []
    base = {}
    for s in MAIN:
        p = pl[(pl.source == s) & (pl["pop"] > 0)].reset_index(drop=True)
        ms = months(s)
        t = np.array([int(m[:4]) + (int(m[5:]) - .5) / 12 for m in ms])
        z = lambda v: (v - v.mean()) / v.std()
        base[s] = (p, t, groups(p), z(p.density.to_numpy(float)), z(np.log(p["pop"].to_numpy(float))))
    for r in range(reps):
        panels = {}
        for s in MAIN:
            p, t, labs, zd, zp = base[s]
            k = len(p)
            d = lag + rng.normal(0, 1.2, k) - (world == "lead") * .5 * zd + (world == "later") * .5 * zd - (world == "size") * .5 * zp
            plateau = 30 * np.exp(rng.normal(0, .5, k) + (world == "deep") * .12 * zd)
            rate = .5 + plateau[:, None] / (1 + np.exp(-(t[None, :] - ARRIVAL[s] - d[:, None]) / .8))   # per 100,000 a year
            mu = p["pop"].to_numpy(float)[:, None] / 1e5 * rate / 12 * rng.gamma(5, .2, (k, len(t)))
            panels[s] = (rng.poisson(mu), labs)
        for which in ("any", "adj"):
            m, obs, pv = test(panels, which, .25, n, rng)
            rows.append(dict(world=world, lag=lag, rep=r, grouping=which, M=m, lead_CT=obs["CT"], lead_Cook=obs["Cook"], p=pv))
    pd.DataFrame(rows).to_csv(out, index=False)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "real":
        real(a[1], int(a[2]) if len(a) > 2 else 9999)
    else:
        sim(a[1], a[2], float(a[3]), int(a[4]), int(a[5]), int(a[6]) if len(a) > 6 else 999)
