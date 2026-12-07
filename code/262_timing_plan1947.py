"""A test of the legacy account in draft v68: the interstates shaped fentanyl's timing through the people who gathered along
them, not by carrying the drug faster. The chain is road -> growth since 1950 -> earlier take-off. code/260-261 showed it
with today's interstate density, which the growth itself may have placed. Here the road is the 1947 national interstate plan
(out/plan1947.csv, code/40: planned km per 100 km2, log1p, standardised), drawn before construction began and decades before
fentanyl.

Predictions, written before this ran. The account is supported if, within states and given 1950 size:
  P1  counties on the 1947 plan grew more from 1950 to 2010-2024 (all counties with a 1950 count);
  P2  timed counties on the plan took off earlier (reduced form, at 50% of peak; 25% as the second threshold);
  P3  most of P2 runs through that growth: the plan's slope shrinks towards zero once today's size is added;
  P4  the plan did not already pick faster-growing places: it does not predict growth from 1940 to 1950 by as much as P1
      (a placebo; the plan was drawn in 1947, construction followed the 1956 Act).
It fails if P1 or P2 is near zero, or if P4 shows the plan tracking growth that was already under way.
Also reported: two-stage least squares of take-off on interstate density instrumented by the plan, given 1950 size,
with the first-stage F, so the plan's slope can be read per SD of today's density.

Take-off and samples as code/260 (code/127's rule, WONDER, at least 10 deaths at Q x peak). State-clustered SEs.
Usage (repo root):  python -I code/262_timing_plan1947.py data/pop1950/cencounts.csv out/halfyear/timing_plan1947.csv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("p", ROOT / "code" / "260_timing_pop1950.py")
p = importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
NOISE = {.25: -0.146, .5: -0.117}   # zero-effect slope of take-off on today's log size, as in code/261


def demean(v, g):
    return v - pd.Series(v).groupby(g).transform("mean").to_numpy()


def iv(y, x_endog, z, w, g):
    """2SLS within groups: y on [x_endog, w] with instruments [z, w]; state-clustered sandwich. Returns b, se of x_endog and the first-stage F."""
    Y = demean(y, g); X = np.column_stack([demean(x_endog, g)] + [demean(c, g) for c in w.T]); Z = np.column_stack([demean(z, g)] + [demean(c, g) for c in w.T])
    A = np.linalg.inv(Z.T @ X); b = A @ Z.T @ Y; e = Y - X @ b
    S = sum(np.outer(Z[g == u].T @ e[g == u], Z[g == u].T @ e[g == u]) for u in np.unique(g))
    V = A @ S @ A.T
    # first stage: x on z and w, clustered t on z squared
    B = np.linalg.pinv(Z.T @ Z) @ Z.T @ X[:, 0]; u_ = X[:, 0] - Z @ B; Ai = np.linalg.pinv(Z.T @ Z)
    S1 = sum(np.outer(Z[g == u].T @ u_[g == u], Z[g == u].T @ u_[g == u]) for u in np.unique(g))
    F = (B[0] / np.sqrt((Ai @ S1 @ Ai)[0, 0])) ** 2
    return b[0], np.sqrt(V[0, 0]), F


def main(cen, out):
    W = p.load_wonder()
    c = pd.read_csv(cen, dtype={"fips": str})
    c = c[~c.fips.str.endswith("000") & ~c.fips.str.contains(r"\.")].assign(fips=lambda d: d.fips.astype(int)).set_index("fips")
    fx = pd.Series(W["fips"]).replace(p.RECODE)
    num = lambda col: pd.to_numeric(fx.map(c[col]), errors="coerce").to_numpy(float)
    l50, l40 = np.log(num("pop1950")), np.log(num("pop1940"))
    plan = pd.Series(W["fips"]).map(pd.read_csv(ROOT / "out" / "plan1947.csv").set_index("fips").plan47).to_numpy(float)
    plan_any = pd.Series(W["fips"]).map(pd.read_csv(ROOT / "out" / "plan1947.csv").set_index("fips").plan47_any).to_numpy(float)
    lp, iz, g = np.log(W["pop"]), W["interstate"], W["g"]
    fr = pd.read_csv(p.M / "frame.csv", usecols=["fips", "econ_distress", "rx_log", "urban", "ntl"]).groupby("fips").mean()
    hub = pd.read_csv(ROOT / "out" / "county_layer.csv").set_index("fips").hub
    fx_ = pd.Series(W["fips"])
    global CTRL
    CTRL = np.column_stack([fx_.map(hub).to_numpy(float)] + [fx_.map(fr[c]).to_numpy(float) for c in ("econ_distress", "rx_log", "urban", "ntl")])
    rows = []
    add = lambda tag, r, extra=None: rows.append(dict(test=tag, term=r["term"], b=r["b"], se=r["se"], z=r["z"], n=r["n"], **(extra or {})))
    base = np.isfinite(l50) & np.isfinite(plan)
    # P1: growth since 1950 on the plan, all counties; P4: growth 1940-1950 on the plan
    for tag, y, k in (("P1 growth 1950-today", lp - l50, base), ("P4 placebo growth 1940-1950", l50 - l40, base & np.isfinite(l40))):
        add(tag, p.ols(W, y, np.column_stack([plan, l50 if tag.startswith("P1") else l40]), ["plan47", "lsize_start"], k, "", "")[0])
    add("P1 growth 1950-today, interstate density", p.ols(W, lp - l50, np.column_stack([iz, l50]), ["interstate_sd", "l50"], base, "", "")[0])
    for Q in (.5, .25):
        T, _, _ = p.tv.timing(W, Q, 10)
        k = base & np.isfinite(T); q = f" q={Q}"
        add("P1 growth, timed counties" + q, p.ols(W, lp - l50, np.column_stack([plan, l50]), ["plan47", "l50"], k, "", "")[0])
        add("P2 take-off on plan, 1950 size" + q, p.ols(W, T, np.column_stack([plan, l50]), ["plan47", "l50"], k, "", "")[0])
        r3 = p.ols(W, T, np.column_stack([plan, l50, lp]), ["plan47", "l50", "l_today"], k, "", "")
        add("P3 take-off on plan, 1950 and today's size" + q, r3[0]); add("P3 slope on today's size given 1950" + q, r3[2])
        add("P2 noise removed" + q, p.ols(W, T - NOISE[Q] * lp, np.column_stack([plan, l50]), ["plan47", "l50"], k, "", "")[0])
        add("P2 take-off on plan, no size" + q, p.ols(W, T, np.column_stack([plan]), ["plan47"], k, "", "")[0])
        b, se, F = iv(T[k], iz[k], plan[k], np.column_stack([l50[k]]), g[k])
        rows.append(dict(test="IV take-off on interstate density, plan as instrument, 1950 size" + q, term="interstate_sd", b=b, se=se, z=b / se, n=int(k.sum()), first_stage_F=F))
        b, se, F = iv(lp[k] - l50[k], iz[k], plan[k], np.column_stack([l50[k]]), g[k])
        rows.append(dict(test="IV growth on interstate density, plan as instrument" + q, term="interstate_sd", b=b, se=se, z=b / se, n=int(k.sum()), first_stage_F=F))
        # Added after the first run had been read: P4 showed the plan tracking 1940s growth, and P3 showed little of the
        # plan's lead running through growth. So: 1940 size held as well (growth under way before the plan), and the plan
        # against today's interstate density, both sizes held.
        k4 = k & np.isfinite(l40)
        add("added: P2 with 1940 and 1950 size" + q, p.ols(W, T, np.column_stack([plan, l50, l40]), ["plan47", "l50", "l40"], k4, "", "")[0])
        add("added: P3 with 1940, 1950 and today's size" + q, p.ols(W, T, np.column_stack([plan, l50, l40, lp]), ["plan47", "l50", "l40", "l_today"], k4, "", "")[0])
        add("added: P1 growth with 1940 and 1950 size" + q, p.ols(W, lp - l50, np.column_stack([plan, l50, l40]), ["plan47", "l50", "l40"], k4, "", "")[0])
        rr = p.ols(W, T, np.column_stack([plan, iz, l50, lp]), ["plan47", "interstate_sd", "l50", "l_today"], k, "", "")
        add("added: plan and today's density, 1950 and today's size" + q, rr[0]); add("added: plan and today's density, 1950 and today's size" + q, rr[1])
        # Added with them: is the planned routes' lead the earlier drug markets or the design's county controls?
        kc = k & np.isfinite(CTRL).all(1)
        rc = p.ols(W, T, np.column_stack([plan, l50, lp, CTRL]), ["plan47", "l50", "l_today", "named_market", "econ_distress", "rx_log", "urban", "ntl"], kc, "", "")
        add("added: P3 with named market, distress, prescribing, urban share, night lights" + q, rc[0]); add("added: P3 with named market, distress, prescribing, urban share, night lights" + q, rc[3])
        for nm, cols in (("urban share and night lights", [3, 4]), ("named market", [0]), ("distress and prescribing", [1, 2])):
            add(f"added: P3 with {nm} only" + q, p.ols(W, T, np.column_stack([plan, l50, lp, CTRL[:, cols]]), ["plan47", "l50", "l_today"] + [f"c{j}" for j in cols], kc, "", "")[0])
        add("added: P2 with plan as any route, 1950 size" + q, p.ols(W, T, np.column_stack([plan_any, l50]), ["plan47_any", "l50"], k, "", "")[0])
    k4 = base & np.isfinite(l40)
    add("added: P1 growth 1950-today with 1940 size, all counties", p.ols(W, lp - l50, np.column_stack([plan, l50, l40]), ["plan47", "l50", "l40"], k4, "", "")[0])
    r = pd.DataFrame(rows); r.to_csv(out, index=False)
    pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 70); print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:3])
