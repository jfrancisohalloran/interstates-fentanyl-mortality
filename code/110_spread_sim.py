"""Scoping the theory tests (tests 3 and 4): a simulator of fentanyl's spread between counties, observed through
WONDER's suppression and the size-robust onset rule, to check each test's power and false positives before it is run.

Networks (row-normalised shares P(i, j), as in 69_effective_distance.py): road, pop_j exp(-T_ij / 120) over the counties
within 120 minutes; social, Facebook friendship shares SCI_ij pop_j, each county's 50 largest; commuting (where i's
residents work) and migration (where i's in-migrants came from), from frame-era ACS shares.
Worlds (what drives onset), half-years 2012.0-2024.0: county i's hazard is
    a * 1{t >= its state's arrival date} * (pop_i / 100,000)^h + b * sum_j P_ij I_j(t),
with I_j = 1 once county j has tipped. arrival: a only; size: a with h = 1; road, social, commute, migration: a small
seeding hazard plus spread over that network (b > 0). a and b are set by `calibrate` so that each world tips about as
many counties, about as soon, as the real size-robust onsets show (60% of counties of 20,000+ by 2024, median 2019).
Observation: from a county's tipping point the death rate rises along a logistic curve (scale 0.8 years, centred a
year later) to a plateau of 18 per 100,000 x lognormal(0, 0.8); yearly Poisson deaths (gamma(5, 0.2) noise); counts of
1-9 hidden; onset13r as in 85_onsets.py (first year from 2013 with a shown count of 2+ and a rate of 10+ per 100,000,
counties of 20,000+; never = 2025).
Test 4's statistics: Spearman rho and linear R^2 of onset against effective distance (Brockmann-Helbing, link length
1 - ln P) from the best seed among the candidates (counties of 250,000+, border ports, heroin hubs, mail facilities), on
the social and on the road network; D_rho = rho_social - rho_road, D_r2 likewise; and the same within states (onset
and distance demeaned by state). Test 3's core, the network race of section 29 (race): a discrete-time logit of onset on
the share of each network's contacts already past onset the year before; each network's z; and zw, the same
network shares within state and year (a linear probability model on values demeaned within state-year cells, SEs
clustered by state), which absorbs each state's own timing.
Modes:
  prep OUT_NPZ                       networks, candidates and effective distances (reads data/spread, data/swan_mech,
                                     SCI_FILE env, default data/raw/sci/us_counties.csv)
  calibrate NPZ                      prints, for each world, the share of eligible counties tipped and the median onset
  sim NPZ OUT_CSV WORLD REPS SEED    test-4 statistics for REPS replicates of WORLD
Usage (repo root):  python -I code/110_spread_sim.py prep data/spread/sim_networks.npz
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import dijkstra

R = Path(__file__).resolve().parents[1]
SP, MECH = Path(os.environ.get("SPREAD_DIR", R / "data" / "spread")), Path(os.environ.get("MECH_DIR", R / "data" / "swan_mech"))
STEPS = np.arange(2012, 2024.001, .5)
PL, PSD = 18., .8   # plateau: median deaths per 100,000 a year, and its lognormal SD across counties
WORLDS = {   # a: seeding hazard after arrival (per half-year, at 100,000 people); h: size exponent; b: network weight.
    # Tuned (calibrate) to the real size-robust onsets: 60% of counties of 20,000+ by 2024, median 2019, 19% by 2017.
    "arrival": dict(a=1.6, h=0, b=0, net=None), "size": dict(a=1.6, h=1, b=0, net=None),
    "road": dict(a=.2, h=0, b=16, net="road"), "social": dict(a=.2, h=0, b=4, net="social"),
    "commute": dict(a=.2, h=0, b=8, net="commute"), "migration": dict(a=.4, h=0, b=4, net="migration")}


def prep(out):
    c = pd.read_csv(SP / "counties.csv"); n = len(c); ix = pd.Series(np.arange(n), index=c.fips)
    pop = c.pop2013.to_numpy(float)
    T = np.fromfile(SP / "T.bin", dtype=np.float32).reshape(n, n)
    i, j = np.nonzero((T <= 120) & ~np.eye(n, dtype=bool))
    w = pop[j] * np.exp(-T[i, j] / 120.)
    nets = {"road": (i, j, w)}
    sci = pd.read_csv(os.environ.get("SCI_FILE", R / "data" / "raw" / "sci" / "us_counties.csv"),
                      usecols=["user_region", "friend_region", "scaled_sci"])
    sci = sci[sci.user_region.isin(ix.index) & sci.friend_region.isin(ix.index) & (sci.user_region != sci.friend_region)]
    si, sj = ix[sci.user_region].to_numpy(), ix[sci.friend_region].to_numpy()
    sw = sci.scaled_sci.to_numpy(float) * pop[sj]
    top = pd.DataFrame({"i": si, "j": sj, "w": sw}).sort_values(["i", "w"], ascending=[True, False]).groupby("i").head(50)
    nets["social"] = (top.i.to_numpy(), top.j.to_numpy(), top.w.to_numpy())
    for name, f, a, b in (("commute", "commute_shares.csv", "res_fips", "work_fips"), ("migration", "migration_shares.csv", "dest_fips", "orig_fips")):
        d = pd.read_csv(MECH / f)
        d = d[d[a].isin(ix.index) & d[b].isin(ix.index) & (d[a] != d[b]) & (d.s > 0)]
        nets[name] = (ix[d[a]].to_numpy(), ix[d[b]].to_numpy(), d.s.to_numpy(float))
    arr = pd.read_csv(MECH / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist
    cand = np.flatnonzero((pop >= 250000) | (c.border == 1) | (c.hub == 1) | (c.mail == 1))
    save = dict(fips=c.fips.to_numpy(), pop=pop, st=c.st.to_numpy(), arrival=c.st.map(arr).to_numpy(float), cand=cand)
    for name, (a, b, w) in nets.items():
        P = sparse.csr_matrix((w, (a, b)), shape=(n, n))
        rs = np.asarray(P.sum(1)).ravel(); P = sparse.diags(np.where(rs > 0, 1 / np.maximum(rs, 1e-300), 0)) @ P
        P = P.tocsr(); save[f"{name}_data"], save[f"{name}_indices"], save[f"{name}_indptr"] = P.data, P.indices, P.indptr
        if name in ("road", "social"):
            L = P.copy(); L.data = 1 - np.log(L.data)
            save[f"D_{name}"] = dijkstra(L, directed=True, indices=cand).astype(np.float32)   # from each candidate to each county
        print(name, "links", P.nnz, "| counties with none", int((np.diff(P.indptr) == 0).sum()))
    np.savez_compressed(out, **save)
    print("counties", n, "| candidate seeds", len(cand))


def load(npz):
    z = dict(np.load(npz, allow_pickle=False))
    n = len(z["fips"])
    for k in ("road", "social", "commute", "migration"):
        z[k] = sparse.csr_matrix((z[f"{k}_data"], z[f"{k}_indices"], z[f"{k}_indptr"]), shape=(n, n))
    return z


def spread(z, world, rng):
    """Half-year of tipping for each county (inf: never by 2024)."""
    p = WORLDS[world]; n = len(z["pop"])
    base = p["a"] * (z["pop"] / 1e5) ** p["h"]
    tip = np.full(n, np.inf); I = np.zeros(n)
    for t in STEPS:
        lam = base * (t >= z["arrival"] - 1e-9) + (p["b"] * (z[p["net"]] @ I) if p["net"] else 0)
        new = (I == 0) & (rng.random(n) < 1 - np.exp(-.5 * lam))
        tip[new] = t + rng.random(new.sum()) * .5; I[new] = 1
    return tip


def observe(z, tip, rng):
    """Size-robust onset year (onset13r rule) from simulated, suppressed yearly deaths; 2025 if none."""
    yrs = np.arange(2010, 2025); pop = z["pop"]
    pl = PL * np.exp(rng.normal(0, PSD, len(pop)))
    rate = .5 + pl[:, None] / (1 + np.exp(-(yrs[None, :] + .5 - tip[:, None] - 1) / .8))
    y = rng.poisson(pop[:, None] / 1e5 * rate * rng.gamma(5, .2, rate.shape))
    shown = (y == 0) | (y >= 10)
    lo = np.where(shown, y, 1)
    ok = shown & (lo >= 2) & (lo / pop[:, None] * 1e5 >= 10) & (yrs[None, :] >= 2013) & (pop[:, None] >= 20000)
    any_ = (lo / pop[:, None] * 1e5 >= 10) & (yrs[None, :] >= 2013)   # onset13: all counties, suppressed = 1
    first = lambda m: np.where(m.any(1), yrs[np.argmax(m, axis=1)], 2025).astype(float)
    return first(ok), first(any_)


def stat(z, y, k):
    """Best-seed Spearman rho and linear R^2 of onset against effective distance, on the road and social networks; and
    the same within states (onset and distance demeaned by state), which removes each state's arrival gradient."""
    out = {}
    def ranks(M):   # row-wise ranks, standardised; rows with no finite value are dropped by the caller
        rx = pd.DataFrame(M.T).rank().to_numpy().T
        return (rx - np.nanmean(rx, 1, keepdims=True)) / np.nanstd(rx, 1, keepdims=True)
    st = z["st"][k]; yk = y[k]
    yw = yk - pd.Series(yk).groupby(st).transform("mean").to_numpy()
    for net in ("road", "social"):
        D = z[f"D_{net}"][:, k].astype(float); D[~np.isfinite(D)] = np.nan
        keep = np.isfinite(D).sum(1) > 50; D = D[keep]; cf = z["fips"][z["cand"][keep]]
        for tag, yy, DD in (("", yk, D), ("_within", yw, D - pd.DataFrame(D.T).groupby(st).transform("mean").to_numpy().T)):
            ry = pd.Series(yy).rank().to_numpy(); ry = (ry - ry.mean()) / ry.std()
            rho = np.nanmean(ranks(DD) * ry[None, :], axis=1)
            b = int(np.nanargmax(rho)); d = DD[b]; ok = np.isfinite(d)
            out[f"rho{tag}_{net}"] = rho[b]; out[f"r2{tag}_{net}"] = np.corrcoef(d[ok], yy[ok])[0, 1] ** 2
            out[f"seed{tag}_{net}"] = int(cf[b])
    for tag in ("", "_within"):
        out[f"D_rho{tag}"] = out[f"rho{tag}_social"] - out[f"rho{tag}_road"]
        out[f"D_r2{tag}"] = out[f"r2{tag}_social"] - out[f"r2{tag}_road"]
    return out


def logit(y, X, it=50):
    """Logistic regression by Newton-Raphson (a small ridge keeps separated year effects finite); coefficients, SEs."""
    b = np.zeros(X.shape[1]); R = 1e-6 * np.eye(X.shape[1])
    for _ in range(it):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
        H = X.T @ ((p * (1 - p))[:, None] * X) + R
        step = np.linalg.solve(H, X.T @ (y - p) - R @ b)
        b += step
        if np.max(np.abs(step)) < 1e-8:
            break
    return b, np.sqrt(np.diag(np.linalg.inv(H)))


def race(z, y, y13, k):
    """Section 29's network race on simulated onsets: a discrete-time logit of onset (counties of 20,000+, 2014-2024)
    on the share of each network's contacts already past onset13 the year before, log population, the state's arrival
    and year effects. Returns each network's z."""
    rows = []
    for t in range(2014, 2025):
        risk = k[y[k] >= t]
        I = (y13 <= t - 1).astype(float)
        E = np.column_stack([z[net] @ I for net in ("road", "social", "commute", "migration")])[risk]
        rows.append(np.column_stack([np.full(len(risk), t), (y[risk] == t).astype(float), E, np.log(z["pop"][risk]),
                                     (t >= z["arrival"][risk]).astype(float)]))
    d = np.vstack(rows)
    yrs = np.unique(d[:, 0]); Y = (d[:, [0]] == yrs[None, 1:]).astype(float)
    X = np.column_stack([np.ones(len(d)), d[:, 2:8], Y])
    b, se = logit(d[:, 1], X)
    zv = b[1:5] / se[1:5]
    out = {f"z_{net}": v for net, v in zip(("road", "social", "commute", "migration"), zv)}
    # within state and year: a linear probability model on values demeaned within state-year cells (which absorbs each
    # state's own timing), log population as a control; SEs clustered by state
    st = np.concatenate([z["st"][k[y[k] >= t]] for t in range(2014, 2025)])
    cell = pd.Series(st.astype(int) * 10000 + d[:, 0].astype(int))
    W = pd.DataFrame(np.column_stack([d[:, 1], d[:, 2:7]])).groupby(cell.to_numpy()).transform(lambda v: v - v.mean()).to_numpy()
    yw, Xw = W[:, 0], W[:, 1:]
    bw = np.linalg.lstsq(Xw, yw, rcond=None)[0]; e = yw - Xw @ bw
    A = np.linalg.pinv(Xw.T @ Xw)
    S = sum(np.outer(Xw[st == g].T @ e[st == g], Xw[st == g].T @ e[st == g]) for g in np.unique(st))
    sew = np.sqrt(np.diag(A @ S @ A))
    out.update({f"zw_{net}": v for net, v in zip(("road", "social", "commute", "migration"), bw[:4] / sew[:4])})
    return out


def sim(npz, out, world, reps, seed):
    rng = np.random.default_rng(seed); z = load(npz)
    k = np.flatnonzero(z["pop"] >= 20000)
    rows = []
    for r in range(reps):
        y, y13 = observe(z, spread(z, world, rng), rng)
        rows.append(dict(world=world, rep=r, share_onset=(y[k] < 2025).mean(), median_onset=np.median(y[k][y[k] < 2025]),
                         **stat(z, y, k), **race(z, y, y13, k)))
    pd.DataFrame(rows).to_csv(out, index=False)


def calibrate(npz):
    rng = np.random.default_rng(1); z = load(npz); k = np.flatnonzero(z["pop"] >= 20000)
    for w in WORLDS:
        ys = [observe(z, spread(z, w, rng), rng)[0][k] for _ in range(3)]
        print(f"{w:10s} share with onset {np.mean([(y < 2025).mean() for y in ys]):.2f} (real .60) | median "
              f"{np.mean([np.median(y[y < 2025]) for y in ys]):.1f} (real 2019) | share by 2017 "
              f"{np.mean([(y <= 2017).mean() for y in ys]):.2f} (real .19)")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "prep":
        prep(a[1])
    elif a[0] == "calibrate":
        calibrate(a[1])
    else:
        sim(a[1], a[2], a[3], int(a[4]), int(a[5]))
