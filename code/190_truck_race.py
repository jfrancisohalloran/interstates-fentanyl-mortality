"""A truck-weighted race, run first through 110's simulator, since onset races mislead in worlds with no network (section 36).

Sections 29 and 36 weighted the road network by population only: P(i, j) proportional to pop_j exp(-T_ij / 120).
Trucks entered only as county measures of how high deaths ran (sections 3 and 38a). Two networks are added here, on
the same travel times and the same 120-minute reach:
  truck    P(i, j) proportional to trucks_j exp(-T_ij / 120): fentanyl reaches a county from the busy-truck places near it
  truckpc  P(i, j) proportional to (trucks_j / pop_j) exp(-T_ij / 120): the same with each county's size taken out,
           so the network doesn't load on big places the way Facebook ties do (SCOPING_theory_tests.md, test 3)
trucks_j is county j's truck-miles a day: FAF4 2012 from 04_simple_measures.py (main), or observed interstate truck
traffic, single-unit and combination, averaged over HPMS 2018 and 2019 from 53_pull_freight.py (check: after fentanyl,
counted rather than modelled, interstates only, so counties without one carry no weight as a source).
Plain proximity is road travel time from the seed itself (time), section 29c's "road travel time" geography.

The corridor networks weight each link by how busy the road between the two counties is, not by the far county:
  corridor   P(i, j) proportional to pop_j exp(-T_ij / 120) (F_ij / median F)^g
  corridorx  P(i, j) proportional to exp(-T_ij / 120) (F_ij / median F)^g, with size taken out
F_ij is the truck AADT along the fastest FAF4 path from i's population centre to j's, averaged over the path's km
(2012, the routing graph of 02_build_graph.py, parallel links handled as in 03_network.py). g = 1 main, 2 sharper
(env CORRIDOR_G). The bottleneck, the path's least-busy link, is written too.

Worlds: 110's arrival, size, road and social, and four new ones, truck, truckpc, corridor and corridorx, where onset spreads over that
network from a small seeding hazard (a, b set by `calibrate` to the real size-robust onsets, as in 110).

Statistics per replicate, as in 110: for each network the best seed's Spearman rho of onset with effective distance
(Brockmann and Helbing, link length 1 - ln P), its linear R^2, and the same within states; and section 29's hazard
race with 110's four exposures plus one truck exposure (race_truck, race_truckpc), with each network's z overall
and within state and year.

Decision rule, written before any real value is read:
  - a truck network "wins" the distance race when its rho beats road, social and time;
  - the race is usable for that network only if it wins in at least 80% of its own world's replicates and in at most
    20% of the arrival-only and size-only replicates;
  - only if usable is the real value read, and it supports busy-road spread only if it is above the 95th percentile
    of both no-network worlds; otherwise the paper reports that a truck network can't be told apart from size.

Modes (paths are explicit; data stay outside git): trucks faf4 COUNTY_ANALYSIS_CSV OUT_CSV FAF4 2012 truck-miles a day
  (out/county_analysis.csv, truck_vmt) trucks hpms HPMS_COUNTY_YEAR_CSV OUT_CSV HPMS 2018-19 interstate truck-miles a day
  corridor GRAPH_NPZ IN_NPZ OUT_CSV F_ij for every county pair within 120 minutes; T.bin and counties.csv from IN_NPZ's
  folder prep IN_NPZ TRUCKS_CSV CORRIDOR_CSV OUT_NPZ 110's sim_networks.npz plus the truck and corridor networks calibrate
  NPZ [WORLD:a:b ...] share tipped and median onset per world, against the real ones sim NPZ OUT_CSV WORLD REPS SEED
  statistics for REPS replicates of WORLD distinct NPZ how far each network's effective distances differ from the road one's
  rule SIM_GLOB the decision rule, from the simulations alone real NPZ ONSET_CSV SIM_GLOB OUT_CSV real statistics placed
  among the simulated worlds (after the rule)

First check (2026-11-08, `distinct`, no onsets used): from the same seed, effective distance on the truck network ranks
counties of 20,000+ 0.996 alike with the road network's, truckpc 0.990 and plain travel time 0.989 (median over seeds;
HPMS 0.993 and 0.985). Re-weighting the destination barely moves effective distance, which is set by how many
120-minute steps a county lies from the seed. So this version can't tell busy roads from roads; a test of busyness
has to weight the link by the trucks on the road between the two counties: the corridor networks, gated by the
same check before any simulation.

Corridor check (2026-11-08, no onsets used). `corridor` reproduces T exactly on all 82,948 pairs; truck AADT along the
paths runs from 248 to 9,907 a day between the 5th and 95th percentiles. Yet effective distance on the corridor
network ranks counties 0.997 alike with the road one's (corridorx 0.992; with g = 2, 0.992 and 0.991). The race's
exposures agree as closely: in arrival-only worlds at 2016, 2018 and 2020, corridor exposure correlates 0.994 with
road exposure (corridorx 0.982; g = 2, 0.984 and 0.975), above Facebook ties' 0.941, which section 36 already found
the race can't separate from roads. Gate failed: the simulations were not run. Within two hours, the counties a
county is exposed to are the same few neighbours however their links are weighted, so on this design the busyness of
the roads can't be told apart from the roads.
Usage (repo root):  python -I code/190_truck_race.py sim data/spread/truck_networks.npz out.csv truck 500 20261108
"""
import glob
import importlib.util
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import dijkstra

R = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("s110", R / "code" / "110_spread_sim.py")
s110 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s110)

BASE_NETS = ("road", "social", "commute", "migration")
TRUCK_NETS = ("truck", "truckpc", "corridor", "corridorx")
DIST_NETS = ("road", "social", "time") + TRUCK_NETS
# Tuned with `calibrate` (2026-11-08) to the real size-robust onsets, as 110's worlds are.
s110.WORLDS.update({t: dict(a=.2, h=0, b=16, net=t) for t in TRUCK_NETS})
SIM_WORLDS = ("arrival", "size", "road", "social") + TRUCK_NETS


def trucks(src, path, out):
    if src == "faf4":
        d = pd.read_csv(path, usecols=["fips", "truck_vmt"]).rename(columns={"truck_vmt": "trucks"})
    elif src == "hpms":
        h = pd.read_csv(path, dtype={"county_fips": str})
        h = h[h.year.isin([2018, 2019])]
        h["trucks"] = h.vmt_su_daily.fillna(0) + h.vmt_cu_daily.fillna(0)
        d = h.groupby([h.county_fips.astype(int).rename("fips"), "year"]).trucks.sum().groupby("fips").mean().reset_index()
    else:
        raise SystemExit("trucks source must be faf4 or hpms")
    d.to_csv(out, index=False)
    print(src, "counties", len(d), "| with trucks", int((d.trucks > 0).sum()), "| total truck-miles a day", round(d.trucks.sum()))


def corridor(graph_npz, in_npz, out):
    g = np.load(graph_npz, allow_pickle=True); folder = Path(in_npz).parent
    c = pd.read_csv(folder / "counties.csv"); n = len(c)
    assert (g["c_fips"] == c.fips.to_numpy()).all(), "graph and counties.csv disagree on county order"
    u, v, w = g["u"], g["v"], g["minutes"]; N = len(g["xy"])
    key = np.minimum(u, v).astype(np.int64) * N + np.maximum(u, v)
    o = np.lexsort((w, key)); eid = o[np.r_[True, key[o][1:] != key[o][:-1]]]   # fastest of parallel links, as in 03
    a, b, ekey = u[eid], v[eid], key[eid]
    assert np.all(np.diff(ekey) > 0)
    G = sparse.csr_matrix((np.r_[w[eid], w[eid]], (np.r_[a, b], np.r_[b, a])), shape=(N, N))
    km, tr = g["km"][eid], np.nan_to_num(g["aadtt"][eid])
    cn, cc = g["c_node"], g["c_conn"]
    T = np.fromfile(folder / "T.bin", dtype=np.float32).reshape(n, n)
    rows = []
    for i in range(n):
        js = np.flatnonzero(T[i] <= 120); js = js[js != i]
        if not len(js):
            continue
        d, p = dijkstra(G, directed=True, indices=cn[i], return_predecessors=True, limit=240)
        reached = np.flatnonzero(np.isfinite(d)); idx = np.full(N, -1); idx[reached] = np.arange(len(reached))
        x = reached[p[reached] >= 0]; px = p[x]
        k = np.searchsorted(ekey, np.minimum(x, px).astype(np.int64) * N + np.maximum(x, px))
        L = np.zeros(len(reached)); LT = np.zeros(len(reached)); MN = np.full(len(reached), np.inf); P = np.full(len(reached), -1)
        L[idx[x]], LT[idx[x]], MN[idx[x]], P[idx[x]] = km[k], km[k] * tr[k], tr[k], idx[px]
        while (P >= 0).any():   # pointer jumping: sums and minimum along each node's path to the origin
            m = P >= 0; q = P[m]
            L[m] += L[q]; LT[m] += LT[q]; MN[m] = np.minimum(MN[m], MN[q]); P[m] = P[q]
        jj = idx[cn[js]]; ok = jj >= 0
        Lj = np.where(ok, L[np.maximum(jj, 0)], np.nan)
        rows.append(pd.DataFrame({"i": i, "j": js, "T": T[i, js], "t_path": np.where(ok, cc[i] + d[cn[js]] + cc[js], np.nan),
                                  "km": Lj, "f_mean": np.where(Lj > 0, LT[np.maximum(jj, 0)] / np.where(Lj > 0, Lj, 1), np.nan),
                                  "f_min": np.where(Lj > 0, MN[np.maximum(jj, 0)], np.nan)}))
        if (i + 1) % 500 == 0:
            print("origins", i + 1, flush=True)
    r = pd.concat(rows, ignore_index=True); r.to_csv(out, index=False)
    print("pairs", len(r), "| without a path value", int(r.f_mean.isna().sum()),
          "| median |path time - T| minutes", round(float((r.t_path - r["T"]).abs().median()), 2),
          "| truck AADT along paths: median", round(float(r.f_mean.median())), "IQR",
          [round(float(q)) for q in r.f_mean.quantile([.25, .75])])


def prep(in_npz, trucks_csv, corridor_csv, out):
    z = dict(np.load(in_npz, allow_pickle=False)); folder = Path(in_npz).parent
    c = pd.read_csv(folder / "counties.csv"); n = len(c)
    assert (c.fips.to_numpy() == z["fips"]).all(), "counties.csv and the networks disagree on county order"
    pop = z["pop"]
    tr = pd.read_csv(trucks_csv).set_index("fips").trucks.reindex(z["fips"]).fillna(0).to_numpy(float)
    T = np.fromfile(folder / "T.bin", dtype=np.float32).reshape(n, n)
    i, j = np.nonzero((T <= 120) & ~np.eye(n, dtype=bool))
    k = np.exp(-T[i, j] / 120.)
    cr = pd.read_csv(corridor_csv)
    F = sparse.csr_matrix((cr.f_mean.fillna(-1).to_numpy(), (cr.i, cr.j)), shape=(n, n))
    f = np.asarray(F[i, j]).ravel(); fT = np.asarray(F[j, i]).ravel()
    f = np.where(f > 0, f, np.where(fT > 0, fT, np.nan)); med = np.nanmedian(f); f = np.where(np.isfinite(f), f, med)
    gam = float(os.environ.get("CORRIDOR_G", "1")); fr = (f / med) ** gam
    print("corridor pairs filled from the reverse path or the median", int((~(np.asarray(F[i, j]).ravel() > 0)).sum()), "| g", gam)
    for name, w in (("truck", tr[j] * k), ("truckpc", tr[j] / pop[j] * k), ("corridor", pop[j] * k * fr), ("corridorx", k * fr)):
        keep = w > 0
        P = sparse.csr_matrix((w[keep], (i[keep], j[keep])), shape=(n, n))
        rs = np.asarray(P.sum(1)).ravel(); P = (sparse.diags(np.where(rs > 0, 1 / np.maximum(rs, 1e-300), 0)) @ P).tocsr()
        z[f"{name}_data"], z[f"{name}_indices"], z[f"{name}_indptr"] = P.data, P.indices, P.indptr
        L = P.copy(); L.data = 1 - np.log(L.data)
        z[f"D_{name}"] = dijkstra(L, directed=True, indices=z["cand"]).astype(np.float32)
        print(name, "links", P.nnz, "| counties with none", int((np.diff(P.indptr) == 0).sum()))
    z["D_time"] = T[z["cand"]].astype(np.float32)
    z["trucks"] = tr
    lp, lt = np.log(pop), np.log1p(tr)
    print("corr of log trucks with log population", round(np.corrcoef(lp, lt)[0, 1], 2),
          "| of log trucks per resident with log population", round(np.corrcoef(lp, np.log1p(tr / pop * 1e3))[0, 1], 2))
    np.savez_compressed(out, **z)


def load(npz):
    z = dict(np.load(npz, allow_pickle=False)); n = len(z["fips"])
    for k in BASE_NETS + TRUCK_NETS:
        z[k] = sparse.csr_matrix((z[f"{k}_data"], z[f"{k}_indices"], z[f"{k}_indptr"]), shape=(n, n))
    return z


def stat(z, y, k):
    """110's stat() over every distance network, plus which network wins and each truck network's lead."""
    out = {}
    def ranks(M):
        rx = pd.DataFrame(M.T).rank().to_numpy().T
        return (rx - np.nanmean(rx, 1, keepdims=True)) / np.nanstd(rx, 1, keepdims=True)
    st = z["st"][k]; yk = y[k]
    yw = yk - pd.Series(yk).groupby(st).transform("mean").to_numpy()
    for net in DIST_NETS:
        D = z[f"D_{net}"][:, k].astype(float); D[~np.isfinite(D)] = np.nan
        keep = np.isfinite(D).sum(1) > 50; D = D[keep]; cf = z["fips"][z["cand"][keep]]
        for tag, yy, DD in (("", yk, D), ("_within", yw, D - pd.DataFrame(D.T).groupby(st).transform("mean").to_numpy().T)):
            ry = pd.Series(yy).rank().to_numpy(); ry = (ry - ry.mean()) / ry.std()
            rho = np.nanmean(ranks(DD) * ry[None, :], axis=1)
            b = int(np.nanargmax(rho)); d = DD[b]; ok = np.isfinite(d)
            out[f"rho{tag}_{net}"] = rho[b]; out[f"r2{tag}_{net}"] = np.corrcoef(d[ok], yy[ok])[0, 1] ** 2
            out[f"seed{tag}_{net}"] = int(cf[b])
    for tag in ("", "_within"):
        for t in TRUCK_NETS:
            rival = max(out[f"rho{tag}_{r}"] for r in ("road", "social", "time"))
            out[f"lead{tag}_{t}"] = out[f"rho{tag}_{t}"] - rival
            out[f"win{tag}_{t}"] = int(out[f"lead{tag}_{t}"] > 0)
    return out


def race(z, y, y13, k, nets):
    """110's race() with any list of exposures: discrete-time logit of onset on each network's share of contacts past
    onset13 the year before, log population, arrival and year effects; and the within-state-and-year version."""
    m = len(nets); rows = []
    for t in range(2014, 2025):
        risk = k[y[k] >= t]
        I = (y13 <= t - 1).astype(float)
        E = np.column_stack([z[net] @ I for net in nets])[risk]
        rows.append(np.column_stack([np.full(len(risk), t), (y[risk] == t).astype(float), E, np.log(z["pop"][risk]),
                                     (t >= z["arrival"][risk]).astype(float)]))
    d = np.vstack(rows)
    yrs = np.unique(d[:, 0]); Y = (d[:, [0]] == yrs[None, 1:]).astype(float)
    X = np.column_stack([np.ones(len(d)), d[:, 2:4 + m], Y])
    b, se = s110.logit(d[:, 1], X)
    out = {f"z_{net}": v for net, v in zip(nets, b[1:1 + m] / se[1:1 + m])}
    st = np.concatenate([z["st"][k[y[k] >= t]] for t in range(2014, 2025)])
    cell = pd.Series(st.astype(int) * 10000 + d[:, 0].astype(int))
    W = pd.DataFrame(np.column_stack([d[:, 1], d[:, 2:3 + m]])).groupby(cell.to_numpy()).transform(lambda v: v - v.mean()).to_numpy()
    yw, Xw = W[:, 0], W[:, 1:]
    bw = np.linalg.lstsq(Xw, yw, rcond=None)[0]; e = yw - Xw @ bw
    A = np.linalg.pinv(Xw.T @ Xw)
    S = sum(np.outer(Xw[st == g].T @ e[st == g], Xw[st == g].T @ e[st == g]) for g in np.unique(st))
    sew = np.sqrt(np.diag(A @ S @ A))
    out.update({f"zw_{net}": v for net, v in zip(nets, bw[:m] / sew[:m])})
    return out


def races(z, y, y13, k):
    out = {}
    for t in TRUCK_NETS:
        r = race(z, y, y13, k, BASE_NETS + (t,))
        out.update({f"race_{t}_{key}": v for key, v in r.items()})
        out[f"race_{t}_top"] = int(r[f"z_{t}"] > max(r[f"z_{b}"] for b in BASE_NETS))
    return out


def sim(npz, out, world, reps, seed):
    rng = np.random.default_rng(seed); z = load(npz)
    k = np.flatnonzero(z["pop"] >= 20000)
    rows = []
    for r in range(reps):
        y, y13 = s110.observe(z, s110.spread(z, world, rng), rng)
        rows.append(dict(world=world, rep=r, share_onset=(y[k] < 2025).mean(), median_onset=np.median(y[k][y[k] < 2025]),
                         **stat(z, y, k), **races(z, y, y13, k)))
        if (r + 1) % 25 == 0:
            print(world, r + 1, flush=True)
    pd.DataFrame(rows).to_csv(out, index=False)


def calibrate(npz, overrides, reps=3):
    for o in overrides:
        w, a, b = o.split(":"); s110.WORLDS[w] = dict(s110.WORLDS[w], a=float(a), b=float(b))
    rng = np.random.default_rng(1); z = load(npz); k = np.flatnonzero(z["pop"] >= 20000)
    worlds = [o.split(":")[0] for o in overrides] or SIM_WORLDS
    for w in worlds:
        ys = [s110.observe(z, s110.spread(z, w, rng), rng)[0][k] for _ in range(reps)]
        print(f"{w:8s} a={s110.WORLDS[w]['a']} b={s110.WORLDS[w]['b']} | share with onset "
              f"{np.mean([(y < 2025).mean() for y in ys]):.2f} (real .60) | median "
              f"{np.mean([np.median(y[y < 2025]) for y in ys]):.1f} (real 2019) | share by 2017 "
              f"{np.mean([(y <= 2017).mean() for y in ys]):.2f} (real .19)")


def real(npz, onset_csv, sim_glob, out):
    """The real statistics, and for each simulated world the share of replicates at or above them. Run only after the
    decision rule has been read off the simulations."""
    z = load(npz); k = np.flatnonzero(z["pop"] >= 20000)
    on = pd.read_csv(onset_csv).set_index("fips").reindex(z["fips"])
    y, y13 = on.onset13r.fillna(2025).to_numpy(), on.onset13.fillna(2025).to_numpy()
    rv = {**stat(z, y, k), **races(z, y, y13, k)}
    sims = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(sim_glob))])
    rows = []
    for key, v in rv.items():
        if key.startswith("seed"):
            continue
        row = dict(stat=key, real=v)
        for w, g in sims.groupby("world"):
            if key in g:
                row[f"mean_{w}"] = g[key].mean(); row[f"ge_{w}"] = (g[key] >= v).mean()
        rows.append(row)
    pd.DataFrame(rows).to_csv(out, index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False))


def distinct(npz):
    """Median over seeds of the rank correlation between each network's effective distances and the road network's,
    counties of 20,000+. Uses no onsets."""
    z = dict(np.load(npz, allow_pickle=False)); k = np.flatnonzero(z["pop"] >= 20000)
    for net in ("time", "social") + TRUCK_NETS:
        rs = []
        for r in range(len(z["cand"])):
            x, y = z["D_road"][r, k], z[f"D_{net}"][r, k]; ok = np.isfinite(x) & np.isfinite(y)
            if ok.sum() > 50:
                rs.append(pd.Series(x[ok]).rank().corr(pd.Series(y[ok]).rank()))
        print(f"{net:8s} median rank correlation with road, over {len(rs)} seeds: {np.median(rs):.3f}")


def rule(sim_glob):
    """The decision rule, from the simulations alone."""
    s = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(sim_glob))])
    cols = [f"win{tag}_{t}" for t in TRUCK_NETS for tag in ("", "_within")] + [f"race_{t}_top" for t in TRUCK_NETS]
    tab = s.groupby("world")[cols].mean().round(3)
    print("share of replicates in which each truck statistic wins, by world\n", tab.to_string())
    for t in TRUCK_NETS:
        for tag in ("", "_within"):
            c = f"win{tag}_{t}"
            own, null = tab.loc[t, c], max(tab.loc["arrival", c], tab.loc["size", c])
            print(f"{c}: own world {own:.2f}, worst no-network world {null:.2f} ->",
                  "USABLE" if own >= .8 and null <= .2 else "not usable")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "trucks":
        trucks(a[1], a[2], a[3])
    elif a[0] == "prep":
        prep(a[1], a[2], a[3], a[4])
    elif a[0] == "corridor":
        corridor(a[1], a[2], a[3])
    elif a[0] == "calibrate":
        calibrate(a[1], a[2:])
    elif a[0] == "sim":
        sim(a[1], a[2], a[3], int(a[4]), int(a[5]))
    elif a[0] == "distinct":
        distinct(a[1])
    elif a[0] == "rule":
        rule(a[1])
    elif a[0] == "real":
        real(a[1], a[2], a[3], a[4])
