"""Section 29 test E: where did the wave spread from?

Effective distance (Brockmann and Helbing 2013) on the road network: P(i, j) = pop(j) exp(-T(i, j) / tau) over the
counties j within CUT minutes of i, renormalized; a link's length is 1 - ln P(i, j); D(S, i) is the shortest-path
length from the nearest county in source set S to i (main: tau = 120, CUT = 120).
Sources: B, counties containing a US-Mexico land port of entry; M, the six mail facility counties; H, the 15 NDIC
primary heroin markets (67_spread_inputs.py).
rho(S) = Spearman correlation of D(S, i) with the 2013-on onset year (threshold 10, lower bound; never = 2025), over
counties with at least 10,000 people in 2013.
E1: rho(H) - rho(B) > 0, one-sided, 999 bootstrap draws resampling states. E2: scanning every county as a single
seed, the seed with the highest rho lies in the Northeast or Midwest.
Sensitivities: tau 60 and 240; a 180-minute cut-off; all counties; section 26's onset (with the arrival condition).
the best pair of seeds among the candidate counties (NDIC-named markets, port and mail counties);
effective distance on the commuting and migration networks.
Writes out/spread_E_tests.csv, out/spread_E_seeds.csv and out/spread_E_pairs.csv (no counts).
Usage (repo root):  python -I code/69_effective_distance.py
"""
import itertools
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.sparse.csgraph import dijkstra

R = Path(__file__).resolve().parents[1]
D, MECH = Path(os.environ.get("SPREAD_DIR", R / "data" / "spread")), R / "data" / "mechanism_inputs"
OUT = Path(os.environ.get("SPREAD_OUT", R / "out")); OUT.mkdir(parents=True, exist_ok=True)
ROB = os.environ.get("ONSET_RULE") == "robust"   # section 32a: size-robust onsets (85_onsets.py), counties of 20,000+
FAST = bool(os.environ.get("SPREAD_FAST"))       # simulation checks: the main variant only
Y13, Y10, MINPOP = ("onset13r", "onset10r", 20000) if ROB else ("onset13", "onset10", 10000)
rng = np.random.default_rng(20261028)

c = pd.read_csv(D / "counties.csv"); n = len(c)
T = np.fromfile(D / "T.bin", dtype=np.float32).reshape(n, n).astype(np.float64)
on = pd.read_csv(D / "onset.csv").set_index("fips").loc[c.fips]
pop = c.pop2013.to_numpy(float); st = c.st.to_numpy()
SRC = {k: np.flatnonzero(c[col] == 1) for k, col in (("B", "border"), ("M", "mail"), ("H", "hub"))}

def graph(tau=120, cut=120):
    i, j = np.nonzero((T <= cut) & ~np.eye(n, dtype=bool))
    w = pop[j] * np.exp(-T[i, j] / tau)
    p = w / np.bincount(i, weights=w, minlength=n)[i]
    return sparse.csr_matrix((1 - np.log(p), (i, j)), shape=(n, n))

def flow_graph(df, a, b, s):   # commuting or migration: P = the row-normalized shares
    ix = pd.Series(np.arange(n), index=c.fips)
    d = df[df[a].isin(ix.index) & df[b].isin(ix.index) & (df[a] != df[b]) & (df[s] > 0)]
    i, j = ix[d[a]].to_numpy(), ix[d[b]].to_numpy()
    p = d[s].to_numpy() / np.bincount(i, weights=d[s].to_numpy(), minlength=n)[i]
    return sparse.csr_matrix((1 - np.log(p), (i, j)), shape=(n, n))

def outcome(col, min_pop, G):   # counties with min_pop people and at least one road link within the cut-off
    y = on[col].fillna(2025).to_numpy(float)
    return y, np.flatnonzero((pop >= min_pop) & (np.diff(G.indptr) > 0))

def rho(d, y, k):
    ok = k[np.isfinite(d[k])]
    return stats.spearmanr(d[ok], y[ok]).statistic

def e1(Ds, y, k, draws=999):
    obs = {s: rho(Ds[s], y, k) for s in Ds}
    states = np.unique(st[k]); by = {s: k[st[k] == s] for s in states}
    diff = np.empty(draws)
    for r in range(draws):
        kk = np.concatenate([by[s] for s in rng.choice(states, len(states))])
        diff[r] = rho(Ds["H"], y, kk) - rho(Ds["B"], y, kk)
    return obs, obs["H"] - obs["B"], np.quantile(diff, [0.05, 0.95]), (diff <= 0).mean()

def scan(Dall, y, k):   # Spearman of every seed's distances with onset, over counties k
    ry = stats.rankdata(y[k]); ry = (ry - ry.mean()) / ry.std()
    rx = stats.rankdata(Dall[:, k], axis=1); rx = (rx - rx.mean(1, keepdims=True)) / rx.std(1, keepdims=True)
    return rx @ ry / len(k)

tests, seeds = [], []
def run(variant, G, ycol=Y13, min_pop=MINPOP, Dall=None):
    y, k = outcome(ycol, min_pop, G)
    Ds = {s: dijkstra(G, directed=True, indices=SRC[s], min_only=True) for s in SRC}
    obs, d, ci, p = e1(Ds, y, k)
    for s in SRC:
        tests.append(dict(stat=f"rho({s})", variant=variant, value=obs[s], n=len(k)))
    tests.append(dict(stat="E1 rho(H) - rho(B)", variant=variant, value=d, ci90_lo=ci[0], ci90_hi=ci[1], p_one_sided=p,
                      predicted="+", n=len(k)))
    if Dall is None:
        t0 = time.time(); Dall = dijkstra(G, directed=True); print(f"  all-pairs ({variant}): {time.time() - t0:.0f} s")
    r = scan(Dall, y, k); top = np.argsort(-np.nan_to_num(r, nan=-np.inf))
    for rank, s in enumerate(top[:20], 1):
        seeds.append(dict(variant=variant, rank=rank, fips=c.fips[s], st=st[s], region=c.region[s], rho=r[s]))
    best = top[0]
    tests.append(dict(stat="E2 best single seed in the Northeast or Midwest", variant=variant, value=r[best], n=len(k),
                      seed_fips=c.fips[best], seed_region=c.region[best],
                      holds=c.region[best] in ("Northeast", "Midwest"),
                      top20_northeast_midwest=int(c.region[top[:20]].isin(["Northeast", "Midwest"]).sum())))
    for reg in ("Northeast", "Midwest", "South", "West"):
        m = np.flatnonzero(c.region == reg); b = m[np.nanargmax(r[m])]   # NaN: isolated seeds with no links
        tests.append(dict(stat=f"best seed in the {reg}", variant=variant, value=r[b], seed_fips=c.fips[b], n=len(k)))
    return Dall

G = graph()
print("road links (tau 120, cut-off 120 min):", G.nnz, "| sources:", {s: len(v) for s, v in SRC.items()})
Dmain = run("main", G)
if not FAST:
    if not ROB:   # robust onsets exist only for counties of 20,000+
        run("all_counties", G, min_pop=0, Dall=Dmain)
    run("onset_with_arrival", G, ycol=Y10, Dall=Dmain)
    run("tau60", graph(tau=60)); run("tau240", graph(tau=240)); run("cut180", graph(cut=180))
if FAST:   # simulation checks stop after the main statistics
    pd.DataFrame(tests).to_csv(OUT / "spread_E_tests.csv", index=False); pd.DataFrame(seeds).to_csv(OUT / "spread_E_seeds.csv", index=False)
    raise SystemExit

# the best pair of seeds among the candidates, and whether the road network beats plain geography: the
# best seed and the best pair under effective distance, straight-line distance (county centres) and road travel time
y, k = outcome(Y13, MINPOP, G)
cand = np.flatnonzero((c.named == 1) | (c.border == 1) | (c.mail == 1))
ry = stats.rankdata(y[k])
xy = pd.read_csv(R / "out" / "county_base.csv", usecols=["fips", "cx", "cy"]).set_index("fips").loc[c.fips].to_numpy()
EU = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1))
pairs = []
for metric, M in (("effective distance", Dmain), ("straight line", EU), ("road travel time", T)):
    r = scan(M, y, k); b = int(np.nanargmax(r))
    tests.append(dict(stat=f"best single seed by {metric}", variant="main", value=r[b], seed_fips=c.fips[b], n=len(k)))
    pr = pd.DataFrame([(a, b2, stats.pearsonr(stats.rankdata(np.minimum(M[a, k], M[b2, k])), ry).statistic)
                       for a, b2 in itertools.combinations(cand, 2)], columns=["a", "b", "rho"]).nlargest(10, "rho")
    pairs.append(pr.assign(metric=metric, fips_a=c.fips[pr.a].to_numpy(), region_a=c.region[pr.a].to_numpy(),
                           fips_b=c.fips[pr.b].to_numpy(), region_b=c.region[pr.b].to_numpy()).drop(columns=["a", "b"]))
    top = pairs[-1].iloc[0]
    tests.append(dict(stat=f"best pair of candidate seeds by {metric}", variant="main", value=top.rho,
                      seed_fips=f"{top.fips_a}+{top.fips_b}", n=len(k)))
pairs = pd.concat(pairs)
pairs.to_csv(OUT / "spread_E_pairs.csv", index=False)
for name, G2 in (("commuting", flow_graph(pd.read_csv(MECH / "commute_shares.csv"), "res_fips", "work_fips", "s")),
                 ("migration", flow_graph(pd.read_csv(MECH / "migration_shares.csv"), "dest_fips", "orig_fips", "s"))):
    for s in SRC:   # spread runs from the source to the destination; flows here point from i to its partners
        tests.append(dict(stat=f"{name}: rho({s})", variant="main", n=len(k),
                          value=rho(dijkstra(G2, directed=True, indices=SRC[s], min_only=True), y, k)))

tests = pd.DataFrame(tests); seeds = pd.DataFrame(seeds)
tests.to_csv(OUT / "spread_E_tests.csv", index=False); seeds.to_csv(OUT / "spread_E_seeds.csv", index=False)
pd.set_option("display.width", 220, "display.max_columns", 20, "display.max_rows", 200)
print(tests.round(4).to_string(index=False))
print("\ntop seeds, main:\n", seeds[seeds.variant == "main"].head(10).round(4).to_string(index=False))
print("\nbest pairs:\n", pairs.head(10).round(4).to_string(index=False))
