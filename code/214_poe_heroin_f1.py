"""The border-supply measure F1 with ports of entry weighted by heroin seized.
Reads NDIC's Southwest Border seizure supplement (Table 17, heroin by port of entry, kg, January 2006 to March 2010, text from
pdftotext -layout), checks each year's rows against the table's own totals, and recomputes 03_network.py's F1 on the same graph
twice: with the paper's weights (personal vehicles 2013-15, to confirm the routine reproduces out/county_analysis.csv) and with
heroin kilograms. Writes fips, f1 (z of log1p, tau 540) under both weights.
Usage: python3.14 poe_heroin_f1.py NDIC_TXT GRAPH_NPZ COUNTY_ANALYSIS_CSV OUT_CSV"""
import re
import sys
import numpy as np
import pandas as pd
from numba import njit
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

txt, gpath, capath, outp = sys.argv[1:5]

# ---- heroin by port of entry ------------------------------------------------------
L = open(txt, encoding="utf-8").read().split("\n")
a = min(i for i, x in enumerate(L) if "Table 17." in x)
b = min(i for i, x in enumerate(L) if "Table 18." in x)
num = r"-?[\d,]+\.\d\d"
rows, year, tot = [], None, {}
for x in L[a:b]:
    s = x.strip()
    if re.fullmatch(r"20(06|07|08|09|10)", s):
        year = int(s); continue
    m = re.match(r"([A-Z][A-Za-z ]+?)\s{2,}([A-Z][A-Za-z ]+?)\s{2,}((?:" + num + r"\s*)+)$", s)
    if m and year:
        v = [float(t.replace(",", "")) for t in re.findall(num, m.group(3))]
        assert abs(sum(v[:-1]) - v[-1]) < 0.06, (year, s)
        rows.append((year, m.group(1).strip(), v[-1])); continue
    m = re.match(r"SW Border Totals\s+((?:" + num + r"\s*)+)$", s)
    if m and year:
        tot[year] = float(re.findall(num, m.group(1))[-1].replace(",", ""))
h = pd.DataFrame(rows, columns=["year", "poe", "kg"])
print(h.groupby("year").agg(ports=("poe", "nunique"), kg=("kg", "sum")).assign(table_total=pd.Series(tot)).round(2))
for y, t in tot.items():
    assert abs(h[h.year == y].kg.sum() - t) < 0.6, (y, t)
assert sorted(tot) == [2006, 2007, 2008, 2009, 2010] and (h.groupby("year").poe.nunique() == 25).all()
kg = h.groupby("poe").kg.sum()
kg = kg.rename(index={"Fabens": "Tornillo"})   # the Tornillo crossing replaced Fabens's

# ---- the graph, as in 03_network.py ------------------------------------------------
g = np.load(gpath, allow_pickle=True)
u, v, w = g["u"], g["v"], g["minutes"]
N = len(g["xy"])
key = np.minimum(u, v).astype(np.int64) * N + np.maximum(u, v)
o = np.lexsort((w, key))
eid = o[np.r_[True, key[o][1:] != key[o][:-1]]]
A, B = u[eid], v[eid]
G = csr_matrix((np.r_[w[eid], w[eid]], (np.r_[A, B], np.r_[B, A])), shape=(N, N))
c_fips, c_pop, c_node, c_conn = g["c_fips"], g["c_pop"].astype(float), g["c_node"], g["c_conn"]
nc = len(c_fips)
fidx = {f: i for i, f in enumerate(c_fips)}
efc = np.array([fidx.get(f, -1) for f in g["fips"]])
node_c = np.full(N, -1); node_c[u] = efc; node_c[v] = efc


@njit(cache=False)
def accumulate(dist, pred, W):
    order = np.argsort(-dist)
    acc = W.copy()
    for x in order:
        if np.isinf(dist[x]):
            continue
        p = pred[x]
        if p >= 0:
            acc[p] += acc[x]
    return acc


@njit(cache=False)
def entries(pred, acc, node_c, nc):
    thr = np.zeros((nc, acc.shape[1]))
    for x in range(pred.shape[0]):
        p = pred[x]
        if p < 0:
            continue
        cx = node_c[x]
        if cx >= 0 and cx != node_c[p]:
            thr[cx] += acc[x]
    return thr


def through(d, p, dest_w):
    W = np.zeros((N, dest_w.shape[1])); np.add.at(W, c_node, dest_w)
    return np.maximum(entries(p, accumulate(d, p, W), node_c, nc) - dest_w, 0)


p_node, p_conn, p_name = g["p_node"], g["p_conn"], [str(x) for x in g["p_name"]]
w_veh = g["p_w"].astype(float)
assert set(p_name) == set(kg.index), set(p_name) ^ set(kg.index)
w_her = kg.reindex(p_name).values
pw = pd.DataFrame(dict(port=p_name, vehicles_share=w_veh / w_veh.sum(), heroin_kg=w_her, heroin_share=w_her / w_her.sum()))
print(pw.sort_values("heroin_share", ascending=False).round(3).to_string(index=False))
print("correlation of the two port weights:", round(np.corrcoef(w_veh, w_her)[0, 1], 2))

TAU = 540.0
routes = [dijkstra(G, directed=True, indices=n, return_predecessors=True) for n in p_node]
t_pc = np.array([c + d[c_node] + c_conn for (d, _), c in zip(routes, p_conn)])
f1 = np.zeros((nc, 2))
alloc = []
for ws in (w_veh, w_her):
    k = ws[:, None] * np.exp(-t_pc / TAU)
    alloc.append(c_pop[None, :] * k / k.sum(axis=0, keepdims=True))
for s, (d, p) in enumerate(routes):
    f1 += through(d, p.astype(np.int64), np.c_[alloc[0][s], alloc[1][s]] / 1e6)
z = lambda x: (x - x.mean()) / x.std()
out = pd.DataFrame(dict(fips=c_fips, f1_vehicles=np.log1p(f1[:, 0]), f1_heroin=np.log1p(f1[:, 1])))
ca = pd.read_csv(capath, usecols=["fips", "f1_border_flow", "interstate_density_log"])
out["fips"] = out.fips.astype(int); ca["fips"] = ca.fips.astype(int)
m = out.merge(ca, on="fips")
for c in ("f1_vehicles", "f1_heroin"):
    m[c + "_z"] = z(m[c])
print("counties:", len(out), "matched to the paper's file:", len(m))
print("recomputed with vehicles against the paper's f1_border_flow, r =", round(m.f1_vehicles_z.corr(m.f1_border_flow), 5),
      " largest gap:", round((m.f1_vehicles_z - m.f1_border_flow).abs().max(), 4))
print("heroin-weighted against vehicle-weighted, r =", round(m.f1_heroin_z.corr(m.f1_vehicles_z), 4),
      " Spearman:", round(m.f1_heroin_z.corr(m.f1_vehicles_z, method="spearman"), 4))
print("each against interstate density (log): vehicles", round(m.f1_vehicles_z.corr(m.interstate_density_log), 3),
      " heroin", round(m.f1_heroin_z.corr(m.interstate_density_log), 3))
m[["fips", "f1_vehicles_z", "f1_heroin_z"]].to_csv(outp, index=False)
print("written", outp)
