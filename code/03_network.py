"""Network measures on the FAF4 highway graph. Runs as a SLURM array.

Every task routes shortest-time paths from a chunk of county origins (F3). Task 0
also routes the supply models (F1, F2) and the accessibility measures.

  F1  border-supply through-flow: each county's population is supplied from the
      Mexican-border ports of entry by a destination-constrained gravity model
      (port weight = personal vehicles 2013-15, decay exp(-t/tau)); trips follow
      fastest paths, and a county's score is the supply volume whose path enters it
      on the way to another county.
  F2  hub-mediated through-flow: ports supply wholesale hubs, hubs supply counties
      (both legs gravity-allocated as in F1).
  F3  generic gravity betweenness: trips between every pair of counties with volume
      pop_i * pop_j * exp(-t_ij/tau). Ordinary economic connectivity: the comparison
      against which F1/F2 must show something supply-specific.

Usage: python 03_network.py GRAPH_NPZ OUT_DIR TASK_ID N_TASKS
"""
import sys, os, time
import numpy as np
from numba import njit
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

gpath, out, task, ntask = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
TAU_F3 = np.array([60., 180., 540.])
TAU_SUP = np.array([180., 540.])

g = np.load(gpath, allow_pickle=True)
u, v, w = g['u'], g['v'], g['minutes']
N = len(g['xy'])
# keep the fastest of any parallel edges
key = np.minimum(u, v).astype(np.int64) * N + np.maximum(u, v)
o = np.lexsort((w, key))
first = np.r_[True, key[o][1:] != key[o][:-1]]
eid = o[first]
a, b = u[eid], v[eid]
G = csr_matrix((np.r_[w[eid], w[eid]], (np.r_[a, b], np.r_[b, a])), shape=(N, N))
E = csr_matrix((np.r_[eid, eid] + 1, (np.r_[a, b], np.r_[b, a])), shape=(N, N))  # +1: keep id 0
E.sort_indices(); G.sort_indices()
assert np.array_equal(G.indices, E.indices)

c_fips, c_pop, c_node, c_conn = g['c_fips'], g['c_pop'].astype(float), g['c_node'], g['c_conn']
nc = len(c_fips)
# county index of every node, from the county of its incident edges
fidx = {f: i for i, f in enumerate(c_fips)}
efc = np.array([fidx.get(f, -1) for f in g['fips']])
node_c = np.full(N, -1)
node_c[u] = efc
node_c[v] = efc

@njit(cache=True)
def accumulate(dist, pred, W):
    """Sum destination weights up the shortest-path tree. W: (N, K)."""
    order = np.argsort(-dist)
    acc = W.copy()
    for x in order:
        if np.isinf(dist[x]):
            continue
        p = pred[x]
        if p >= 0:
            acc[p] += acc[x]
    return acc

@njit(cache=True)
def entries(pred, acc, node_c, nc, indptr, indices, edata, eflow, add_edges):
    """Flow entering each county (path crosses into it), and flow on every edge."""
    thr = np.zeros((nc, acc.shape[1]))
    for x in range(pred.shape[0]):
        p = pred[x]
        if p < 0:
            continue
        cx = node_c[x]
        if cx >= 0 and cx != node_c[p]:
            thr[cx] += acc[x]
        if add_edges:
            for k in range(indptr[x], indptr[x + 1]):
                if indices[k] == p:
                    eflow[edata[k] - 1] += acc[x]
                    break
    return thr

def route(src):
    d, p = dijkstra(G, directed=True, indices=src, return_predecessors=True)
    return d, p.astype(np.int64)

def node_weights(dest_w):
    """(nc, K) county weights -> (N, K) node weights."""
    W = np.zeros((N, dest_w.shape[1]))
    np.add.at(W, c_node, dest_w)
    return W

def through(d, p, dest_w, eflow=None):
    acc = accumulate(d, p, node_weights(dest_w))
    thr = entries(p, acc, node_c, nc, E.indptr, E.indices, E.data,
                  eflow if eflow is not None else np.zeros((1, 1)), eflow is not None)
    # a county's own inbound trip also "enters" it: remove it to leave through-traffic
    return np.maximum(thr - dest_w, 0)

def times_to_counties(d, src_conn):
    return src_conn + d[c_node] + c_conn

res = {}
t0 = time.time()

# ---- F3: county-to-county gravity, this task's chunk of origins -------------------
chunk = np.array_split(np.arange(nc), ntask)[task]
f3 = np.zeros((nc, len(TAU_F3)))
ef3 = np.zeros((len(w), len(TAU_F3)))
T = np.zeros((len(chunk), nc), dtype=np.float32)
for r, i in enumerate(chunk):
    d, p = route(c_node[i])
    t = times_to_counties(d, c_conn[i])
    t[i] = 0
    T[r] = t
    dw = c_pop[i] * c_pop[:, None] * np.exp(-t[:, None] / TAU_F3[None, :]) / 1e9
    dw[i] = 0
    thr = through(d, p, dw, ef3)
    thr[i] = 0                      # the origin county is not "passed through"
    f3 += thr
res.update(f3=f3, ef3=ef3, T=T, chunk=chunk)
print(f'task {task}: {len(chunk)} origins in {time.time() - t0:.0f}s', flush=True)

# ---- Task 0: supply models and accessibility -------------------------------------
if task == 0:
    def gravity_alloc(t_sd, w_s, demand, tau):
        """Destination-constrained: demand of each destination split across sources."""
        k = w_s[:, None] * np.exp(-t_sd / tau)
        return demand[None, :] * k / k.sum(axis=0, keepdims=True)

    p_node, p_conn, p_w = g['p_node'], g['p_conn'], g['p_w'].astype(float)
    h_node, h_conn = g['h_node'], g['h_conn']
    routes_p = [route(n) for n in p_node]
    routes_h = [route(n) for n in h_node]
    t_pc = np.array([times_to_counties(d, c) for (d, _), c in zip(routes_p, p_conn)])
    t_hc = np.array([times_to_counties(d, c) for (d, _), c in zip(routes_h, h_conn)])
    t_ph = np.array([c + d[h_node] + h_conn for (d, _), c in zip(routes_p, p_conn)])

    f1 = np.zeros((nc, len(TAU_SUP))); f2 = np.zeros((nc, len(TAU_SUP)))
    ef1 = np.zeros((len(TAU_SUP), len(w), 1)); ef2 = np.zeros((len(TAU_SUP), len(w), 1))
    for k, tau in enumerate(TAU_SUP):
        Tpc = gravity_alloc(t_pc, p_w, c_pop, tau)              # ports -> counties
        Thc = gravity_alloc(t_hc, np.ones(len(h_node)), c_pop, tau)  # hubs -> counties
        hub_in = Thc.sum(axis=1)
        Tph = gravity_alloc(t_ph, p_w, hub_in, tau)              # ports -> hubs
        for s, (d, p) in enumerate(routes_p):
            f1[:, k] += through(d, p, Tpc[s][:, None] / 1e6, ef1[k])[:, 0]
            hub_w = np.zeros((nc, 1))
            hidx = [np.flatnonzero(c_node == hn)[0] for hn in h_node]
            hub_w[hidx, 0] = Tph[s] / 1e6
            f2[:, k] += through(d, p, hub_w, ef2[k])[:, 0]
        for h, (d, p) in enumerate(routes_h):
            f2[:, k] += through(d, p, Thc[h][:, None] / 1e6, ef2[k])[:, 0]

    # accessibility: nearest port, vehicle-weighted port access, nearest hub
    acc_poe = {f'poe_access_{int(tau)}': (p_w[:, None] * np.exp(-t_pc / tau)).sum(0) / p_w.sum()
               for tau in TAU_SUP}
    # nearest interstate node, nearest seaport, tonnage-weighted seaport access
    inter_nodes = np.unique(np.r_[u[g['interstate'] == 1], v[g['interstate'] == 1]])
    d_int = dijkstra(G, directed=True, indices=inter_nodes, min_only=True)
    s_node, s_conn, s_w = g['s_node'], g['s_conn'], g['s_w']
    t_sc = np.array([times_to_counties(route(n)[0], c) for n, c in zip(s_node, s_conn)])
    res.update(f1=f1, f2=f2, ef1=ef1[:, :, 0].T, ef2=ef2[:, :, 0].T,
               tt_poe=t_pc.min(0), tt_hub=t_hc.min(0), tt_interstate=d_int[c_node] + c_conn,
               tt_seaport=t_sc.min(0),
               seaport_access=(s_w[:, None] * np.exp(-t_sc / 180)).sum(0) / s_w.sum(),
               **acc_poe)
    print(f'task 0 supply models done at {time.time() - t0:.0f}s', flush=True)

np.savez_compressed(os.path.join(out, f'net_{task:03d}.npz'), **res)
