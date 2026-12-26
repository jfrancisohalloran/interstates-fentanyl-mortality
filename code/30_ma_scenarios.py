"""Market access on alternative road networks, for the new-link design (S3). SLURM array.

Six networks: the FAF4 base and five edits defined in link_scenarios.json.
  base        FAF4 as compiled
  A_before    base without I-69 Sections 1-3 (to measure their 2012 opening)
  B_after     base + I-69 Section 4
  BC_after    base + Section 4 + Section 5 upgrade (Section 5 is valued given Section 4)
  D_after     base + SR-840 final segment
  E_after     base + I-485 final segment
Each task routes a chunk of county origins on one network and writes market access
MA_i = sum_{j != i} pop_j * exp(-t_ij / tau) for tau = 60, 180, 540 minutes.
Usage: python 30_ma_scenarios.py GRAPH_NPZ SCENARIO_JSON OUT_DIR TASK CHUNKS_PER_NET
"""
import sys, os, json
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

gpath, spath, out, task, nchunk = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
NETS = ['base', 'A_before', 'B_after', 'BC_after', 'D_after', 'E_after']
TAUS = np.array([60., 180., 540.])
net_name, chunk = NETS[task // nchunk], task % nchunk

g = np.load(gpath, allow_pickle=True)
sc = json.load(open(spath))['scenarios']
u, v, w = g['u'].astype(np.int64), g['v'].astype(np.int64), g['minutes'].astype(float).copy()
N = len(g['xy'])
def apply(name, u, v, w):
    s = sc[name]
    for i in s.get('remove', []):
        w[i] = 1e9
    for i, m in s.get('modify', {}).items():
        w[int(i)] = m
    for a, b, m in s.get('add', []):
        u, v, w = np.r_[u, a], np.r_[v, b], np.r_[w, m]
    return u, v, w
edits = {'base': [], 'A_before': ['A_I69_S1-3'], 'B_after': ['B_I69_S4_new'],
         'BC_after': ['B_I69_S4_new', 'C_I69_S5_upgrade'], 'D_after': ['D_SR840_final'], 'E_after': ['E_I485_final']}[net_name]
for e in edits:
    u, v, w = apply(e, u, v, w)
key = np.minimum(u, v) * N + np.maximum(u, v)
o = np.lexsort((w, key)); first = np.r_[True, key[o][1:] != key[o][:-1]]
a, b, ww = u[o][first], v[o][first], w[o][first]
G = csr_matrix((np.r_[ww, ww], (np.r_[a, b], np.r_[b, a])), shape=(N, N))

c_node, c_conn, pop = g['c_node'].copy(), g['c_conn'].astype(float).copy(), g['c_pop'].astype(float)
nc = len(c_node)
# A county whose connection node lost every road (all incident links removed) is
# re-snapped to the nearest node that still has a road, adding the extra access time
# at the connector speed used in 02_build_graph.py (40 km/h, circuity 1.3).
live = ww < 1e8
deg = np.bincount(a[live], minlength=N) + np.bincount(b[live], minlength=N)
stranded = np.flatnonzero(deg[c_node] == 0)
if len(stranded):
    from scipy.spatial import cKDTree
    ok = np.flatnonzero(deg > 0)
    dist, j = cKDTree(g['xy'][ok]).query(g['xy'][c_node[stranded]])
    c_node[stranded] = ok[j]
    c_conn[stranded] += dist / 1000 * 1.3 / 40 * 60
    print(net_name, 're-snapped counties:', g['c_fips'][stranded].tolist(), 'extra minutes:', np.round(dist / 1000 * 1.3 / 40 * 60, 1).tolist())
origins = np.array_split(np.arange(nc), nchunk)[chunk]
d = dijkstra(G, directed=True, indices=c_node[origins])
MA = np.zeros((len(origins), len(TAUS)))
for r, i in enumerate(origins):
    t = c_conn[i] + d[r][c_node] + c_conn
    t[i] = np.inf
    MA[r] = (pop[:, None] * np.exp(-t[:, None] / TAUS[None, :])).sum(0)
os.makedirs(out, exist_ok=True)
np.savez_compressed(os.path.join(out, f'ma_{net_name}_{chunk:03d}.npz'), origins=origins, MA=MA, taus=TAUS)
print(net_name, chunk, len(origins), 'origins done')
