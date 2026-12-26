"""Rail versions of the network measures, to test the displacement argument (traffickers
moving from interstates to rail).

  F1R  rail border-supply through-flow: supply enters at the Mexican-border rail ports
       (weight = trains 2013-15) and moves on active track (FRA NARN: main, industrial,
       siding, yard, other) by shortest rail distance to every county's population
       (gravity allocation, decay exp(-km/tau)). Score = flow entering a county on the way
       to another county, as in the road F1.
  AMR  Amtrak courier flow: the same, on Amtrak track only, from the Amtrak stations
       nearest the main border metros (El Paso, Tucson, San Antonio, Los Angeles).
  Densities (km per 100 km2): active track, Amtrak track, freight-only active track, and
  inactive track (abandoned, out of service, rail-banked) as the placebo.
Needs numba. Usage: python 13_rail_network.py RAIL_CSV COUNTY_BASE_CSV
       CENPOP_TXT PORTS_CSV RAILVOL_CSV OUT_CSV
"""
import sys
import numpy as np, pandas as pd
from numba import njit
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from pyproj import Transformer

rail_csv, base_csv, cenpop, ports_csv, vol_csv, out = sys.argv[1:7]
TAUS = (800., 2400.)                     # km; ~ the road model's 9 h decay at freight speed
ACTIVE = {'M', 'I', 'S', 'Y', 'O'}
INACTIVE = {'A', 'X', 'R'}
CIRCUITY = 1.3

r = pd.read_csv(rail_csv)
r['fips'] = pd.to_numeric(r.STCNTYFIPS, errors='coerce')
r.loc[r.fips == 46102, 'fips'] = 46113
base = pd.read_csv(base_csv, index_col='fips')
c_fips = base.index.values
nc = len(c_fips)
fidx = {f: i for i, f in enumerate(c_fips)}

# ---- densities -------------------------------------------------------------------------
amtrak = r.PASSNGR.isin(['A', 'B'])
act = r.NET.isin(ACTIVE)
dens = pd.DataFrame(index=base.index)
for name, m in {'rail_active_km': act, 'rail_amtrak_km': act & amtrak,
                'rail_freight_only_km': act & ~r.PASSNGR.notna(),
                'rail_inactive_km': r.NET.isin(INACTIVE)}.items():
    dens[name] = r[m].groupby('fips').KM.sum().reindex(base.index).fillna(0)
for c in list(dens):
    dens[c.replace('_km', '_density')] = dens[c] / base.area_km2 * 100

# ---- graph -----------------------------------------------------------------------------
to5070 = Transformer.from_crs(4326, 5070, always_xy=True)
def build(mask):
    e = r[mask]
    nodes = pd.concat([e[['FRFRANODE', 'x0', 'y0']].set_axis(['n', 'x', 'y'], axis=1),
                       e[['TOFRANODE', 'x1', 'y1']].set_axis(['n', 'x', 'y'], axis=1)]).groupby('n').first()
    ids = {n: i for i, n in enumerate(nodes.index)}
    u = e.FRFRANODE.map(ids).values; v = e.TOFRANODE.map(ids).values
    N = len(ids)
    # parallel arcs (double track mapped twice): keep the shortest
    k = pd.DataFrame({'a': np.minimum(u, v), 'b': np.maximum(u, v), 'w': e.KM.values}).groupby(['a', 'b']).w.min()
    a, b, w = k.index.get_level_values(0).values, k.index.get_level_values(1).values, k.values
    G = csr_matrix((np.r_[w, w], (np.r_[a, b], np.r_[b, a])), shape=(N, N))
    node_c = np.full(N, -1)
    ec = e.fips.map(fidx).fillna(-1).astype(int).values
    node_c[u] = ec; node_c[v] = ec
    return G, nodes[['x', 'y']].values, node_c

@njit(cache=True)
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

@njit(cache=True)
def entries(pred, acc, node_c, nc):
    thr = np.zeros(nc)
    for x in range(pred.shape[0]):
        p = pred[x]
        if p >= 0 and node_c[x] >= 0 and node_c[x] != node_c[p]:
            thr[node_c[x]] += acc[x]
    return thr

cp = pd.read_csv(cenpop, encoding='latin-1')
cp['fips'] = cp.STATEFP * 1000 + cp.COUNTYFP
cp = cp.set_index('fips').loc[c_fips]
cxy = np.c_[to5070.transform(cp.LONGITUDE.values, cp.LATITUDE.values)]
pop = cp.POPULATION.values.astype(float)

def flows(G, xy, node_c, src_xy, src_w, label):
    # keep the component that holds most sources
    from scipy.sparse.csgraph import connected_components
    _, lab = connected_components(G, directed=False)
    tree_all = cKDTree(xy)
    big = np.bincount(lab[tree_all.query(src_xy)[1]]).argmax()
    keep = np.flatnonzero(lab == big)
    tree = cKDTree(xy[keep])
    dc, ic = tree.query(cxy); c_node = keep[ic]; c_conn = dc / 1000 * CIRCUITY
    ds, is_ = tree.query(src_xy); s_node = keep[is_]; s_conn = ds / 1000 * CIRCUITY
    routes = [dijkstra(G, directed=True, indices=n, return_predecessors=True) for n in s_node]
    t = np.array([sc + d[c_node] + c_conn for (d, _), sc in zip(routes, s_conn)])
    res = {}
    for tau in TAUS:
        k = src_w[:, None] * np.exp(-t / tau)
        T = pop[None, :] * k / k.sum(0, keepdims=True)
        thr = np.zeros(nc)
        for s, (d, p) in enumerate(routes):
            W = np.zeros(len(xy)); np.add.at(W, c_node, T[s] / 1e6)
            acc = accumulate(d, p.astype(np.int64), W)
            thr += np.maximum(entries(p.astype(np.int64), acc, node_c, nc) - T[s] / 1e6, 0)
        res[f'{label}_flow_{int(tau)}'] = thr
    res[f'{label}_km_to_source'] = t.min(0)
    print(f'{label}: {len(keep):,} nodes in main component; median km to source {np.median(t.min(0)):.0f}', flush=True)
    return res

# rail ports of entry, weighted by trains
ports = pd.read_csv(ports_csv).drop_duplicates('port_code').set_index('port_code')
vol = pd.read_csv(vol_csv)
tr = vol[vol.measure == 'Trains'].set_index('port_code').total
tr = tr[tr > 0]
pxy = np.c_[to5070.transform(ports.loc[tr.index, 'longitude'].values, ports.loc[tr.index, 'latitude'].values)]
G, xy, node_c = build(act)
res = flows(G, xy, node_c, pxy, tr.values.astype(float), 'f1r')

# Amtrak courier flow from the border metros' stations
metros = {'El Paso': (-106.49, 31.76), 'Tucson': (-110.97, 32.22),
          'San Antonio': (-98.49, 29.42), 'Los Angeles': (-118.24, 34.05)}
mxy = np.c_[to5070.transform(*np.array(list(metros.values())).T)]
Ga, xya, node_ca = build(act & amtrak)
res.update(flows(Ga, xya, node_ca, mxy, np.ones(len(metros)), 'amr'))

pd.concat([dens, pd.DataFrame(res, index=base.index)], axis=1).to_csv(out)
print(dens.describe().T.round(2).to_string())
