"""Build a routable highway graph from the FAF4 network (2012 base year) and the
origin/destination node sets used by the network measures.

Graph: one node per link endpoint (snapped to 1 m in EPSG:5070), undirected edges
weighted by free-flow minutes = km / speed. Speed is the posted limit, or a
functional-class default where it is missing; non-access-controlled roads run at
90% of the limit to stand in for signals and turns.

Outputs (OUT_DIR/graph.npz): edge arrays, node coordinates, and node ids for
county population centres, Mexican-border ports of entry, distribution hubs and
principal seaports, with access ("connector") minutes for each.
Usage: python3 02_build_graph.py DATA_DIR OUT_DIR
"""
import sys, os, json
import numpy as np, pandas as pd, geopandas as gpd, pyogrio
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix

D, O = sys.argv[1], sys.argv[2]
FCLASS_MPH = {1: 65, 2: 60, 3: 55, 4: 45, 5: 40, 6: 35, 7: 30}
CONNECTOR_KMH, CIRCUITY = 40.0, 1.3

net = pyogrio.read_dataframe(os.path.join(D, 'faf4', 'FAF4.shp'))
asg = pyogrio.read_dataframe(os.path.join(D, 'faf4', 'assign', 'Assignment Result', 'FAF4DATA_V43.DBF'),
                             read_geometry=False, columns=['FAF4_ID', 'AADT12', 'AADTT12', 'TVMT12'])
net = net.merge(asg, on='FAF4_ID', how='left')
net = net[(net.STFIPS.between(1, 56)) & ~net.STFIPS.isin([2, 15]) & (net.STATUS == 1)].to_crs(5070)

mph = net.SPD_LIMIT.where(net.SPD_LIMIT > 0, net.FCLASS.map(FCLASS_MPH)).fillna(35)
mph = np.where(net.ACCESS == 1, mph, 0.9 * mph)
net['minutes'] = net.KM / (mph * 1.609344) * 60
net['interstate'] = (net.SIGNT1 == 'I').astype(np.int8)
net['fips'] = net.STFIPS * 1000 + net.CTFIPS

geom = net.geometry.line_merge() if hasattr(net.geometry, 'line_merge') else net.geometry
def ends(g):
    if g.geom_type == 'MultiLineString':
        parts = list(g.geoms)
        return parts[0].coords[0], parts[-1].coords[-1]
    return g.coords[0], g.coords[-1]
e = np.array([ends(g) for g in geom], dtype=float)          # (E, 2, 2)
pts = np.round(e.reshape(-1, 2))
uniq, inv = np.unique(pts, axis=0, return_inverse=True)
inv = inv.ravel()
u, v = inv[0::2], inv[1::2]
keep = u != v
n_nodes = len(uniq)

A = coo_matrix((np.ones(keep.sum()), (u[keep], v[keep])), shape=(n_nodes, n_nodes))
ncomp, lab = connected_components(A, directed=False)
big = np.bincount(lab).argmax()
print(f'nodes {n_nodes:,}  edges {keep.sum():,}  components {ncomp}  '
      f'largest holds {np.mean(lab == big):.1%} of nodes')
on_big = lab == big
tree = cKDTree(uniq[on_big])
big_ids = np.flatnonzero(on_big)

def snap(xy):
    d, i = tree.query(xy)
    return big_ids[i], d / 1000 * CIRCUITY / CONNECTOR_KMH * 60

to5070 = lambda lon, lat: np.c_[gpd.GeoSeries(gpd.points_from_xy(lon, lat), crs=4326).to_crs(5070).get_coordinates().values]

# county population centres (2010 mean centre of population)
cp = pd.read_csv(os.path.join(D, 'cenpop2010.txt'), dtype={'STATEFP': str, 'COUNTYFP': str}, encoding='latin-1')
cp['fips'] = (cp.STATEFP + cp.COUNTYFP).astype(int)
cp.loc[cp.fips == 46102, 'fips'] = 46113
base = pd.read_csv(os.path.join(O, 'county_base.csv'), index_col='fips')
cp = cp.set_index('fips').loc[base.index]
c_node, c_conn = snap(to5070(cp.LONGITUDE.values, cp.LATITUDE.values))

# Mexican-border land ports, weighted by personal vehicles 2013-15
ports = pd.read_csv(os.path.join(D, 'bts_ports.csv'))
ports = ports[ports.border == 'US-Mexico Border'].drop_duplicates('port_code')
vol = pd.read_csv(os.path.join(D, 'bts_mex_vol.csv'))
pv = vol[vol.measure == 'Personal Vehicles'].set_index('port_code').total
ports['pv'] = ports.port_code.map(pv).fillna(0)
ports = ports[ports.pv > 0]
p_node, p_conn = snap(to5070(ports.longitude.values, ports.latitude.values))

# Wholesale distribution hubs: county of the principal city. ASSUMPTION to verify
# against the DEA National Drug Threat Assessment (2015) hub list.
HUBS = {'Atlanta': 13121, 'Chicago': 17031, 'Dallas': 48113, 'Houston': 48201,
        'Los Angeles': 6037, 'Phoenix': 4013, 'El Paso': 48141, 'Denver': 8031,
        'New York': 36061, 'Philadelphia': 42101}
h_idx = [base.index.get_loc(f) for f in HUBS.values()]
h_node, h_conn = c_node[h_idx], c_conn[h_idx]

# principal seaports (USACE), coastal and Great Lakes, weighted by foreign tonnage
pp = gpd.read_file(os.path.join(D, 'principal_ports.geojson')).to_crs(5070)
pp = pp[pp.TYPE.isin(['Coastal', 'Great Lakes'])]
pc = pp.geometry.representative_point().get_coordinates().values
s_node, s_conn = snap(pc)

np.savez_compressed(
    os.path.join(O, 'graph.npz'),
    u=u[keep], v=v[keep], minutes=net.minutes.values[keep], km=net.KM.values[keep],
    interstate=net.interstate.values[keep], fips=net.fips.values[keep],
    aadt=net.AADT12.values[keep], aadtt=net.AADTT12.values[keep], tvmt=net.TVMT12.values[keep],
    xy=uniq, on_big=on_big,
    c_fips=base.index.values, c_pop=cp.POPULATION.values, c_node=c_node, c_conn=c_conn,
    p_node=p_node, p_conn=p_conn, p_w=ports.pv.values, p_name=ports.port_name.values,
    h_node=h_node, h_conn=h_conn, h_name=np.array(list(HUBS)),
    s_node=s_node, s_conn=s_conn, s_w=pp.FOREIGN_.values.astype(float), s_name=pp.PORTNAME.values,
)
print(f'counties {len(c_node)}  median connector {np.median(c_conn):.1f} min  '
      f'ports {len(p_node)}  hubs {len(h_node)}  seaports {len(s_node)}')
print('interstate km', net.KM[net.interstate == 1].sum().round())
