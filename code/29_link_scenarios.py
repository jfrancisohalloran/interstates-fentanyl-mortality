"""Network-change scenarios for the new-link design (section 12, S3).

Rebuilds the FAF4 edge list exactly as 02_build_graph.py does (and checks it against
graph.npz), carrying each edge's route sign, county and location. It then defines the
verified openings as edits to that network. The annual treatment year is the opening
year if a road opened January-June and the next year if it opened July-December.

  A  I-69 Indiana, Sections 1-3, Evansville (I-64) to Crane; opened 19 Nov 2012 -> 2013.
     In FAF4. Before = remove the I-69 links in Gibson, Pike, Daviess, Greene.
  B  I-69 Indiana, Section 4, Crane to Bloomington; opened Dec 2015 -> 2016.
     Not in FAF4. After = add a 27-mile, 70-mph link between the Crane end of Section 3
     and the south end of SR-37 at Bloomington.
  C  I-69 Indiana, Section 5, SR-37 Bloomington to Martinsville upgraded to interstate;
     opened 2018 (month not verified; Dec likely) -> 2019. In FAF4 as SR-37 with partial
     access control. After = full access control at 70 mph.
  D  SR/I-840 Tennessee final segment, US-31 Franklin to SR-46 near Leiper's Fork;
     opened 2 Nov 2012 -> 2013. FAF4 has a gap here (no links between 87.10 W and
     86.94 W), so FAF4 is the "before" network. After = add one 70-mph link across the
     gap, length 1.2 x straight line (alignment not in the data).
  E  I-485 Charlotte final segment, NC-115 to I-85; opened 5 Jun 2015 -> 2015.
     FAF4 has the matching gap (80.827 W to 80.733 W). After = add a 5.7-mile
     (9.2 km), 70-mph link across it.
Excluded: I-49 North (LA/AR, dates not verified), I-69 Section 6 (late 2024, no post
year), I-269 (MS/TN; mostly opened after the FAF4 network was compiled).
Placebos (signs only): I-840 redesignation, Aug 2016 -> 2017; I-41 Wisconsin, 7 Apr 2015 -> 2015.
Usage: python3 29_link_scenarios.py DATA_DIR OUT_DIR
"""
import sys, os, json
import numpy as np, pandas as pd, pyogrio

D, O = sys.argv[1:3]
FCLASS_MPH = {1: 65, 2: 60, 3: 55, 4: 45, 5: 40, 6: 35, 7: 30}
net = pyogrio.read_dataframe(os.path.join(D, 'faf4', 'FAF4.shp'))
net = net[(net.STFIPS.between(1, 56)) & ~net.STFIPS.isin([2, 15]) & (net.STATUS == 1)].to_crs(5070)
mph = net.SPD_LIMIT.where(net.SPD_LIMIT > 0, net.FCLASS.map(FCLASS_MPH)).fillna(35)
mph = np.where(net.ACCESS == 1, mph, 0.9 * mph)
minutes = (net.KM / (mph * 1.609344) * 60).values
geom = net.geometry.line_merge() if hasattr(net.geometry, 'line_merge') else net.geometry
def ends(g):
    if g.geom_type == 'MultiLineString':
        parts = list(g.geoms); return parts[0].coords[0], parts[-1].coords[-1]
    return g.coords[0], g.coords[-1]
e = np.array([ends(g) for g in geom], dtype=float)
pts = np.round(e.reshape(-1, 2))
uniq, inv = np.unique(pts, axis=0, return_inverse=True)
inv = inv.ravel(); u, v = inv[0::2], inv[1::2]; keep = u != v

g = np.load(os.path.join(O, 'graph.npz'), allow_pickle=True)
assert np.array_equal(g['u'], u[keep]) and np.array_equal(g['v'], v[keep]) and np.allclose(g['minutes'], minutes[keep])
attr = net.loc[keep, ['SIGN1', 'STFIPS', 'CTFIPS', 'KM', 'ACCESS']].reset_index(drop=True)
mid = net.geometry[keep].to_crs(4326).centroid
attr['lon'], attr['lat'] = mid.x.values, mid.y.values
attr['sign'] = attr.SIGN1.fillna('').str.replace(' ', '')
xy = g['xy']

def sel(q):
    idx = np.flatnonzero(q(attr).values)
    return idx, float(attr.KM.values[idx].sum())

sc = {}
idx, km = sel(lambda a: (a.STFIPS == 18) & (a.sign == 'I69') & a.CTFIPS.isin([51, 125, 27, 55]) & (a.lat < 38.93))
sc['A_I69_S1-3'] = dict(year=2013, base_is='after', remove=idx.tolist(), km=km)
idx, km = sel(lambda a: (a.STFIPS == 18) & (a.sign == 'S37') & a.CTFIPS.isin([105, 109]) & a.lat.between(39.10, 39.43))
up = (g['km'][idx] / (70 * 1.609344) * 60).tolist()
sc['C_I69_S5_upgrade'] = dict(year=2019, base_is='before', modify=dict(zip(idx.tolist(), up)), km=km)
def end_node(row_idx, side):
    cand = [g['u'][row_idx], g['v'][row_idx]]
    return int(max(cand, key=lambda n: xy[n][0]) if side == 'east' else min(cand, key=lambda n: xy[n][0]))
def one(q):
    hit = attr.index[q(attr)]
    assert len(hit) == 1, (len(hit), q)
    return hit[0]
MIN70 = lambda km: km / (70 * 1.609344) * 60
w840 = one(lambda a: (a.STFIPS == 47) & a.sign.str.contains('840') & (a.CTFIPS == 187) & a.lon.between(-87.19, -87.10) & (a.KM > 10))
e840 = one(lambda a: (a.STFIPS == 47) & a.sign.str.contains('840') & (a.CTFIPS == 187) & a.lon.between(-86.94, -86.89) & (a.KM > 5))
a840, b840 = end_node(w840, 'east'), end_node(e840, 'west')
st840 = float(np.hypot(*(xy[a840] - xy[b840])) / 1000)
sc['D_SR840_final'] = dict(year=2013, base_is='before', add=[[a840, b840, MIN70(1.2 * st840)]], km=1.2 * st840, straight_line_km=st840)
w485 = one(lambda a: (a.STFIPS == 37) & (a.sign == 'I485') & a.lon.between(-80.838, -80.827) & (a.lat > 35.36))
e485 = one(lambda a: (a.STFIPS == 37) & (a.sign == 'I485') & a.lon.between(-80.7335, -80.730) & (a.lat > 35.34))
a485, b485 = end_node(w485, 'east'), end_node(e485, 'west')
st485 = float(np.hypot(*(xy[a485] - xy[b485])) / 1000)
sc['E_I485_final'] = dict(year=2015, base_is='before', add=[[a485, b485, MIN70(9.2)]], km=9.2, straight_line_km=st485)

# B: add Section 4 between the north end of Section 3 and the south end of SR-37
s3 = attr[(attr.STFIPS == 18) & (attr.sign == 'I69') & (attr.CTFIPS == 55)]
s37 = attr[(attr.STFIPS == 18) & (attr.sign == 'S37') & (attr.CTFIPS == 105) & (attr.lat >= 39.09)]
end3 = s3.index[s3.lat.argmax()]; end37 = s37.index[s37.lat.argmin()]   # SR-37 at south Bloomington (~39.10 N)
cand3 = [g['u'][end3], g['v'][end3]]; cand37 = [g['u'][end37], g['v'][end37]]
n3 = max(cand3, key=lambda n: xy[n][1]); n37 = min(cand37, key=lambda n: xy[n][1])
km_b = 27 * 1.609344
sc['B_I69_S4_new'] = dict(year=2016, base_is='before', add=[[int(n3), int(n37), km_b / (70 * 1.609344) * 60]],
                          km=km_b, straight_line_km=float(np.hypot(*(xy[n3] - xy[n37])) / 1000))

placebo = {'I840_redesignation': dict(year=2017, fips=[47043, 47187, 47149, 47189]),
           'I41_redesignation': dict(year=2015, fips=[55009, 55027, 55039, 55079, 55087, 55131, 55133, 55139, 55101, 55059])}
for k, s in sc.items():
    print(k, 'treatment year', s['year'], '| edges', len(s.get('remove', s.get('modify', s.get('add', [])))),
          '| km %.1f' % s['km'], '| straight %.1f km' % s['straight_line_km'] if 'straight_line_km' in s else '')
json.dump(dict(scenarios=sc, placebo=placebo), open(os.path.join(O, 'link_scenarios.json'), 'w'))
