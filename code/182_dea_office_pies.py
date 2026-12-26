"""H4, cartel territory (section 47), the cartel coding, part 3: each DEA office's cartel shares on Figure 1
of DEA's July 2015 map (DEA-DCT-DIR-065-15): "The pie charts ... show the percentage of cases attributed to specific Mexican cartels in an
individual DEA office area of responsibility" (active OCDETF CPOT cases in FY15). Ramasco's coding reads the same kind of pies from the 2015
NDTA for the counties holding DEA office cities.
  Pies. Pixels within 30 (RGB distance) of a legend colour (Sinaloa, Gulf, Juarez, Los Caballeros Templarios, Beltran-Leyva, CJNG, Los Zetas,
    Las Moicas) are pie faces; slices are joined across their 1-2 px dividers, and a blob of about twice a pie's area is split in two
    (k-means on its pixels). The pies are tilted discs, so only the flat top face is counted (the darker sides and outlines are not legend
    colours), and an affine view of a disc keeps area shares equal to angle shares: a cartel's share is its share of the face's pixels.
  Offices. OFFICES names the office of each pie, read from Figure 1 on an overlay of the detected pies, by the pie's centre in
    the image; four pies are found in two pieces (Pittsburgh, Baltimore, Las Vegas, Las Cruces) and are added back together. Each office is
    placed in its city's county as 158 places towns (Census 2023 Gazetteer place internal point) in the state its division's 2015 page lists;
    New York City's three offices go to New York County, Imperial, San Ysidro and Ventura (the Census's San Buenaventura) to their counties,
    and New Haven to its county before 2022.
Writes OFFICE_OUT, one row per office: office, office_type, state, city, fips, pies, face_px, and share_ for each cartel (summing to 1); and
adds to the county file (COUNTY_FILE, rewritten in place) offices_2015, the offices in the county, and office_share_ for each cartel, the mean
over them (empty where the county holds no office). With H4_OUT, also writes the layout 174 and 175 read: every county of the 48 contiguous
states and DC (Connecticut both before and after 2022), with fips, division, cartel_2015 (the division's dominant cartel), sinaloa_div,
fed_2008, gulf_2008, juarez_2008, tijuana_2008.
Usage (repo root):  python3 -E code/182_dea_office_pies.py FIG1_PNG PLACE_LOOKUP_CSV OFFICE_OUT COUNTY_FILE [H4_OUT]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage
from scipy.cluster.vq import kmeans2

FIG1, LOOKUP, OUT, COUNTY = sys.argv[1:5]
src = {}
exec(open(Path(__file__).with_name("158_doj_panel.py")).read().split("def lookup")[0], src)
norm = src["norm"]
CARTELS = ["sinaloa", "gulf", "juarez", "lct", "blo", "cjng", "zetas", "moicas"]
PIES = np.array([[228, 156, 4], [252, 4, 4], [76, 68, 252], [196, 4, 252], [4, 196, 252], [252, 252, 4], [4, 100, 4], [204, 196, 156]])
# (x, y) of the pie's centre in Figure 1 as pdfimages extracts it (2150 x 1518), office, state, and the place or county it sits in
OFFICES = [
    (270, 59, "Bellingham RO", "WA", "Bellingham"), (260, 113, "Seattle FDO", "WA", "Seattle"), (249, 147, "Tacoma RO", "WA", "Tacoma"),
    (413, 151, "Spokane RO", "WA", "Spokane"), (302, 175, "Yakima RO", "WA", "Yakima"), (221, 205, "Portland DO", "OR", "Portland"),
    (200, 240, "Salem RO", "OR", "Salem"), (1935, 332, "Manchester RO", "NH", "Manchester"), (1187, 359, "Minneapolis St. Paul DO", "MN", "Minneapolis"),
    (1955, 367, "New England FDO", "MA", "Boston"), (1909, 390, "Springfield RO", "MA", "Springfield"), (1686, 402, "Buffalo RO", "NY", "Buffalo"),
    (1508, 406, "Saginaw RO", "MI", "Saginaw"), (1945, 430, "Long Island DO", "NY", "Melville"), (1906, 430, "New Haven DO", "CT", "09009"),
    (1373, 438, "Milwaukee DO", "WI", "Milwaukee"), (1837, 439, "Newark FDO", "NJ", "Newark"), (1544, 450, "Detroit FDO", "MI", "Detroit"),
    (1918, 465, "NY OCDETF SF", "NY", "36061"), (1877, 466, "New York FDO", "NY", "36061"), (1825, 473, "Allentown RO", "PA", "Allentown"),
    (1532, 486, "Toledo RO", "OH", "Toledo"), (1387, 495, "Chicago FDO", "IL", "Chicago"), (1628, 497, "Youngstown RO", "OH", "Youngstown"),
    (1923, 500, "NY Joint TF", "NY", "36061"), (238, 504, "Reno RO", "NV", "Reno"), (1841, 509, "Philadelphia FDO", "PA", "Philadelphia"),
    (530, 509, "Salt Lake City DO", "UT", "Salt Lake City"), (1779, 510, "Harrisburg RO", "PA", "Harrisburg"), (1668, 517, "Pittsburgh DO", "PA", "Pittsburgh"),
    (127, 522, "Oakland RO", "CA", "Oakland"), (1668, 529, "Pittsburgh DO", "PA", "Pittsburgh"), (1883, 531, "Atlantic City RO", "NJ", "Atlantic City"),
    (167, 532, "Sacramento DO", "CA", "Sacramento"), (1843, 543, "Camden RO", "NJ", "Camden"), (122, 557, "San Francisco FDO", "CA", "San Francisco"),
    (1564, 561, "Columbus DO", "OH", "Columbus"), (1828, 572, "Baltimore DO", "MD", "Baltimore"), (1788, 573, "Washington FDO", "DC", "Washington"),
    (1522, 578, "Dayton RO", "OH", "Dayton"), (1828, 584, "Baltimore DO", "MD", "Baltimore"), (1449, 587, "Indianapolis DO", "IN", "Indianapolis"),
    (770, 591, "Denver FDO", "CO", "Denver"), (137, 592, "San Jose RO", "CA", "San Jose"), (205, 629, "Fresno RO", "CA", "Fresno"),
    (773, 632, "Colorado Springs RO", "CO", "Colorado Springs"), (1144, 636, "Kansas City DO", "KS", "Kansas City"),
    (1307, 653, "St. Louis FDO", "MO", "St. Louis"), (1346, 655, "Fairview Heights RO", "IL", "Fairview Heights"),
    (1475, 656, "Louisville DO", "KY", "Louisville"), (1522, 660, "Lexington RO", "KY", "Lexington"), (1835, 660, "Norfolk RO", "VA", "Norfolk"),
    (914, 685, "Garden City RO", "KS", "Garden City"), (375, 696, "Las Vegas DO", "NV", "Las Vegas"), (360, 696, "Las Vegas DO", "NV", "Las Vegas"),
    (1543, 700, "London RO", "KY", "London"), (216, 701, "Bakersfield RO", "CA", "Bakersfield"), (1045, 703, "Wichita RO", "KS", "Wichita"),
    (1337, 712, "Cape Girardeau RO", "MO", "Cape Girardeau"), (1710, 724, "Greensboro RO", "NC", "Greensboro"), (1756, 727, "Raleigh RO", "NC", "Raleigh"),
    (182, 742, "Ventura RO", "CA", "06111"), (262, 746, "Orange RO", "CA", "Santa Ana"), (220, 765, "Los Angeles FDO", "CA", "Los Angeles"),
    (1679, 771, "Charlotte DO", "NC", "Charlotte"), (261, 780, "Riverside RO", "CA", "Riverside"), (685, 801, "Albuquerque DO", "NM", "Albuquerque"),
    (222, 802, "Carlsbad RO", "CA", "Carlsbad"), (1510, 803, "Chattanooga RO", "TN", "Chattanooga"), (1036, 806, "Oklahoma City DO", "OK", "Oklahoma City"),
    (259, 837, "San Diego FDO", "CA", "San Diego"), (316, 842, "Imperial DO", "CA", "06025"), (462, 844, "Phoenix FDO", "AZ", "Phoenix"),
    (1551, 860, "Atlanta FDO", "GA", "Atlanta"), (357, 863, "Yuma RO", "AZ", "Yuma"), (260, 871, "San Ysidro RO", "CA", "06073"),
    (1731, 878, "Charleston DO", "SC", "Charleston"), (1458, 881, "Birmingham RO", "AL", "Birmingham"), (497, 912, "Tucson DO", "AZ", "Tucson"),
    (664, 916, "Las Cruces RO", "NM", "Las Cruces"), (664, 928, "Las Cruces RO", "NM", "Las Cruces"), (1064, 933, "Dallas FDO", "TX", "Dallas"),
    (1024, 936, "Fort Worth RO", "TX", "Fort Worth"), (519, 947, "Sierra Vista RO", "AZ", "Sierra Vista"), (479, 952, "Nogales RO", "AZ", "Nogales"),
    (674, 957, "El Paso FDO", "TX", "El Paso"), (1048, 992, "Waco RO", "TX", "Waco"), (1421, 1020, "Mobile RO", "AL", "Mobile"),
    (780, 1035, "Alpine RO", "TX", "Alpine"), (1295, 1039, "Baton Rouge RO", "LA", "Baton Rouge"), (1381, 1042, "Gulfport RO", "MS", "Gulfport"),
    (1023, 1051, "Austin RO", "TX", "Austin"), (1341, 1059, "New Orleans FDO", "LA", "New Orleans"), (1173, 1061, "Beaumont RO", "TX", "Beaumont"),
    (1120, 1077, "Houston FDO", "TX", "Houston"), (1709, 1086, "Orlando DO", "FL", "Orlando"), (990, 1092, "San Antonio DO", "TX", "San Antonio"),
    (1144, 1112, "Galveston RO", "TX", "Galveston"), (1667, 1120, "Tampa DO", "FL", "Tampa"), (907, 1123, "Eagle Pass RO", "TX", "Eagle Pass"),
    (172, 1161, "Anchorage DO", "AK", "Anchorage"), (1778, 1163, "West Palm Beach DO", "FL", "West Palm Beach"),
    (1035, 1173, "Corpus Christi RO", "TX", "Corpus Christi"), (946, 1182, "Laredo DO", "TX", "Laredo"), (1778, 1208, "Miami FDO", "FL", "Miami"),
    (997, 1245, "McAllen DO", "TX", "McAllen"), (1037, 1259, "Brownsville RO", "TX", "Brownsville")]

im = np.asarray(Image.open(FIG1).convert("RGB")).astype(int)
H, W, _ = im.shape
d = np.sqrt(((im[:, :, None, :] - PIES[None, None]) ** 2).sum(-1))
cls = np.where(d.min(2) < 30, d.argmin(2), -1)
cls[int(700 * W / 1200):, int(930 * W / 1200):] = -1                    # the legend box
face = cls >= 0
lab, n = ndimage.label(ndimage.binary_closing(face, structure=np.ones((3, 3)), iterations=1))
size = ndimage.sum(face, lab, range(1, n + 1))
med = np.median(size[size > 150])
pies = []
for i in np.flatnonzero(size > 150):
    ys, xs = np.nonzero((lab == i + 1) & face)
    groups = [np.arange(len(xs))]
    if size[i] > 1.6 * med:                                              # two pies touching
        _, g = kmeans2(np.c_[xs, ys].astype(float), 2, seed=1, minit="++")
        groups = [np.flatnonzero(g == j) for j in (0, 1)]
    for g in groups:
        pies.append(dict(x=xs[g].mean(), y=ys[g].mean(), px=len(g), **dict(zip(CARTELS, np.bincount(cls[ys[g], xs[g]], minlength=8)))))
P = pd.DataFrame(pies)
O = pd.DataFrame(OFFICES, columns=["ox", "oy", "office", "state", "place"])
dist = np.hypot(P.x.values[:, None] - O.ox.values[None], P.y.values[:, None] - O.oy.values[None])
P["k"], P["dist"] = dist.argmin(1), dist.min(1)
assert P.dist.max() < 15 and P.k.nunique() == len(O), (P.dist.max(), len(set(range(len(O))) - set(P.k)))
P = P.join(O[["office", "state", "place"]], on="k")
g = P.groupby(["office", "state", "place"], sort=False).agg(pies=("px", "size"), face_px=("px", "sum"), **{c: (c, "sum") for c in CARTELS}).reset_index()
for c in CARTELS:
    g[f"share_{c}"] = g[c] / g[CARTELS].sum(1)
g["office_type"] = g.office.str.split().str[-1]

lk = pd.read_csv(LOOKUP, dtype={"fips": str})
lk = lk[lk.kind.isin(["place", "alias", "cousub"])].assign(r=lambda d: d.kind.map({"place": 0, "alias": 1, "cousub": 2}))
where = lk.sort_values("r").drop_duplicates(["state", "key"]).set_index(["state", "key"]).fips
g["fips"] = [p if p.isdigit() else where.get((s, norm(p))) for s, p in zip(g.state, g.place)]
g["city"] = [None if p.isdigit() else p for p in g.place]
assert g.fips.notna().all(), g[g.fips.isna()]
g[["office", "office_type", "state", "city", "fips", "pies", "face_px"] + [f"share_{c}" for c in CARTELS]].to_csv(OUT, index=False, float_format="%.4f")
print(f"{len(P)} pies, {len(g)} offices in {g.fips.nunique()} counties; pies in two pieces: {g[g.pies > 1].office.tolist()}")
print("offices where Sinaloa has the largest share:", int((g[[f"share_{c}" for c in CARTELS]].idxmax(1) == "share_sinaloa").sum()),
      "| mean Sinaloa share:", round(g.share_sinaloa.mean(), 3))
print(g.assign(top=g[[f"share_{c}" for c in CARTELS]].idxmax(1).str.replace("share_", ""))[["office", "fips", "top", "share_sinaloa"]]
      .sort_values("share_sinaloa").head(25).to_string(index=False))

c = pd.read_csv(COUNTY, dtype={"fips": str})
c = c.drop(columns=[x for x in c.columns if x.startswith("office")])
m = g.groupby("fips").agg(offices_2015=("office", "; ".join), **{f"office_share_{x}": (f"share_{x}", "mean") for x in CARTELS}).reset_index()
c = c.merge(m, on="fips", how="left")
c["sinaloa_div"] = c.sinaloa_div.astype("Int64")
c.to_csv(COUNTY, index=False, float_format="%.4f")
print("county file:", COUNTY, "| counties with an office:", int(c.offices_2015.notna().sum()))
if len(sys.argv) > 5:
    h = c[~c.state.isin(["AK", "HI", "PR", "VI", "GU", "AS", "MP"])].rename(columns={"dominant_cartel": "cartel_2015"})
    h = h[["fips", "division", "cartel_2015", "sinaloa_div", "fed_2008", "gulf_2008", "juarez_2008", "tijuana_2008"]].astype({"sinaloa_div": int})
    assert h.notna().all().all() and h.fips.str.len().eq(5).all(), h[h.isna().any(axis=1)]
    h.to_csv(sys.argv[5], index=False)
    print("H4 layout:", sys.argv[5], len(h), "counties;", h.cartel_2015.value_counts().to_dict())
