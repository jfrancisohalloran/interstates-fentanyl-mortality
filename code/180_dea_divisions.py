"""H4, cartel territory (section 47), the cartel coding, part 1: every county's DEA field division in 2015 and the division's
dominant Mexican cartel on DEA's July 2015 map, "United States: Areas of Influence of Major Mexican Transnational Criminal
Organizations" (DEA-DCT-DIR-065-15), Figure 2. Divisions. DEA's 21 domestic field divisions as its website listed them in
May-September 2015 (the Internet Archive's captures of each division's contact page): each division's offices by state, plus
the state of its headquarters. A state belongs to the division whose page lists it. Three states are split: California (Los
Angeles, San Diego, San Francisco), Texas (Dallas, El Paso, Houston) and Illinois (Chicago, St. Louis). Each of those
divisions' maps ("Division Map", same captures) lists the counties it serves. The lists are read by OCR (tesseract 5.5.2; the
text is kept beside each map), matched to Census county names, with the corrections printed, and checked to cover each split
state exactly once. Dominant cartel. Figure 2 shades each domestic division by its dominant cartel (Sinaloa, Gulf or Juarez),
darker where population is denser. The map is a raster image, so, as in 46, its lower-48 land is fitted to Census county
boundaries in USA Contiguous Albers (scale, aspect, offset; the fit's IoU is printed), and each county's shade is read by hue
in a small window at its pole of inaccessibility, skipping water, gray land, white, pies and labels. A division's dominant
cartel is the majority of its counties' readings; each county's own reading is kept as a check (map_class, map_agree = share
of the window's readable pixels in that class, map_px).
Writes one row per county (2023 Census counties, plus Connecticut's eight counties before 2022): fips, state, county, division, division_rule,
dominant_cartel, sinaloa_div (1 if the division's dominant cartel is Sinaloa), map_class, map_agree, map_px. Alaska and Hawaii are outside the
fit; Hawaii is unshaded on the map, so it and the Caribbean division have no dominant cartel.
Usage (repo root):  python3 -E code/180_dea_divisions.py DIV_DIR FIG2_PNG GEO_DIR OUT_CSV
  DIV_DIR: the DEA's 2015 division pages and maps (pages/, maps/); FIG2_PNG: Figure 2 as pdfimages extracts it (pdfimages -png -f 3 -l 3
  dir06515.pdf fig gives fig-000.png); GEO_DIR: the Census Bureau's 2023 Gazetteer and county boundary files.
"""
import difflib
import glob
import html
import re
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from PIL import Image
from rasterio import features
from rasterio.transform import Affine
from scipy import ndimage, optimize
from shapely import affinity
from shapely.ops import polylabel

DIV_DIR, FIG2, GEO, OUT = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), sys.argv[4]
src = {}
exec(open(Path(__file__).with_name("158_doj_panel.py")).read().split("def lookup")[0], src)   # 158's name normaliser and state codes
norm, ABBR = src["norm"], {**src["ABBR"], "U.S. Virgin Islands": "VI", "Guam": "GU", "Missippippi": "MS"}   # the New Orleans page's spelling
DIV = {"atl": "Atlanta", "bos": "New England", "car": "Caribbean", "chi": "Chicago", "dal": "Dallas", "den": "Denver", "det": "Detroit",
       "elp": "El Paso", "hou": "Houston", "la": "Los Angeles", "mia": "Miami", "nj": "New Jersey", "no": "New Orleans", "nyc": "New York",
       "phi": "Philadelphia", "phx": "Phoenix", "sd": "San Diego", "sea": "Seattle", "sf": "San Francisco", "stl": "St. Louis", "wdo": "Washington"}
SPLIT = {"CA": ["la", "sd", "sf"], "TX": ["dal", "elp", "hou"], "IL": ["chi", "stl"]}
# the maps' spellings (or the OCR's) that difflib can't settle, by state
FIX = {"CA": {"Tehama Trinity": "Tehama|Trinity"},                                    # a comma the OCR dropped
       "TX": {"Brisco": "Briscoe", "Dallham": "Dallam", "Atacosa": "Atascosa", "Buret": "Burnet", "Hardon": "Hardin", "Harns": "Harris",
              "Linestone": "Limestone", "McCullough": "McCulloch", "McLenna": "McLennan", "Kennedy": "Kenedy"},
       "IL": {"lroquois": "Iroquois"}}

# 1. states by division, from the contact pages
st_div = {}
for f in sorted(glob.glob(str(DIV_DIR / "pages" / "*_contact.html"))):
    d = Path(f).name.split("_")[0]
    if d not in DIV:
        continue
    t = re.sub(r"<script.*?</script>|<style.*?</style>", " ", open(f, encoding="utf-8", errors="replace").read(), flags=re.S)
    txt = re.sub(r"(\|\s*)+", "| ", re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " | ", t))))
    seg = txt.split("CONTACTS")[1].split("Division Home")[0]
    states = {m for m in re.findall(r",\s*([A-Z]{2})\s+\d{5}", seg)}                  # the headquarters' address
    toks = [s.strip() for s in seg.split("|") if s.strip()]
    for k, s in enumerate(toks[:-1]):                                                 # a state is a heading not followed by a phone number
        if not toks[k + 1].lstrip("- ").startswith("(") and s in ABBR:
            states.add(ABBR[s])
    for s in states:
        st_div.setdefault(s, set()).add(d)
split_found = {s: sorted(v) for s, v in st_div.items() if len(v) > 1}
assert split_found == {s: sorted(v) for s, v in SPLIT.items()}, split_found
print("states by division:", {DIV[d]: sorted(s for s, v in st_div.items() if d in v) for d in DIV})

# 2. counties
cty = gpd.read_file(f"zip://{GEO}/cb_2023_us_county_500k.zip")
cty = cty[["GEOID", "STUSPS", "NAME", "geometry"]].rename(columns={"GEOID": "fips", "STUSPS": "state", "NAME": "county"})
ct_old = pd.DataFrame({"fips": ["09001", "09003", "09005", "09007", "09009", "09011", "09013", "09015"], "state": "CT",
                       "county": ["Fairfield", "Hartford", "Litchfield", "Middlesex", "New Haven", "New London", "Tolland", "Windham"]})
rows = pd.concat([cty.drop(columns="geometry"), ct_old], ignore_index=True)
rows["division"], rows["division_rule"] = None, None
one = rows.state.map(lambda s: DIV[next(iter(st_div[s]))] if s in st_div and len(st_div[s]) == 1 else None)
rows.loc[one.notna(), "division"], rows.loc[one.notna(), "division_rule"] = one[one.notna()], "state, from the division contact pages"
for s, ds in SPLIT.items():
    names = rows[rows.state == s].county.tolist()
    keys = {norm(n): n for n in names}
    got = {}
    for d in ds:
        ocr = re.sub(r"\s+", " ", open(DIV_DIR / "maps" / f"{d}-map.ocr.txt").read())
        cap = re.search(r"(?:following (?:California|Texas|Illinois) counties|California counties)\s*:\s*(.*?)(?:(?<!\bSt)\.(?:\s|$)|$)", ocr).group(1)
        for raw in re.split(r",|\band\b", cap):
            raw = re.sub(r"\b(?:IN|O|Indianapolis|Beaumont)\b|[^A-Za-z .'-]", " ", raw).strip()   # map labels the OCR ran into the lists
            for raw in FIX.get(s, {}).get(raw, raw).split("|"):
                if not raw:
                    continue
                k = norm(raw)
                m = keys.get(k) or keys.get(next(iter(difflib.get_close_matches(k, list(keys), n=1, cutoff=0.85)), None))
                if m is None:
                    print(f"  {s} {DIV[d]}: no county for {raw!r}"); continue
                if norm(m) != k:
                    print(f"  {s} {DIV[d]}: {raw!r} read as {m}")
                got.setdefault(m, set()).add(d)
    dup = {n: sorted(DIV[x] for x in v) for n, v in got.items() if len(v) > 1}
    miss = sorted(set(names) - set(got))
    print(f"{s}: {len(names)} counties, {len(got)} listed, in two lists: {dup}, in none: {miss}")
    for n, v in got.items():
        if len(v) == 1:
            i = rows.index[(rows.state == s) & (rows.county == n)]
            rows.loc[i, "division"], rows.loc[i, "division_rule"] = DIV[next(iter(v))], "county list on the division's 2015 map"

# 3. Figure 2: fit the lower 48 and read each county's shade
lower = cty[~cty.state.isin(["AK", "HI", "PR", "VI", "GU", "AS", "MP"])].to_crs("ESRI:102003").reset_index(drop=True)
outline = lower.dissolve().geometry.iloc[0]
main = max(outline.geoms, key=lambda g: g.area).simplify(300)
minx, miny, maxx, maxy = main.bounds
im = np.asarray(Image.open(FIG2).convert("RGB")).astype(int)
H, W, _ = im.shape
water = (np.abs(im - [190, 232, 255]).max(2) <= 10)
gray = (np.abs(im - [178, 178, 178]).max(2) <= 10)
m = ndimage.binary_closing(~(water | gray), iterations=2)
hl, nh = ndimage.label(~m)
m |= np.isin(hl, 1 + np.flatnonzero(ndimage.sum(~m, hl, range(1, nh + 1)) < 2000))
lab, n = ndimage.label(m)
mask = lab == 1 + int(np.argmax(ndimage.sum(m, lab, range(1, n + 1))))


def raster(p, shape, f=1.0):
    s, r, tx, ty = p
    g = affinity.affine_transform(main, [s * f, 0, 0, -s * r * f, tx * f, ty * f])
    return features.rasterize([(g, 1)], out_shape=shape, transform=Affine.identity(), dtype="uint8").astype(bool)


ys, xs = np.nonzero(mask)
s0 = (xs.max() - xs.min()) / (maxx - minx)
p0 = np.array([s0, ((ys.max() - ys.min()) / (maxy - miny)) / s0, xs.min() - s0 * minx, ys.min() + s0 * (((ys.max() - ys.min()) / (maxy - miny)) / s0) * maxy])
for f in (0.25, 0.5):
    sm = mask[::int(1 / f), ::int(1 / f)]
    loss = lambda p: -(raster(p, sm.shape, f) & sm).sum() / (raster(p, sm.shape, f) | sm).sum()
    res = optimize.minimize(loss, p0, method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-6, "maxiter": 500,
                            "initial_simplex": np.vstack([p0, p0 + np.diag([0.004 * p0[0], 0.004 * p0[1], 2 / f, 2 / f])])})
    p0, iou = res.x, -res.fun
s, r, tx, ty = p0
print(f"Figure 2 fit: IoU {iou:.4f}, {s * 1000:.4f} px per km, aspect {r:.4f}")


def shade(px):
    """Sinaloa (peach to deep orange), Gulf (pink to red), Juarez (pale to deep blue); -1 for anything else."""
    rgb = px / 255.0
    mx, mn = rgb.max(1), rgb.min(1); c = mx - mn
    hue = np.zeros(len(px))
    ok = c > 0
    r_, g_, b_ = rgb[:, 0], rgb[:, 1], rgb[:, 2]
    hr = np.where(mx == r_, ((g_ - b_) / np.where(ok, c, 1)) % 6, np.where(mx == g_, (b_ - r_) / np.where(ok, c, 1) + 2, (r_ - g_) / np.where(ok, c, 1) + 4))
    hue = np.where(ok, 60 * hr, -1)
    sat = np.where(mx > 0, c / np.where(mx > 0, mx, 1), 0)
    w = np.abs(px - [190, 232, 255]).max(1) <= 10
    k = np.full(len(px), -1)
    k[(hue >= 18) & (hue <= 45) & (sat >= 0.12)] = 0                                         # pies are masked before this
    k[((hue >= 345) | (hue <= 8)) & (sat >= 0.12) & (np.abs(px[:, 1] - px[:, 2]) <= 12)] = 1
    k[(hue >= 205) & (hue <= 235) & (sat >= 0.12) & ~w] = 2
    return k


CLS = np.array(["Sinaloa", "Gulf", "Juarez"])
# office pies, in the legend's colours (Sinaloa, Gulf, Juarez, LCT, BLO, CJNG, Zetas, Moicas), and a margin around them, are skipped
PIES = np.array([[228, 156, 4], [252, 4, 4], [76, 68, 252], [196, 4, 252], [4, 196, 252], [252, 252, 4], [4, 100, 4], [204, 196, 156]])
pie = ndimage.binary_dilation(np.sqrt(((im[:, :, None, :] - PIES[None, None]) ** 2).sum(-1)).min(2) < 25, iterations=3)
parts = lower.geometry.apply(lambda g: max(g.geoms, key=lambda q: q.area) if g.geom_type == "MultiPolygon" else g)
poles = [polylabel(p, tolerance=200) for p in parts]
read = {}
for fips, q, p in zip(lower.fips, poles, parts):
    u, v = s * q.x + tx, -s * r * q.y + ty
    rr = float(np.clip(0.6 * s * p.boundary.distance(q), 1.5, 6.0)); ri = int(np.ceil(rr))
    yy, xx = np.mgrid[-ri:ri + 1, -ri:ri + 1]; keep = xx ** 2 + yy ** 2 <= rr ** 2
    X = np.clip(int(round(u)) + xx[keep], 0, W - 1); Y = np.clip(int(round(v)) + yy[keep], 0, H - 1)
    X, Y = X[~pie[Y, X]], Y[~pie[Y, X]]
    k = shade(im[Y, X]); k = k[k >= 0]
    cnt = np.bincount(k, minlength=3)
    read[fips] = (CLS[cnt.argmax()], cnt.max() / cnt.sum(), int(cnt.sum())) if cnt.sum() else ("unreadable", 0.0, 0)
rows["map_class"] = rows.fips.map(lambda f: read.get(f, (None,))[0])
rows["map_agree"] = rows.fips.map(lambda f: round(read[f][1], 3) if f in read else None)
rows["map_px"] = rows.fips.map(lambda f: read[f][2] if f in read else None)

# 4. each division's dominant cartel: the majority of its counties' readings
dom = rows[rows.map_class.isin(CLS)].groupby("division").map_class.agg(lambda x: x.value_counts().idxmax())
share = rows[rows.map_class.isin(CLS)].groupby("division").apply(lambda g: (g.map_class == dom[g.name]).mean(), include_groups=False)
rows["dominant_cartel"] = rows.division.map(dom)
rows.loc[rows.state == "HI", "dominant_cartel"] = None
rows["sinaloa_div"] = rows.dominant_cartel.map({"Sinaloa": 1, "Gulf": 0, "Juarez": 0}).astype("Int64")
print(pd.DataFrame({"dominant": dom, "counties agreeing": share.round(3),
                    "counties": rows.groupby("division").size()}).sort_values("dominant").to_string())
print("unassigned:", rows[rows.division.isna()].state.value_counts().to_dict())
print("county readings against the division's cartel:", pd.crosstab(rows.dominant_cartel, rows.map_class).to_string(), sep="\n")
rows[["fips", "state", "county", "division", "division_rule", "dominant_cartel", "sinaloa_div", "map_class", "map_agree", "map_px"]].to_csv(OUT, index=False)
print("written:", OUT, len(rows))
