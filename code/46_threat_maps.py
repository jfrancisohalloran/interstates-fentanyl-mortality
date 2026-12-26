"""Digitize the HIDTA Director Rating of Drug Threats maps, 2018-2025 (section 24).
Each map page (first to fourth most significant threat, by year) is rendered at 250 dpi.
The lower-48 outline in the image is matched to Census county boundaries in USA Contiguous
Albers (ESRI:102003) by maximizing overlap (scale, aspect, offset), and each county's
colour is read at its pole of inaccessibility and matched to the legend palette.
Usage: python3 46_threat_maps.py DATA_DIR PAGES_DIR OUT_DIR [page-name-filter]
Pages are rendered first with:
  pdftoppm -r 250 -png -f P -l P HidtaDirectorsRatingsofDrugThreats.pdf PAGES_DIR/y{year}_r{rank}
"""
import sys, os, glob, re
import numpy as np, pandas as pd, geopandas as gpd
from PIL import Image
from scipy import ndimage, optimize
from rasterio import features
from rasterio.transform import Affine
from shapely import affinity
from shapely.ops import polylabel

D, PG, O = sys.argv[1], sys.argv[2], sys.argv[3]
only = sys.argv[4] if len(sys.argv) > 4 else ''
PALETTE = {  # legend swatches, read from the maps
    'fentanyl': (184, 50, 46), 'meth': (60, 108, 210), 'marijuana': (50, 105, 50), 'cocaine': (130, 28, 186),
    'heroin': (226, 188, 62), 'fent_heroin': (138, 2, 2), 'rx': (212, 114, 188), 'other': (2, 2, 128),
    'unrated': (0, 0, 0), 'none_listed': (122, 122, 122)}
names = list(PALETTE); pal = np.array([PALETTE[k] for k in names], float)
CHROMA = pal[:8]                                  # coloured threats; black and gray are judged separately

def classify(px):
    """Pixel classes: 0-7 coloured threats, 8 unrated (black), 9 none listed (gray), -1 ignored.
    Coloured classes need real colour (chroma >= 35), which keeps anti-aliased grays from labels
    and county borders out of them."""
    mx, mn = px.max(1), px.min(1); ch = mx - mn
    d = np.sqrt(((px[:, None, :] - CHROMA[None, :, :]) ** 2).sum(-1))
    k = np.where((ch >= 35) & (d.min(1) < 70), d.argmin(1), -1)
    k = np.where((k < 0) & (mx < 45), 8, k)
    k = np.where((k < 0) & (ch < 20) & (mx >= 105) & (mx <= 140), 9, k)
    return k

cty = gpd.read_file(f"zip://{os.path.join(D, 'cb_2015_us_county_500k.zip')}")
cty = cty[~cty.STATEFP.isin(['02', '15', '60', '66', '69', '72', '78'])].to_crs('ESRI:102003')
cty['fips'] = cty.GEOID.astype(int).replace({46102: 46113})
outline = cty.dissolve().geometry.iloc[0]
main = max(outline.geoms, key=lambda g: g.area) if outline.geom_type == 'MultiPolygon' else outline
main = main.simplify(300)
minx, miny, maxx, maxy = main.bounds

def land_mask(im):
    """Lower-48 land: pixels that are not white or light-gray background; largest component."""
    lite = (im.min(2) >= 200) & (im.max(2) - im.min(2) < 25)        # white, graticule, light text
    m = ndimage.binary_closing(~lite, iterations=2)                  # bridge light county borders (2024-25)
    hl, nh = ndimage.label(~m)                                       # fill small holes (labels), keep lakes
    hs = ndimage.sum(~m, hl, range(1, nh + 1))
    m = m | np.isin(hl, 1 + np.flatnonzero(hs < 2000))
    lab, n = ndimage.label(m)
    sizes = ndimage.sum(m, lab, range(1, n + 1))
    return lab == (1 + int(np.argmax(sizes)))

def raster(params, shape, f=1.0):
    s, r, tx, ty = params
    g = affinity.affine_transform(main, [s * f, 0, 0, -s * r * f, tx * f, ty * f])
    return features.rasterize([(g, 1)], out_shape=shape, transform=Affine.identity(), dtype='uint8').astype(bool)

def fit(mask):
    ys, xs = np.nonzero(mask)
    s0 = (xs.max() - xs.min()) / (maxx - minx); r0 = ((ys.max() - ys.min()) / (maxy - miny)) / s0
    p0 = np.array([s0, r0, xs.min() - s0 * minx, ys.min() + s0 * r0 * maxy])
    out = {}
    for f in (0.25, 0.5):                       # coarse, then half resolution (about 1 px at full scale)
        sm = mask[::int(1 / f), ::int(1 / f)]
        def loss(p):
            rm = raster(p, sm.shape, f); return -(rm & sm).sum() / (rm | sm).sum()
        simplex = np.vstack([p0, p0 + np.diag([0.004 * p0[0], 0.004 * p0[1], 2 / f, 2 / f])])
        res = optimize.minimize(loss, p0, method='Nelder-Mead',
                                options={'xatol': 1e-3, 'fatol': 1e-6, 'maxiter': 500, 'initial_simplex': simplex})
        p0 = res.x; out[f] = -res.fun
    return p0, out[0.5]

# sampling points: pole of inaccessibility of each county's largest part, and its radius
parts = cty.geometry.apply(lambda g: max(g.geoms, key=lambda q: q.area) if g.geom_type == 'MultiPolygon' else g)
poles = [polylabel(p, tolerance=200) for p in parts]
cty['px'] = [q.x for q in poles]; cty['py'] = [q.y for q in poles]
cty['inr_m'] = [p.boundary.distance(q) for p, q in zip(parts, poles)]

rows, fits = [], []
for path in sorted(glob.glob(os.path.join(PG, 'y*_r*.png'))):
    nm = os.path.basename(path)
    if only and only not in nm:
        continue
    year, rank = map(int, re.match(r'y(\d{4})_r(\d)', nm).groups())
    im = np.asarray(Image.open(path).convert('RGB')).astype(float)
    mask = land_mask(im.astype(int))
    p, iou = fit(mask)
    s, r, tx, ty = p
    fits.append(dict(year=year, rank=rank, scale_px_per_km=s * 1000, aspect=r, tx=tx, ty=ty, iou=iou))
    u = s * cty.px.values + tx; v = -s * r * cty.py.values + ty
    rad = np.clip(0.6 * s * cty.inr_m.values, 1.0, 4.0)
    H, W, _ = im.shape
    excl = ndimage.binary_dilation(im.min(2) >= 140, iterations=1)     # state labels and light borders
    for i, (uu, vv, rr) in enumerate(zip(u, v, rad)):
        ri = int(np.ceil(rr)); x0, y0 = int(round(uu)), int(round(vv))
        yy, xx = np.mgrid[-ri:ri + 1, -ri:ri + 1]; keep = (xx ** 2 + yy ** 2) <= rr ** 2
        X = np.clip(x0 + xx[keep], 0, W - 1); Y = np.clip(y0 + yy[keep], 0, H - 1)
        sel = ~excl[Y, X]
        k = classify(im[Y[sel], X[sel]]); k = k[k >= 0]
        cnt = np.bincount(k, minlength=len(names)).astype(float)
        if cnt[9] < 0.6 * cnt.sum():
            cnt[9] = 0                                              # gray counts only when it fills the window
        if cnt.sum() == 0:
            rows.append((year, rank, cty.fips.values[i], 'unreadable', 0.0, rr, 0)); continue
        rows.append((year, rank, cty.fips.values[i], names[int(cnt.argmax())], cnt.max() / cnt.sum(), rr, int(cnt.sum())))
    print(f"{nm}: IoU {iou:.4f} | {s * 1000:.4f} px/km | aspect {r:.4f}", flush=True)

out = pd.DataFrame(rows, columns=['year', 'rank', 'fips', 'threat', 'agree', 'radius_px', 'n_px'])
pd.DataFrame(fits).to_csv(os.path.join(O, 'threat_map_fits.csv' if not only else f'threat_map_fits_{only}.csv'), index=False)
out.to_csv(os.path.join(O, 'hidta_threat_ratings.csv' if not only else f'hidta_threat_ratings_{only}.csv'), index=False)
print(out.groupby(['year', 'rank']).threat.value_counts().unstack(fill_value=0).to_string())
