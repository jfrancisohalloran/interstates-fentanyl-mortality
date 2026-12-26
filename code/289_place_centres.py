"""Centres of Connecticut's towns and of the ZIP areas of Cook, San Diego and Milwaukee counties, for the distances between places in code/291.

Source: the Census Bureau's boundary files, tl_2020_09_cousub.zip (towns) and cb_2020_us_zcta520_500k.zip (ZIP areas). The centre is the
area-weighted centre of the place's polygons, in degrees. The files are read with the standard library alone. Counties need no such file,
because the Census Bureau publishes their centres of population (cenpop2010.txt).

Usage (paper folder):  python3 -I code/289_place_centres.py data/unsup/places.csv COUSUB_ZIP ZCTA_ZIP out/place_centres.csv
"""
import csv
import struct
import sys
import zipfile


def fields(dbf):
    """records, header size, record size and {field: (offset, length)} of a dBase table"""
    n, head, size = struct.unpack("<IHH", dbf[4:12])
    out, pos, at = {}, 32, 1
    while dbf[pos] != 0x0D:
        name, length = dbf[pos:pos + 11].split(b"\0")[0].decode(), dbf[pos + 16]
        out[name] = (at, length)
        at += length; pos += 32
    return n, head, size, out


def centre(shp, at):
    """area-weighted centre of the polygon record at this byte"""
    kind = struct.unpack_from("<i", shp, at)[0]
    if kind not in (5, 15, 25):
        return None
    parts, points = struct.unpack_from("<ii", shp, at + 36)
    start = list(struct.unpack_from(f"<{parts}i", shp, at + 44)) + [points]
    xy = struct.unpack_from(f"<{2 * points}d", shp, at + 44 + 4 * parts)
    x0, y0 = xy[0], xy[1]
    area = sx = sy = 0.0
    for p in range(parts):
        for i in range(start[p], start[p + 1] - 1):
            xa, ya, xb, yb = xy[2 * i] - x0, xy[2 * i + 1] - y0, xy[2 * i + 2] - x0, xy[2 * i + 3] - y0
            c = xa * yb - xb * ya
            area += c; sx += (xa + xb) * c; sy += (ya + yb) * c
    return x0 + sx / (3 * area), y0 + sy / (3 * area)


def read(path, field, want):
    z = zipfile.ZipFile(path)
    stem = [n for n in z.namelist() if n.endswith(".shp")][0][:-4]
    dbf, shx, shp = (z.read(stem + e) for e in (".dbf", ".shx", ".shp"))
    n, head, size, f = fields(dbf)
    a, length = f[field]
    out = {}
    for i in range(n):
        key = dbf[head + i * size + a:head + i * size + a + length].decode("latin-1").strip()
        if key in want:
            out[key] = centre(shp, struct.unpack_from(">i", shx, 100 + 8 * i)[0] * 2 + 8)
    return out


places, cousub, zcta, dest = sys.argv[1:5]
with open(places) as f:
    rows = [r for r in csv.DictReader(f) if r["source"] in ("CT", "Cook", "SanDiego", "Milwaukee")]
where = read(cousub, "GEOID", {r["place"] for r in rows if r["source"] == "CT"})
where.update(read(zcta, "ZCTA5CE20", {r["place"] for r in rows if r["source"] != "CT"}))
gone = [r["place"] for r in rows if where.get(r["place"]) is None]
with open(dest, "w") as f:
    f.write("source,place,lon,lat\n")
    for r in rows:
        if r["place"] not in gone:
            f.write(f"{r['source']},{r['place']},{where[r['place']][0]:.6f},{where[r['place']][1]:.6f}\n")
print(len(rows), "places;", len(gone), "without a centre", gone)
