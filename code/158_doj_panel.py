"""Section 41's price panel, step 5: from 156's extracted buys to a county-matched panel.
  lookup: a public table of (state, normalized name) -> county FIPS from the Census 2023 Gazetteer (source: census_geo_lookup).
      A place goes to the county holding its internal point; a county subdivision's county is in its GEOID; a name with "County" or
      "Parish" in it matches counties only.
      Incorporated places come first, then larger land area, as in 47.
  panel: one row per buy. Units become grams (kilogram 1,000; ounce 28.35; pound 453.59) or pills; price per gram or per
      pill; the year of the buy (else of the release); the state from the reading, else from the U.S. Attorney's district; the town matched to a
      county through the lookup; and the county's groups (out/county_layer.csv: hub, conn, near, far; out/county_volume.csv: present, near).
      A sale is any transaction a reading lists (their is_purchase flag proved unreliable on the development set). A sentence that
      mentions a gun is flagged (gun_in_sentence): earlier readings counted prices that also paid for a gun, so 159 leaves them out.
      The panel stays in private storage: it carries release urls, and seller_role is dropped because it could hold a name.
  residence: for releases with a candidate, the first defendant's home town from the release's opening ("..., 34, of Beckley,"),
      kept as town and state only. The panel uses it where the sale's own town isn't stated (loc_source "residence").
Usage:  python3 -E code/158_doj_panel.py lookup CENSUS_DIR OUT_LOOKUP_CSV
        python -I code/158_doj_panel.py residence PAGES_DIR CANDIDATES_JSONL_GZ OUT_CSV
        python -I code/158_doj_panel.py panel EXTRACTIONS_JSONL CANDIDATES_JSONL_GZ LOOKUP_CSV COUNTY_LAYER_CSV COUNTY_VOLUME_CSV OUT_CSV [RESIDENCE_CSV]
"""
import gzip
import json
import re
import sys

import pandas as pd

ABBR = {"Alabama": "AL", "Alaska": "AK", "Arizona": "AZ", "Arkansas": "AR", "California": "CA", "Colorado": "CO", "Connecticut": "CT",
        "Delaware": "DE", "District of Columbia": "DC", "Florida": "FL", "Georgia": "GA", "Hawaii": "HI", "Idaho": "ID", "Illinois": "IL",
        "Indiana": "IN", "Iowa": "IA", "Kansas": "KS", "Kentucky": "KY", "Louisiana": "LA", "Maine": "ME", "Maryland": "MD", "Massachusetts": "MA",
        "Michigan": "MI", "Minnesota": "MN", "Mississippi": "MS", "Missouri": "MO", "Montana": "MT", "Nebraska": "NE", "Nevada": "NV",
        "New Hampshire": "NH", "New Jersey": "NJ", "New Mexico": "NM", "New York": "NY", "North Carolina": "NC", "North Dakota": "ND", "Ohio": "OH",
        "Oklahoma": "OK", "Oregon": "OR", "Pennsylvania": "PA", "Rhode Island": "RI", "South Carolina": "SC", "South Dakota": "SD", "Tennessee": "TN",
        "Texas": "TX", "Utah": "UT", "Vermont": "VT", "Virginia": "VA", "Washington": "WA", "West Virginia": "WV", "Wisconsin": "WI", "Wyoming": "WY",
        "Puerto Rico": "PR"}
SUFFIX = r"\s+(city|town|village|borough|cdp|township|charter township|municipality|plantation|county|parish|urban county|consolidated government" \
         r"|metropolitan government|unified government|city and borough|borough and city)$"


def norm(name):
    s = str(name).lower().strip()
    s = re.sub(r"\s*\(.*?\)", "", s)
    s = re.sub(r"^(city|town|village) of ", "", s)
    s = re.sub(r"\bsaint\b", "st", re.sub(r"\bst\.", "st", s))
    s = re.sub(r"\bft\.?\s", "fort ", s); s = re.sub(r"\bmt\.?\s", "mount ", s)
    s = re.sub(SUFFIX, "", re.sub(SUFFIX, "", s))
    return re.sub(r"[^a-z0-9 ]", "", s).strip()


def lookup(src, out):
    import geopandas as gpd
    import zipfile
    gaz = lambda f: pd.read_csv(zipfile.ZipFile(f"{src}/{f}.zip").open(f"{f}.txt"), sep="\t", dtype={"GEOID": str}, encoding="latin-1")
    pl, cs = gaz("2023_Gaz_place_national"), gaz("2023_Gaz_cousubs_national")
    pl.columns = [c.strip() for c in pl.columns]; cs.columns = [c.strip() for c in cs.columns]
    cty = gpd.read_file(f"zip://{src}/cb_2023_us_county_500k.zip")
    pts = gpd.GeoDataFrame(pl, geometry=gpd.points_from_xy(pl.INTPTLONG, pl.INTPTLAT), crs=4326).to_crs(cty.crs)
    pl = gpd.sjoin(pts, cty[["GEOID", "geometry"]].rename(columns={"GEOID": "county"}), how="left", predicate="within")
    miss = pl.county.isna()   # an internal point in water (San Francisco's falls in the bay): take the nearest county
    if miss.any():
        near = gpd.sjoin_nearest(pts[miss.values].to_crs(5070), cty[["GEOID", "geometry"]].to_crs(5070).rename(columns={"GEOID": "county"}), how="left")
        pl.loc[miss, "county"] = near.groupby(level=0).county.first().reindex(pl.index[miss]).values
    rows = [pd.DataFrame({"state": pl.USPS, "key": pl.NAME.map(norm), "fips": pl.county, "kind": "place", "rank": (pl.FUNCSTAT != "A").astype(int),
                          "aland": pl.ALAND}),
            pd.DataFrame({"state": cs.USPS, "key": cs.NAME.map(norm), "fips": cs.GEOID.str[:5], "kind": "cousub", "rank": 2, "aland": cs.ALAND}),
            pd.DataFrame({"state": cty.STUSPS, "key": "county:" + cty.NAME.map(norm), "fips": cty.GEOID, "kind": "county", "rank": 3, "aland": cty.ALAND})]
    first = pd.DataFrame({"state": pl.USPS, "name": pl.NAME, "fips": pl.county, "aland": pl.ALAND})   # "Butte-Silver Bow", "Nashville-Davidson"
    first = first[first.name.str.contains("-")]
    first = first.assign(key=first.name.map(lambda n: norm(n.split("-")[0])), kind="place", rank=4)[["state", "key", "fips", "kind", "rank", "aland"]]
    alias = pd.DataFrame([("MA", "foxboro", "25021", "alias", 5, 0)], columns=["state", "key", "fips", "kind", "rank", "aland"])
    lk = pd.concat(rows + [first, alias]).dropna(subset=["fips"]).sort_values(["state", "key", "rank", "aland"], ascending=[True, True, True, False])
    lk = lk.drop_duplicates(["state", "key"])[["state", "key", "fips", "kind"]]
    lk.to_csv(out, index=False)
    print(len(lk), "names;", lk.kind.value_counts().to_dict())


def residence(pages, cand, out):
    import glob
    from html import unescape
    want = {json.loads(l)["uuid"] for l in gzip.open(cand, "rt")}
    states = "|".join(sorted(ABBR, key=len, reverse=True))
    pat = re.compile(r"\b\d{2},\s+(?:of|from)\s+((?:[A-Z][A-Za-z.'\u2019-]+)(?:\s+[A-Z][A-Za-z.'\u2019-]+){0,3}?)(?:,\s+(" + states + r"))?\s*[,.;]")
    rows, seen = [], set()
    for f in sorted(glob.glob(f"{pages}/page_*.json.gz")):
        for r in json.load(gzip.open(f))["results"]:
            if r["uuid"] not in want or r["uuid"] in seen:
                continue
            seen.add(r["uuid"])
            t = re.sub(r"\s+", " ", unescape(re.sub(r"<[^>]+>", " ", r.get("body") or "")))[:2500]
            m = pat.search(t)
            rows.append(dict(uuid=r["uuid"], res_town=m[1] if m else None, res_state=ABBR.get(m[2]) if m and m[2] else None))
    pd.DataFrame(rows).to_csv(out, index=False)
    print(len(rows), "releases;", sum(1 for x in rows if x["res_town"]), "with a home town")


def panel(ext, cand, lk, layer, vol, out, res=None):
    meta = {}
    for l in gzip.open(cand, "rt"):
        c = json.loads(l)
        gun = bool(re.search(r"\b(guns?|firearms?|rifles?|pistols?|handguns?|revolvers?|shotguns?|ammunition)\b", c["sentence"], re.I))
        meta[f"{c['uuid']}#{c['sid']}"] = (c["component"], int(c["date"] or 0), gun)
    lk = pd.read_csv(lk, dtype={"fips": str}).set_index(["state", "key"])
    grams = {"gram": 1.0, "kilogram": 1000.0, "ounce": 28.35, "pound": 453.59}
    rows = []
    for l in open(ext):
        r = json.loads(l)
        if "out" not in r or not r["out"].get("transactions"):   # a sale is a listed transaction; the models' is_purchase flag is unreliable
            continue
        comp, rdate, gun = meta.get(r["key"], ("", 0, False))
        dist = re.search(r"USAO - ([A-Za-z .]+?)(?:,|$)", comp)
        st_d = ABBR.get(dist[1].strip()) if dist else None
        for i, t in enumerate(r["out"].get("transactions", [])):
            q, p, u = t.get("quantity"), t.get("price_usd"), t.get("unit")
            if not q or not p or q <= 0 or p <= 0:
                continue
            g = grams.get(u)
            st = (t.get("state") or "").strip().upper()[:2] or st_d
            town = (t.get("town") or "").split(",")[0]
            fips, kind = None, None
            k = ("county:" if re.search(r"\b(county|parish)\b", town, re.I) else "") + norm(town)   # "Kanawha County" is a county, not a place
            if st and town and (st, k) in lk.index:
                fips, kind = lk.loc[(st, k)]["fips"], lk.loc[(st, k)]["kind"]
            y = re.match(r"(\d{4})", t.get("date") or "")
            rows.append(dict(key=r["key"], uuid=r["uuid"], url=r["url"], tx=i, model=r["model"], drug=t["drug"], form=t["form"], unit=u,
                             quantity=q, grams=q * g if g else None, pills=q if u == "pill" else None, price_usd=p,
                             usd_per_gram=p / (q * g) if g else None, usd_per_pill=p / q if u == "pill" else None,
                             year=int(y[1]) if y else pd.Timestamp(rdate, unit="s").year, year_from="buy" if y else "release",
                             state=st, state_from_district=st_d, town=town, fips=fips, match=kind, buyer=t.get("buyer"), deal=t.get("deal"),
                             gun_in_sentence=gun, component=comp))
    d = pd.DataFrame(rows)
    d["loc_fips"], d["loc_source"] = d.fips, d.fips.notna().map({True: "sale", False: None})
    if res:
        rz = pd.read_csv(res)
        d = d.merge(rz, on="uuid", how="left")
        for i in d.index[d.loc_fips.isna() & d.res_town.notna()]:
            st = d.at[i, "res_state"] if isinstance(d.at[i, "res_state"], str) else d.at[i, "state"]
            if isinstance(st, str) and (st, norm(d.at[i, "res_town"])) in lk.index:
                d.at[i, "loc_fips"], d.at[i, "loc_source"] = lk.loc[(st, norm(d.at[i, "res_town"]))]["fips"], "residence"
        d = d.drop(columns=["res_town", "res_state"])
    lay = pd.read_csv(layer, dtype={"fips": int}); lay["fips"] = lay.fips.map(lambda v: f"{v:05d}")
    vo = pd.read_csv(vol); vo["fips"] = vo.fips.map(lambda v: f"{int(v):05d}")
    d = d.merge(lay.rename(columns={"fips": "loc_fips"}), on="loc_fips", how="left").merge(
        vo[["fips", "present", "near"]].rename(columns={"fips": "loc_fips", "near": "closeness"}), on="loc_fips", how="left")
    d["group"] = d[["hub", "conn", "near", "far"]].fillna(0).idxmax(axis=1).where(d.hub.notna())
    d.to_csv(out, index=False)
    print(len(d), "buys;", d.match.value_counts(dropna=False).to_dict(), "; located by", d.loc_source.value_counts(dropna=False).to_dict(),
          "; groups", d.group.value_counts(dropna=False).to_dict())
    print(pd.crosstab(d.group, d.loc_source).to_string())
    print(d.groupby("drug").agg(buys=("key", "size"), matched=("fips", lambda s: s.notna().sum())).to_string())


if sys.argv[1] == "lookup":
    lookup(sys.argv[2], sys.argv[3])
elif sys.argv[1] == "residence":
    residence(*sys.argv[2:5])
else:
    panel(*sys.argv[2:9])
