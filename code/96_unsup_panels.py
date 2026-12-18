"""Unsuppressed (or lightly suppressed) overdose deaths below the state level, harmonized for section 35's depth and
timing tests: counties from state health departments and Virginia's OCME, and ZIP areas or towns from medical examiners.

Each source is one state's or county's places, with its outcome, exposure and the state's half-year arrival date:
- counties (exposure from frame.csv: interstate density, national SD units, and whether any): TN (fentanyl), NC (illicit
  opioids: heroin or fentanyl), NY (any opioid), PA (all drugs; counts of 1-5 hidden, kept as the interval [1, 5]),
  VA (fentanyl, OCME by place of injury), WI (synthetic opioids, WISH; counts of 1-4 hidden, kept as [1, 4]), KY
  (fentanyl, KIPRC; counts under 5 hidden, kept as [1, 4]; no county table for 2019-2020, so those years have no rows),
  MN (synthetic opioids, MDH, by residence) and MD (fentanyl, by place of occurrence; 24 jurisdictions);
- ZIP areas (ZCTAs with at least half their area in the county; interstate km from TIGER 2015 primary roads, route type I,
  inside each ZCTA) or Connecticut towns: CT and Cook (as in 93_me_panel.py), San Diego, Santa Clara, Marion IN,
  Allegheny (archived 2008-2017 files), Cuyahoga, Pima, Milwaukee (place of death), all fentanyl; Nashville (all drugs,
  ZIP counts by year).
Writes data/unsup/ (git-ignored): places.csv (source, place, state, arrival, pop, any_interstate, density, dens_z,
outcome, and for ZIP areas and towns dist_km, the distance from the population-weighted centre, or for Connecticut from
the nearest of its five largest towns), annual.csv (source, place, year, lo, hi: lo == hi unless a count is hidden) and monthly.csv (source, place,
month, n) for the record-level sources; and the supply side, in_lab.csv (place, quarter, cases, fent: Indiana State
Police laboratories' drug cases by offense county, 2007-2020, and those with fentanyl), whose counties are source INlab.
Usage (repo root):  python -I code/96_unsup_panels.py
"""
import io
import zipfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW, OUT = ROOT / "data" / "raw", ROOT / "data" / "unsup"
OUT.mkdir(parents=True, exist_ok=True)
EA = "EPSG:5070"
ARR = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist
r = lambda f, **k: pd.read_csv(f, dtype=str, keep_default_na=False, **k)
num = lambda s: pd.to_numeric(s, errors="coerce")
z5 = lambda s: num(s.astype(str).str.extract(r"(\d{5})")[0]).astype("Int64").astype(str).str.zfill(5)
places, annual, monthly = [], [], []


# counties ------------------------------------------------------------------------------------------------------------
fr = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "frame.csv", usecols=["fips", "st", "interstate"]).drop_duplicates("fips")
imin = fr.interstate.min()
pops = []
for f, yrs in (("wonder_mcd_synth_t404.tsv", range(2010, 2018)), ("wonder_sr_synth_2018_2024.tsv", range(2018, 2025))):
    x = pd.read_csv(ROOT / "data" / "mechanism_inputs" / f, sep="\t", dtype=str)
    x = x[x.year.astype(int).isin(yrs)]
    pops.append(pd.DataFrame({"fips": x.fips.astype(int), "year": x.year.astype(int), "pop": num(x.population)}))
cpop = pd.concat(pops).dropna()
mean_pop = cpop.groupby("fips")["pop"].mean()


def counties(src, st, outcome, df):
    """df: fips, year, lo, hi."""
    p = fr[fr.st == st].copy()
    p = p.assign(source=src, place=p.fips.astype(str), state=st, arrival=ARR[st], pop=p.fips.map(mean_pop),
                 any_interstate=(p.interstate > imin + 1e-9).astype(int), density=p.interstate, outcome=outcome)
    places.append(p[["source", "place", "state", "arrival", "pop", "any_interstate", "density", "outcome"]])
    df = df[df.fips.notna()]
    annual.append(df.assign(source=src, place=df.fips.astype(int).astype(str))[["source", "place", "year", "lo", "hi"]])


c = pd.read_csv(RAW / "cenpop2010.txt", dtype={"STATEFP": str, "COUNTYFP": str}, encoding="latin-1")   # county names to FIPS
names = c.assign(fips=(c.STATEFP + c.COUNTYFP).astype(int), key=c.STATEFP.astype(int).astype(str) + "|" +
                 c.COUNAME.str.upper().str.replace(r"[^A-Z]", "", regex=True)).set_index("key").fips
names = names[~names.index.duplicated(keep=False)]   # e.g. Virginia's Richmond city and county; matched by FIPS instead


def fips_of(st, nm):
    return nm.str.upper().str.replace(r"[^A-Z]", "", regex=True).radd(f"{st}|").map(names)


tn = pd.read_excel(RAW / "state_od" / "tn" / "FatalOD-Downloadable-Data.xlsx", sheet_name="Fatal_Data_2013_2024")
tn = tn[(tn["Geography Type"] == "County") & tn.Demographics.isna() & (tn["Value Type"] == "Count")
        & (tn.Indicator == "Drug Overdose Deaths Involving Fentanyl")]
tn = pd.DataFrame({"fips": fips_of(47, tn.Geography), "year": tn.Year.astype(int), "lo": num(tn.Value), "hi": num(tn.Value)})
counties("TN", 47, "fentanyl", tn)

nc = r(RAW / "state_od" / "nc" / "NCInjuryDataDL_overdose.csv")
nc = nc[(nc["Ind Id"] == "DEATH_ILLICITOPIOID_PCT") & (nc["Ind Place Type"] == "County")]
v = num(nc["Ind Num"].str.replace(",", ""))
counties("NC", 37, "illicit opioids", pd.DataFrame({"fips": fips_of(37, nc["Ind Place"]), "year": nc["Ind Date Anchor"].str[-4:].astype(int), "lo": v, "hi": v}))

ny = r(RAW / "state_od" / "ny" / "ny_opioid_deaths_county_sn5m-dv52.csv")
v = num(ny["Opioid Poisoning Deaths"])
counties("NY", 36, "any opioid", pd.DataFrame({"fips": fips_of(36, ny.County), "year": ny.Year.astype(int), "lo": v, "hi": v}))

pa = r(RAW / "state_od" / "pa" / "pa_od_deaths_county_azzc-q64m.csv")
pa = pa[pa["Type of Overdose Death"].isin(["Any Drug Overdose Deaths", ""])]   # York 2022's type is blank (the only type)
v = num(pa.Count); hidden = pa.Count.str.strip() == ""
counties("PA", 42, "all drugs", pd.DataFrame({"fips": fips_of(42, pa.County), "year": num(pa.Year.str[:4]).astype(int),
                                              "lo": np.where(hidden, 1, v), "hi": np.where(hidden, 5, v)}))

va = pd.read_csv(RAW / "va_ocme" / "va_ocme_fentanyl_locality_year.csv")
va = va[(va.period == "full year") & va.fips.notna()].assign(fips=lambda d: d.fips.astype(int).replace({51515: 51019}))
va = va.groupby(["fips", "year"]).fentanyl_deaths.sum().reset_index()
counties("VA", 51, "fentanyl", va.assign(lo=va.fentanyl_deaths, hi=va.fentanyl_deaths)[["fips", "year", "lo", "hi"]])

wi = pd.read_csv(RAW / "state_od" / "wi" / "wi_county_year.csv", dtype={"fips": str})   # 108_pull_wi_wish.py
wi = wi[wi.measure == "synthetic opioids (fentanyl)"]
counties("WI", 55, "fentanyl", pd.DataFrame({"fips": wi.fips.astype(int), "year": wi.year, "lo": wi.lo, "hi": wi.hi}))

ky = pd.read_csv(RAW / "state_od" / "ky" / "ky_county_year.csv", dtype={"fips": str})   # 101_pull_ky_od.py; no 2019-2020
ky = ky[(ky.measure == "fentanyl") & (ky.place_basis == "residence")]
counties("KY", 21, "fentanyl", pd.DataFrame({"fips": ky.fips.astype(int), "year": ky.year, "lo": ky.lo, "hi": ky.hi}))

for st, fp, meas in (("MN", 27, "synthetic opioid"), ("MD", 24, "fentanyl")):   # 102_extract_state_tables.py; no hidden counts
    x = pd.read_csv(RAW / "state_od" / st.lower() / f"{st.lower()}_place_year.csv", dtype={"fips": str})
    x = x[(x.measure == meas) & x.fips.notna()]
    counties(st, fp, "fentanyl", pd.DataFrame({"fips": x.fips.astype(int), "year": x.year, "lo": x.lo, "hi": x.hi}))


# ZIP areas and Connecticut towns -----------------------------------------------------------------------------------------
ZC = {"Cook": ("17031", 17), "SanDiego": ("06073", 6), "SantaClara": ("06085", 6), "Marion": ("18097", 18),
      "Allegheny": ("42003", 42), "Cuyahoga": ("39035", 39), "Pima": ("04019", 4), "Milwaukee": ("55079", 55),
      "Nashville": ("47037", 47)}
cnt = gpd.read_file(f"zip://{RAW / 'cb_2015_us_county_500k.zip'}")
cnt = cnt[cnt.GEOID.isin([v[0] for v in ZC.values()])].to_crs(EA)
zc = gpd.read_file(f"zip://{RAW / 'geo_me' / 'cb_2020_us_zcta520_500k.zip'}", bbox=tuple(cnt.to_crs("EPSG:4269").total_bounds))
zc = zc.to_crs(EA)[["ZCTA5CE20", "geometry"]].rename(columns={"ZCTA5CE20": "place"})
zc["zarea"] = zc.area
ov = gpd.overlay(zc, cnt[["GEOID", "geometry"]], how="intersection")
ov = ov[ov.area / ov.zarea >= .5][["place", "GEOID"]]
zips = zc.merge(ov, on="place")
roads = gpd.read_file(f"zip://{RAW / 'tl_2015_us_primaryroads.zip'}", bbox=tuple(zips.to_crs("EPSG:4269").total_bounds))
roads = roads[roads.RTTYP == "I"].to_crs(EA)
seg = gpd.overlay(roads[["geometry"]], zips[["place", "GEOID", "geometry"]], how="intersection", keep_geom_type=True)
km = seg.assign(km=seg.length / 1e3).groupby(["GEOID", "place"]).km.sum()
zips["interstate_km"] = [km.get((g, p), 0.0) for g, p in zip(zips.GEOID, zips.place)]
zips["density"] = zips.interstate_km / (zips.area / 1e6)
zpop = pd.read_csv(RAW / "geo_me" / "acs_zcta_2022.csv", dtype={"zcta": str}).set_index("zcta")["pop"]
def centre_km(g, pop):
    """Each place's distance (km) from the population-weighted centre of its places."""
    c = g.geometry.centroid; w = pop.fillna(0).to_numpy()
    cx, cy = (c.x * w).sum() / w.sum(), (c.y * w).sum() / w.sum()
    return np.hypot(c.x - cx, c.y - cy).to_numpy() / 1e3


for src, (geoid, st) in {**ZC, "SanDiegoInj": ZC["SanDiego"]}.items():
    z = zips[zips.GEOID == geoid]; zp = z.place.map(zpop)
    places.append(pd.DataFrame({"source": src, "place": z.place, "state": st, "arrival": ARR[st], "pop": zp,
                                "any_interstate": (z.interstate_km > 0).astype(int), "density": z.density,
                                "outcome": "all drugs" if src == "Nashville" else "fentanyl", "dist_km": centre_km(z, zp)}))
ct_pl = pd.read_csv(ROOT / "data" / "me_panel" / "places.csv", dtype={"place": str})
ct_pl = ct_pl[ct_pl.source == "CT"]
tw = gpd.read_file(f"zip://{RAW / 'geo_me' / 'tl_2020_09_cousub.zip'}").to_crs(EA).set_index("GEOID").reindex(ct_pl.place)
big = tw.geometry.centroid[ct_pl.set_index("place")["pop"].nlargest(5).index]   # Bridgeport, Stamford, New Haven, Hartford, Waterbury
ct_d = np.array([min(c.distance(b) for b in big) for c in tw.geometry.centroid]) / 1e3
places.append(pd.DataFrame({"source": "CT", "place": ct_pl.place, "state": 9, "arrival": ARR[9], "pop": ct_pl["pop"],
                            "any_interstate": ct_pl.any_interstate, "density": ct_pl.density, "outcome": "fentanyl",
                            "dist_km": ct_d}))


def rec(src, place, month, fent):
    """Record-level deaths into monthly counts of fentanyl deaths (place as a string ZIP or town GEOID)."""
    d = pd.DataFrame({"place": place, "month": month, "f": fent}).dropna()
    d = d[d.f.astype(bool) & d.month.str.match(r"^\d{4}-\d{2}$")]
    monthly.append(d.groupby(["place", "month"]).size().rename("n").reset_index().assign(source=src))


pm = pd.read_csv(ROOT / "data" / "me_panel" / "place_month.csv", dtype={"place": str})
for s in ("CT", "Cook"):
    q = pm[pm.source == s]
    monthly.append(q.rename(columns={"fent": "n"})[["place", "month", "n"]].assign(source=s))
sd = r(RAW / "me_sandiego" / "sandiego_me_drug_deaths.csv")
fsd = sd.opioid_related == "Opioid-Fentanyl"
rec("SanDiego", z5(sd.res_zip).where(sd.res_zip.str.strip() != ""), sd.death_date.str[:7], fsd)   # residence only
rec("SanDiegoInj", z5(sd.res_zip).where(sd.res_zip.str.strip() != "", z5(sd.event_zip)), sd.death_date.str[:7], fsd)   # blanks by injury ZIP
sc = r(RAW / "me_santaclara" / "scc_me_j8j2-ged9.csv")
rec("SantaClara", z5(sc["Resident Zip"]), pd.to_datetime(sc["Death Date"], errors="coerce").dt.strftime("%Y-%m"),
    pd.Series(True, index=sc.index))
mr = r(RAW / "me_marion" / "MarionCounty_2010-2017_DrugOverdoseDeaths-Toxicology_data.csv")
mm = pd.to_datetime(mr.DOD, format="%b-%y", errors="coerce").dt.strftime("%Y-%m")   # written like "Jun-15"
rec("Marion", z5(mr.Home_Zip), mm, (mr.Fentanyl == "1") | (mr.Any_Fentanyl == "1"))
za = zipfile.ZipFile(RAW / "me_allegheny_archive" / "fatal-accident-od-yearly-2008-2017.zip")
al = pd.concat([pd.read_csv(za.open(n), dtype=str, keep_default_na=False) for n in za.namelist() if n.endswith(".csv")], ignore_index=True)
od = al[[c for c in al.columns if c.startswith("Combined OD")]].agg(" ".join, axis=1)
rec("Allegheny", z5(al["Decedent Zip"]), pd.to_datetime(al["Death Date"], errors="coerce").dt.strftime("%Y-%m"),
    od.str.contains("fentan", case=False))
cu = r(RAW / "me_cuyahoga" / "cuyahoga_drug_deaths_stripped.csv")
cm = num(cu.death_date_year).astype("Int64").astype(str) + "-" + num(cu.death_date_month).astype("Int64").astype(str).str.zfill(2)
rec("Cuyahoga", z5(cu.zip), cm, cu.cause_of_death.str.upper().str.contains("FENTAN"))
pi = r(RAW / "me_pima" / "pima_deaths_stripped.csv")
pi = pi[pi["Identification - County"].str.upper() == "PIMA"]
ptxt = pi[[c for c in pi.columns if c.startswith("DC Worksheet")]].agg(" ".join, axis=1)
rec("Pima", z5(pi["Identification - Zip"]), pi.death_month, ptxt.str.upper().str.contains("FENTAN"))
mw = r(RAW / "me_milwaukee" / "milwaukee_deaths_stripped.csv")
wm = num(mw.death_year).astype("Int64").astype(str) + "-" + num(mw.death_month_num).astype("Int64").astype(str).str.zfill(2)
rec("Milwaukee", z5(mw.deathzip), wm, num(mw.fentanyl).fillna(0) > 0)

nz = r(RAW / "me_nashville" / "nashville_zip_year_alldrug.csv")
nz = nz.melt(id_vars=["ZipCode", "POName"], var_name="y", value_name="n")
nz = nz.assign(place=nz.ZipCode.str.zfill(5), year=nz.y.str[-4:].astype(int), n=num(nz.n).fillna(0))   # blank: no deaths
nz = nz.groupby(["place", "year"]).n.sum().reset_index()   # some ZIPs come as several polygons
annual.append(nz.assign(source="Nashville", lo=nz.n, hi=nz.n)[["source", "place", "year", "lo", "hi"]])

# monthly record sources also enter the annual panel
mo = pd.concat(monthly, ignore_index=True)
an = mo.assign(year=mo.month.str[:4].astype(int)).groupby(["source", "place", "year"]).n.sum().reset_index()
annual.append(an.assign(lo=an.n, hi=an.n)[["source", "place", "year", "lo", "hi"]])

# Indiana State Police laboratories, the supply side (99_indiana_supply.R): drug cases by offense county and submission
# quarter, and those with fentanyl or an analogue among their drugs; Marion County, which has its own lab, is left out.
il = r(RAW / "in_isp_lab" / "drug_submissions_to_indiana_state_police_laboratories.csv")
il = il[(il.STATE == "IN") & num(il.COUNTY_FIPS).notna() & (il.COUNTY_FIPS != "97")]
il = il.assign(t=pd.to_datetime(il.SUBMIT_DATE, format="%m/%d/%Y"), f=il.DRUG.str.contains("fentan", case=False))
cs = il.groupby("LAB_NUMBER_HASHED").agg(cf=("COUNTY_FIPS", "first"), t=("t", "min"), fent=("f", "any"))
cs = cs[(cs.t >= "2007-01-01") & (cs.t < "2021-01-01")]
cs = cs.assign(place=(18000 + num(cs.cf).astype(int)).astype(str), quarter=cs.t.dt.year.astype(str) + "Q" + cs.t.dt.quarter.astype(str))
lab = cs.groupby(["place", "quarter"]).agg(cases=("fent", "size"), fent=("fent", "sum")).reset_index()
lab.to_csv(OUT / "in_lab.csv", index=False)
p = fr[(fr.st == 18) & (fr.fips != 18097)]
places.append(pd.DataFrame({"source": "INlab", "place": p.fips.astype(str), "state": 18, "arrival": ARR[18],
                            "pop": p.fips.map(mean_pop), "any_interstate": (p.interstate > imin + 1e-9).astype(int),
                            "density": p.interstate, "outcome": "fentanyl lab cases"}))
print(f"Indiana lab: {len(cs)} cases in {lab.place.nunique()} counties, {lab.quarter.min()}..{lab.quarter.max()}")

P = pd.concat(places, ignore_index=True)
P["place"] = P.place.astype(str)
P["dens_z"] = P.groupby("source").density.transform(lambda v: (v - v.mean()) / v.std())
A = pd.concat(annual, ignore_index=True)
keep = A.merge(P[["source", "place"]], on=["source", "place"])
mo = mo.merge(P[["source", "place"]], on=["source", "place"])
P.to_csv(OUT / "places.csv", index=False); keep.to_csv(OUT / "annual.csv", index=False); mo.to_csv(OUT / "monthly.csv", index=False)
s = P.groupby("source").agg(places=("place", "size"), connected=("any_interstate", "sum"), outcome=("outcome", "first"),
                            arrival=("arrival", "first"))
s = s.join(keep.groupby("source").agg(years=("year", lambda v: f"{v.min()}-{v.max()}"), rows=("year", "size")))
s = s.join(mo.groupby("source").agg(months=("month", lambda v: f"{v.min()}..{v.max()}")))
print(s.to_string())
print("unmatched annual rows by source:", A.merge(P[["source", "place"]], on=["source", "place"], how="left", indicator=True)
      .query("_merge == 'left_only'").groupby("source").size().to_dict())
um = A.merge(P[["source", "place"]], on=["source", "place"], how="left", indicator=True)
um = um[um.source.isin(list(ZC) + ["SanDiegoInj"])].assign(out=lambda d: (d._merge == "left_only") * d.lo)
print("share of deaths outside the source's ZIP areas, by year:")
print(um.groupby(["source", "year"]).apply(lambda d: d.out.sum() / max(d.lo.sum(), 1), include_groups=False).unstack(0)
      .loc[2012:2023].round(2).to_string())
