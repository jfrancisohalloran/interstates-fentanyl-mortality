"""Section 42: is the network's possession step local drug availability or highway enforcement? NIBRS agency-year
counts from the FBI Crime Data Explorer's state-year files (one zip for each state and year, ST-YEAR.zip), built as in 150.
  possession incidents   incidents with a drug/narcotic violation (35A) whose criminal activity is possessing (P) or using (U) and not
                         selling (D)
  poss_arr_res, _non, _unk   arrestees charged with 35A in those incidents, by residence status (resident of the reporting agency's
                         jurisdiction, non-resident, unknown)
  poss_loc_home, _road   those incidents at a residence/home (location code 20), or on a highway/road/alley/street/sidewalk or rest area (13, 51)
  equip_inc, equip_arr_res, _non   drug equipment violations (35B): incidents, and arrestees charged with 35B by residence status
  larc_inc, larc_arr_res, _non     larceny (23A-23H): incidents, and arrestees by residence status, the general-policing control
Possession measures are counted for all drugs and within incidents whose suspected drugs include other narcotics (H, fentanyl's code), heroin
(D) or any opioid (D, F, G, H). Months, population, county and agency type as in 150.
Usage:  python -I code/170_nibrs_availability.py RAW_DIR CENPOP2010 OUT_CSV [YEAR]
"""
import re
import sys
import zipfile
from pathlib import Path

import pandas as pd

raw, cenpop, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
years = {sys.argv[4]} if len(sys.argv) > 4 else None
key = lambda s: re.sub(r"[^A-Z]", "", re.sub(r"\bSAINT\b", "ST", str(s).upper()))
cp = pd.read_csv(cenpop, dtype=str, encoding="latin-1")
abbr = {"01": "AL", "02": "AK", "04": "AZ", "05": "AR", "06": "CA", "08": "CO", "09": "CT", "10": "DE", "11": "DC", "12": "FL", "13": "GA",
        "15": "HI", "16": "ID", "17": "IL", "18": "IN", "19": "IA", "20": "KS", "21": "KY", "22": "LA", "23": "ME", "24": "MD", "25": "MA",
        "26": "MI", "27": "MN", "28": "MS", "29": "MO", "30": "MT", "31": "NE", "32": "NV", "33": "NH", "34": "NJ", "35": "NM", "36": "NY",
        "37": "NC", "38": "ND", "39": "OH", "40": "OK", "41": "OR", "42": "PA", "44": "RI", "45": "SC", "46": "SD", "47": "TN", "48": "TX",
        "49": "UT", "50": "VT", "51": "VA", "53": "WA", "54": "WV", "55": "WI", "56": "WY"}
stfips = {v: k for k, v in abbr.items()}
fips = {}
for st, cf, nm in zip(cp.STATEFP, cp.COUNTYFP, cp.COUNAME):
    if st not in abbr:
        continue
    k = key(nm)
    if int(cf) >= 500 and st == "51":   # Virginia's independent cities: "Richmond city" against Richmond County
        k = re.sub("CITY$", "", k) + "CITY"
    fips[(abbr[st], k)] = int(st + cf)
    fips.setdefault((abbr[st], re.sub("(COUNTY|PARISH|BOROUGH|CENSUSAREA|MUNICIPALITY|CITYANDBOROUGH)$", "", k)), int(st + cf))
DRUGS = {"all": None, "H": ["H"], "D": ["D"], "OPI": ["D", "F", "G", "H"]}
LARCENY = {"23A", "23B", "23C", "23D", "23E", "23F", "23G", "23H"}


def table(z, want, cols):
    """The zip member whose name is `want` (any folder, any case), with the needed columns, names lower-cased."""
    m = [n for n in z.namelist() if n.split("/")[-1].lower() == want]
    if not m:
        return None
    d = pd.read_csv(z.open(m[0]), dtype=str, usecols=lambda c: c.strip().lower() in cols, low_memory=False, encoding="latin-1")
    d.columns = [c.strip().lower() for c in d.columns]
    return d.loc[:, ~d.columns.duplicated()]


def county_fips(c, st):
    c = pd.to_numeric(c, errors="coerce")
    return [(int(v) if v >= 1000 else int(stfips[st]) * 1000 + int(v)) if v == v and v > 0 else None for v in c]


primary = {}


def primaries(st):
    if st not in primary:
        primary[st] = {}
        for f in sorted(raw.glob(f"{st}-201[0-5].zip"), reverse=True):
            with zipfile.ZipFile(f) as z:
                ca = table(z, "cde_agencies.csv", {"ori", "primary_county_fips"})
            if ca is not None:
                primary[st] = dict(zip(ca.ori, county_fips(ca.primary_county_fips, st)))
                break
    return primary[st]


def code_of(d, oty):
    """The offense code on a table that carries either offense_code (2021 on) or offense_type_id."""
    if "offense_code" in d:
        return d.offense_code.str.strip().str.upper()
    return d.offense_type_id.map(dict(zip(oty.offense_type_id, oty.offense_code.str.strip().str.upper())))


rows, log = [], []
for f in sorted(raw.glob("*-*.zip")):
    st, yr = f.stem.split("-")
    if years and yr not in years:
        continue
    with zipfile.ZipFile(f) as z:
        off = table(z, "nibrs_offense.csv", {"offense_id", "incident_id", "offense_type_id", "offense_code", "location_id"})
        oty = table(z, "nibrs_offense_type.csv", {"offense_type_id", "offense_code"})
        ca = table(z, "nibrs_criminal_act.csv", {"criminal_act_id", "offense_id"})
        cat = table(z, "nibrs_criminal_act_type.csv", {"criminal_act_id", "criminal_act_code"})
        loc = table(z, "nibrs_location_type.csv", {"location_id", "location_code"})
        arr = table(z, "nibrs_arrestee.csv", {"incident_id", "offense_type_id", "offense_code", "resident_code"})
        inc = table(z, "nibrs_incident.csv", {"incident_id", "agency_id", "nibrs_month_id"})
        mon = table(z, "nibrs_month.csv", {"nibrs_month_id", "agency_id", "month_num", "data_year"})
        sd = table(z, "nibrs_suspected_drug.csv", {"property_id", "suspected_drug_type_id"})
        ty = table(z, "nibrs_suspected_drug_type.csv", {"suspected_drug_type_id", "suspected_drug_code"})
        pr = table(z, "nibrs_property.csv", {"property_id", "incident_id"})
        part = table(z, "agency_participation.csv", {"agency_id", "agency_population"})
        ag = table(z, "agencies.csv", {"agency_id", "ori", "county_name", "agency_type_name", "population"})
        old = ag is None
        if old:
            ag = table(z, "cde_agencies.csv", {"agency_id", "ori", "primary_county_fips", "agency_type_name"})
    if any(x is None for x in (off, ca, cat, loc, arr, inc, mon, ag)) or ("offense_code" not in off and oty is None):
        log.append(f"{st} {yr}: missing tables")
        continue
    ag = ag.drop_duplicates("agency_id")
    if old:
        ag["fips"], ag["multi"] = county_fips(ag.primary_county_fips, st), 0
        if part is not None:
            ag = ag.merge(part.drop_duplicates("agency_id").rename(columns={"agency_population": "population"}), on="agency_id", how="left")
    else:
        cn = ag.county_name.fillna("").str.strip()
        many = cn.str.contains(r"[;,]")
        first = cn.str.split(r"[;,]").str[0].str.strip()
        ag["fips"] = [None if c in ("", "NOT SPECIFIED") else fips.get((st, key(c))) for c in first]
        pc = ag.ori.map(primaries(st))
        ag["multi"] = 0
        ag.loc[many & pc.notna(), "fips"] = pc[many & pc.notna()]
        ag.loc[many, "multi"] = [1 if p == p and p is not None else 2 for p in pc[many]]
    mon = mon[mon.data_year.isna() | (mon.data_year == yr)] if "data_year" in mon else mon
    mi = inc[["agency_id", "nibrs_month_id"]].drop_duplicates().merge(mon[["nibrs_month_id", "month_num"]].drop_duplicates("nibrs_month_id"), on="nibrs_month_id")
    ag = ag.merge(mi.groupby("agency_id").month_num.nunique().rename("months_i"), left_on="agency_id", right_index=True, how="left")
    agency = inc.drop_duplicates("incident_id").set_index("incident_id").agency_id
    off["code"] = code_of(off, oty)
    lc = dict(zip(loc.location_id, loc.location_code.str.strip()))
    off["loc"] = off.location_id.map(lc).fillna("")
    arr["code"] = code_of(arr, oty)
    arr["res"] = arr.resident_code.fillna("").str.strip().str.upper().map({"R": "res", "N": "non"}).fillna("unk")
    # possession incidents: 35A coded possessing or using, not selling
    o35 = off[off.code == "35A"]
    a = ca.merge(cat, on="criminal_act_id").merge(o35[["offense_id", "incident_id"]], on="offense_id")
    acts = a.groupby("incident_id").criminal_act_code.agg(lambda s: set(s.str.strip().str.upper()))
    poss = acts[acts.map(lambda s: bool(s & {"P", "U"}) and "D" not in s)].index
    p35 = o35[o35.incident_id.isin(poss)].drop_duplicates("incident_id")[["incident_id", "loc"]]
    # drugs per incident
    dflag = pd.DataFrame(index=p35.incident_id)
    if sd is not None and ty is not None and pr is not None and not sd.empty:
        dr = sd.merge(ty, on="suspected_drug_type_id").merge(pr, on="property_id")
        dc = dr.suspected_drug_code.str.strip().str.upper()
        dd = pd.DataFrame({"incident_id": dr.incident_id, **{k: dc.isin(v) for k, v in DRUGS.items() if v}}).groupby("incident_id").max()
        dflag = dflag.join(dd, how="left")
    for k, v in DRUGS.items():
        dflag[k] = True if v is None else (dflag[k].eq(True) if k in dflag else False)
    cnt = {}
    p35 = p35.set_index("incident_id").join(dflag)
    p35["agency_id"] = p35.index.map(agency)
    pa = arr[(arr.code == "35A") & arr.incident_id.isin(p35.index)].copy()
    pa["agency_id"] = pa.incident_id.map(agency)
    for dg in DRUGS:
        ids = p35.index[p35[dg]]
        x = p35.loc[ids]
        cnt[f"poss_inc_{dg}"] = x.groupby("agency_id").size()
        cnt[f"poss_loc_home_{dg}"] = x[x["loc"] == "20"].groupby("agency_id").size()
        cnt[f"poss_loc_road_{dg}"] = x[x["loc"].isin(["13", "51"])].groupby("agency_id").size()
        y = pa[pa.incident_id.isin(ids)]
        for r in ("res", "non", "unk"):
            cnt[f"poss_arr_{r}_{dg}"] = y[y.res == r].groupby("agency_id").size()
    e = off[off.code == "35B"].drop_duplicates("incident_id")
    cnt["equip_inc"] = e.incident_id.map(agency).value_counts()
    la = off[off.code.isin(LARCENY)].drop_duplicates("incident_id")
    cnt["larc_inc"] = la.incident_id.map(agency).value_counts()
    for nm, codes in (("equip", {"35B"}), ("larc", LARCENY)):
        y = arr[arr.code.isin(codes)].copy()
        y["agency_id"] = y.incident_id.map(agency)
        for r in ("res", "non", "unk"):
            cnt[f"{nm}_arr_{r}"] = y[y.res == r].groupby("agency_id").size()
    c = pd.DataFrame(cnt).fillna(0).astype(int)
    ag = ag.merge(c, left_on="agency_id", right_index=True, how="left")
    ag[c.columns] = ag[c.columns].fillna(0).astype(int)
    if "population" not in ag:
        ag["population"] = None
    ag = ag.assign(state=st, year=int(yr))
    rows.append(ag[["state", "year", "agency_id", "ori", "agency_type_name", "population", "fips", "multi", "months_i", *c.columns]])
    log.append(f"{st} {yr}: {len(p35)} possession incidents ({(p35['loc'] == '20').sum()} at home, {p35['loc'].isin(['13', '51']).sum()} on roads); "
               f"possession arrestees {len(pa)} ({(pa.res == 'res').mean():.2f} residents); 35B {len(e)}; larceny {len(la)}")
d = pd.concat(rows, ignore_index=True)
d["fips"] = pd.to_numeric(d.fips, errors="coerce").astype("Int64")
d.to_csv(out, index=False)
print("\n".join(log))
