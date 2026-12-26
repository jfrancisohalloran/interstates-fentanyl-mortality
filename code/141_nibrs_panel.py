"""NIBRS county-year counts of drug seizures by suspected drug type, for section 36's national version of the Indiana test (140).
Reads the FBI Crime Data Explorer's state-year incident files (one zip for each state and year, ST-YEAR.zip), joins each suspected
drug to its property, incident and agency, and places the agency in its county: by cde_agencies.csv's primary county FIPS in the
older files, else by agencies.csv's county name and state. Counts
distinct incidents per county, year and drug type (NIBRS codes: D heroin, H other narcotics, E marijuana, U unknown, X over three
types), plus three unions: _ANY (any drug), _NONMJ (any drug other than marijuana, unknown or over three types) and _OPIOID (heroin,
morphine, opium or other narcotics). NIBRS has no fentanyl code; agencies report fentanyl as H, which also holds prescription opioids.
Agencies naming several counties, or none, are left out and counted in the log.
Usage:  python -I code/141_nibrs_panel.py RAW_DIR CENPOP2010 OUT_CSV [YEAR]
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


def table(z, want, cols):
    """The zip member whose name is `want` (any folder, any case), with the needed columns, names lower-cased."""
    m = [n for n in z.namelist() if n.split("/")[-1].lower() == want]
    if not m:
        return None
    d = pd.read_csv(z.open(m[0]), dtype=str, usecols=lambda c: c.strip().lower() in cols, low_memory=False, encoding="latin-1")   # 2023-24 files have stray bytes
    d.columns = [c.strip().lower() for c in d.columns]
    return d


rows, log = [], []
for f in sorted(raw.glob("*-*.zip")):
    st, yr = f.stem.split("-")
    if years and yr not in years:
        continue
    with zipfile.ZipFile(f) as z:
        sd = table(z, "nibrs_suspected_drug.csv", {"property_id", "suspected_drug_type_id"})
        ty = table(z, "nibrs_suspected_drug_type.csv", {"suspected_drug_type_id", "suspected_drug_code", "suspected_drug_name"})
        pr = table(z, "nibrs_property.csv", {"property_id", "incident_id"})
        inc = table(z, "nibrs_incident.csv", {"incident_id", "agency_id"})
        ag = table(z, "agencies.csv", {"agency_id", "county_name", "state_abbr", "agency_type_name"})
        if ag is None:
            ag = table(z, "cde_agencies.csv", {"agency_id", "primary_county", "primary_county_fips", "state_abbr", "agency_type_name"})
    if any(x is None for x in (sd, ty, pr, inc, ag)) or sd.empty:
        log.append(f"{st} {yr}: missing tables or no drugs")
        continue
    ag = ag.drop_duplicates("agency_id")
    if "primary_county_fips" in ag:   # older files carry the county code itself
        cf = pd.to_numeric(ag.primary_county_fips, errors="coerce")
        ag["fips"] = [(int(c) if c >= 1000 else int(stfips[st]) * 1000 + int(c)) if c == c and c > 0 else None for c in cf]   # full FIPS or county part
    else:
        one = ag.county_name.fillna("").str.contains(r"[;,]") | ag.county_name.fillna("").str.strip().isin(["", "NOT SPECIFIED"])
        ag["fips"] = [fips.get((s if isinstance(s, str) and s else st, key(c))) for s, c in zip(ag.get("state_abbr", st), ag.county_name)]
        ag.loc[one, "fips"] = None
    d = (sd.merge(ty, on="suspected_drug_type_id", how="left").merge(pr, on="property_id").merge(inc, on="incident_id")
         .merge(ag[["agency_id", "fips"]], on="agency_id", how="left"))
    lost = d[d.fips.isna()].incident_id.nunique()
    d = d[d.fips.notna()]
    code = d.suspected_drug_code.fillna("?").str.upper()
    for lab, sel in [(None, None), ("_ANY", code.notna()), ("_NONMJ", ~code.isin(["E", "U", "X", "?"])), ("_OPIOID", code.isin(["D", "F", "G", "H"]))]:
        x = d if lab is None else d[sel]
        g = (x.groupby(["fips", "suspected_drug_code", "suspected_drug_name"]) if lab is None else x.groupby(["fips"])).incident_id.nunique().reset_index(name="incidents")
        if lab is not None:
            g["suspected_drug_code"], g["suspected_drug_name"] = lab, lab
        rows.append(g.assign(state=st, year=int(yr)))
    log.append(f"{st} {yr}: {d.incident_id.nunique()} incidents with drugs placed in {d.fips.nunique()} counties; {lost} not placed")
pd.concat(rows, ignore_index=True).astype({"fips": int})[["state", "fips", "year", "suspected_drug_code", "suspected_drug_name", "incidents"]].to_csv(out, index=False)
print("\n".join(log))
