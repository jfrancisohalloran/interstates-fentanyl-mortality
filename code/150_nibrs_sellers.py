"""NIBRS agency-year counts of drug/narcotic violations (35A) by type of criminal activity and suspected drug, for section 39b's
seller test (151). Reads the FBI Crime Data Explorer's state-year files (one zip for each state and year, ST-YEAR.zip). Each
35A offense carries up to three types of criminal activity. An incident counts once under each type that any of its 35A
offenses carries:
  sell  D distributing/selling    transport  T transporting/transmitting/importing    possess  P possessing/concealing
  buy   B buying/receiving        use        U using/consuming                        any      any 35A offense
  ponly possessing without selling (P and no D), so that sell / (sell + ponly) is the selling share of incidents that are one or the other
and the same within incidents whose suspected drugs include other narcotics (H, NIBRS's code for fentanyl and prescription opioids), heroin
(D), any opioid (D, F, G, H) or marijuana (E). Per agency and year it also writes:
  population  the population the agency serves (2010-15 agency_participation.csv, the data year's; later agencies.csv)
  months_i    months with a submission holding at least one incident of any offense (the same rule in every year)
  months_t    months in the FBI's month table, which counts zero reports through 2020 and only months with incidents after
  months_fbi  agency_participation.csv's NIBRS months reported (2010-15 only)
  fips, multi the county: through 2015, cde_agencies.csv's primary county; after, agencies.csv's county name. An agency naming several
              counties takes its primary county from the state's 2010-15 files by ORI (multi 1), else the first county named (multi 2).
Usage:  python -I code/150_nibrs_sellers.py RAW_DIR CENPOP2010 OUT_CSV [YEAR]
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
ACTS = {"sell": "D", "transport": "T", "possess": "P", "buy": "B", "use": "U"}
DRUGS = {"all": None, "H": ["H"], "D": ["D"], "OPI": ["D", "F", "G", "H"], "MJ": ["E"]}


def table(z, want, cols):
    """The zip member whose name is `want` (any folder, any case), with the needed columns, names lower-cased."""
    m = [n for n in z.namelist() if n.split("/")[-1].lower() == want]
    if not m:
        return None
    d = pd.read_csv(z.open(m[0]), dtype=str, usecols=lambda c: c.strip().lower() in cols, low_memory=False, encoding="latin-1")   # 2023-24 files have stray bytes
    d.columns = [c.strip().lower() for c in d.columns]
    return d.loc[:, ~d.columns.duplicated()]   # 2016-20 month tables repeat DATA_YEAR


def county_fips(c, st):
    """cde_agencies.csv's primary_county_fips: the full code, or the county part."""
    c = pd.to_numeric(c, errors="coerce")
    return [(int(v) if v >= 1000 else int(stfips[st]) * 1000 + int(v)) if v == v and v > 0 else None for v in c]


primary = {}   # state -> {ORI: primary county FIPS}, from its 2010-15 files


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


rows, log = [], []
for f in sorted(raw.glob("*-*.zip")):
    st, yr = f.stem.split("-")
    if years and yr not in years:
        continue
    with zipfile.ZipFile(f) as z:
        off = table(z, "nibrs_offense.csv", {"offense_id", "incident_id", "offense_type_id", "offense_code"})   # 2021 on: the code itself
        oty = table(z, "nibrs_offense_type.csv", {"offense_type_id", "offense_code"})
        ca = table(z, "nibrs_criminal_act.csv", {"criminal_act_id", "offense_id"})
        cat = table(z, "nibrs_criminal_act_type.csv", {"criminal_act_id", "criminal_act_code"})
        inc = table(z, "nibrs_incident.csv", {"incident_id", "agency_id", "nibrs_month_id"})
        mon = table(z, "nibrs_month.csv", {"nibrs_month_id", "agency_id", "month_num", "data_year"})
        sd = table(z, "nibrs_suspected_drug.csv", {"property_id", "suspected_drug_type_id"})
        ty = table(z, "nibrs_suspected_drug_type.csv", {"suspected_drug_type_id", "suspected_drug_code"})
        pr = table(z, "nibrs_property.csv", {"property_id", "incident_id"})
        part = table(z, "agency_participation.csv", {"agency_id", "agency_population", "nibrs_months_reported"})
        ag = table(z, "agencies.csv", {"agency_id", "ori", "county_name", "agency_type_name", "population"})
        old = ag is None
        if old:
            ag = table(z, "cde_agencies.csv", {"agency_id", "ori", "primary_county_fips", "agency_type_name"})
    if any(x is None for x in (off, ca, cat, inc, mon, ag)) or ("offense_code" not in off and oty is None):
        log.append(f"{st} {yr}: missing tables")
        continue
    ag = ag.drop_duplicates("agency_id")
    if old:
        ag["fips"], ag["multi"] = county_fips(ag.primary_county_fips, st), 0
        if part is not None:
            ag = ag.merge(part.drop_duplicates("agency_id").rename(columns={"agency_population": "population", "nibrs_months_reported": "months_fbi"}), on="agency_id", how="left")
    else:
        cn = ag.county_name.fillna("").str.strip()
        many = cn.str.contains(r"[;,]")
        first = cn.str.split(r"[;,]").str[0].str.strip()
        ag["fips"] = [None if c in ("", "NOT SPECIFIED") else fips.get((st, key(c))) for c in first]
        pc = ag.ori.map(primaries(st))
        ag["multi"] = 0
        ag.loc[many & pc.notna(), "fips"] = pc[many & pc.notna()]
        ag.loc[many, "multi"] = [1 if p == p and p is not None else 2 for p in pc[many]]
    # months: with a submission holding an incident, and in the month table
    mon = mon[mon.data_year.isna() | (mon.data_year == yr)] if "data_year" in mon else mon
    mi = inc[["agency_id", "nibrs_month_id"]].drop_duplicates().merge(mon[["nibrs_month_id", "month_num"]].drop_duplicates("nibrs_month_id"), on="nibrs_month_id")
    ag = (ag.merge(mi.groupby("agency_id").month_num.nunique().rename("months_i"), left_on="agency_id", right_index=True, how="left")
            .merge(mon.groupby("agency_id").month_num.nunique().rename("months_t"), left_on="agency_id", right_index=True, how="left"))
    # 35A incidents and their criminal activities
    o = off if "offense_code" in off else off.merge(oty, on="offense_type_id")
    o = o[o.offense_code.str.strip().str.upper() == "35A"]
    a = ca.merge(cat, on="criminal_act_id").merge(o[["offense_id", "incident_id"]], on="offense_id")
    code = a.criminal_act_code.str.strip().str.upper()
    fl = pd.DataFrame({"incident_id": a.incident_id, **{k: code.eq(v) for k, v in ACTS.items()}}).groupby("incident_id").max()
    x = pd.DataFrame({"incident_id": o.incident_id.unique()}).merge(fl, left_on="incident_id", right_index=True, how="left")
    for k in ACTS:
        x[k] = x[k].eq(True)
    x["ponly"], x["any"] = x.possess & ~x.sell, True
    if sd is not None and ty is not None and pr is not None and not sd.empty:
        dr = sd.merge(ty, on="suspected_drug_type_id").merge(pr, on="property_id")
        dc = dr.suspected_drug_code.str.strip().str.upper()
        dd = pd.DataFrame({"incident_id": dr.incident_id, **{k: dc.isin(v) for k, v in DRUGS.items() if v}}).groupby("incident_id").max()
        x = x.merge(dd, left_on="incident_id", right_index=True, how="left")
    for k, v in DRUGS.items():
        x[k] = True if v is None else (x[k].eq(True) if k in x else False)
    x = x.merge(inc[["incident_id", "agency_id"]].drop_duplicates("incident_id"), on="incident_id")
    cnt = pd.DataFrame({f"{act}_{dg}": (x[act] & x[dg]).astype(int) for dg in DRUGS for act in ["any", "sell", "transport", "possess", "ponly", "buy", "use"]}).groupby(x.agency_id).sum()
    ag = ag.merge(cnt, left_on="agency_id", right_index=True, how="left")
    ag[cnt.columns] = ag[cnt.columns].fillna(0).astype(int)
    for c in ["population", "months_fbi"]:
        if c not in ag:
            ag[c] = None
    ag = ag.assign(state=st, year=int(yr))
    rows.append(ag[["state", "year", "agency_id", "ori", "agency_type_name", "population", "fips", "multi", "months_i", "months_t", "months_fbi", *cnt.columns]])
    log.append(f"{st} {yr}: {len(x)} 35A incidents, {int(x.sell.sum())} selling, {int(x.transport.sum())} transporting, {int(x.possess.sum())} possessing; "
               f"{(ag.months_i == 12).sum()} of {ag.months_i.notna().sum()} reporting agencies with 12 months; {ag.fips.isna().sum()} agencies not placed")
d = pd.concat(rows, ignore_index=True)
d["fips"] = pd.to_numeric(d.fips, errors="coerce").astype("Int64")
d.to_csv(out, index=False)
print("\n".join(log))
