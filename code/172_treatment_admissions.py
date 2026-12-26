"""County treatment admissions before fentanyl (2010-2013 and around), for the pool test (173): did counties
with more people already treated for opioid use see the step at the network's edge? The state sources, under RAW_DIR:
  New York  OASAS admissions by county of PROGRAM location, year, program, service, age and primary substance group (data.ny.gov ngbt-9rwf,
            retired from the portal; the Internet Archive's export of 2023-10-26). Opioid = Heroin + Other Opioids. Calendar years.
  New Jersey  DMHAS Substance Abuse Overview, "Substance Abuse Admissions by County and Primary Drug", NJ resident admissions by county of
            RESIDENCE (the Archive's copies of 2017-02-18). 2010-2012 give "Heroin & Opiates" as one column; 2013 gives Heroin and Other
            Opiates apart (summed here; heroin kept on its own for 2013). Calendar years.
  Minnesota  SUMN.org indicators 685 and 682 (DAANES, Department of Human Services): admissions by county of RESIDENCE and primary substance,
            drugs and alcohol. Opioids is SUMN's group; heroin isn't shown apart. Counts of 1-5 are suppressed: opioid_adm is left empty
            (opioid_suppressed = 1), and all admissions (alcohol plus the drug counts) leaves suppressed cells out, so it's short by at most 5
            per cell (all_suppressed). SUMN's shares aren't used: in some 2009-2010 counties they disagree with the counts. Detox isn't in
            DAANES. SUMN doesn't say whether years are calendar or fiscal.
  Massachusetts  BSAS "Description of Admissions, FY 2014" (the Archive's copy of 2015-03-18): one section per town of RESIDENCE, with Table 1
            "Primary Drug Trend: FY 2005 - FY 2014" (admissions with a known primary drug, and each drug's percent). Opioid = Heroin + All Other
            Opioids. Summed from towns to counties. A suppressed percent (*) counts as 0, so opioid_adm is a floor (opioid_suppressed = towns
            with a * in either opioid column); towns whose total is given only as "0-100" are left out (towns_banded), and banded_share_est
            guesses the share of the county's admissions they hold (the statewide total less the towns with a total, shared equally among
            the banded towns). Counties with every town banded (Dukes, Nantucket) are left empty. State fiscal years (July-June), labelled by
            the year they end.
Writes one row per county and year: state, fips, county, year, year_basis, opioid_adm, heroin_adm (where separate), all_adm,
opioid_suppressed, all_suppressed (MN), towns_banded and banded_share_est (MA), geography, source. Population isn't in any source; join
WONDER's.
Usage (repo root):  python3 -E code/172_treatment_admissions.py RAW_DIR PLACE_LOOKUP_CSV OUT_CSV
"""
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

raw, lookup, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
src = {}
exec(open(Path(__file__).with_name("158_doj_panel.py")).read().split("def lookup")[0], src)   # 158's name normaliser and state codes
norm = src["norm"]
lk = pd.read_csv(lookup, dtype={"fips": str})
cty = lk[lk.kind == "county"].assign(name=lambda d: d.key.str.replace("county:", "", regex=False)).set_index(["state", "name"]).fips
town = lk[(lk.state == "MA") & lk.kind.isin(["place", "cousub"])].drop_duplicates("key").set_index("key").fips   # MA towns lie in one county each


def fips_of(state, name):
    return cty.get((state, norm(name)))


def pdf_text(path):
    return subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, text=True).stdout


rows = []
# New York: county of program location
ny = pd.read_csv(raw / "new_york_admissions.csv")
g = ny.groupby(["Year", "County of Program Location", "Primary Substance Group"]).Admissions.sum().unstack(fill_value=0)
for (y, c), r in g.iterrows():
    rows.append(dict(state="NY", fips=fips_of("NY", c), county=c, year=int(y), year_basis="calendar", opioid_adm=int(r.get("Heroin", 0) + r.get("Other Opioids", 0)),
                     heroin_adm=int(r.get("Heroin", 0)), all_adm=int(r.sum()), geography="program location",
                     source="NYS OASAS admissions (data.ny.gov ngbt-9rwf; Internet Archive 2023-10-26)"))
# New Jersey: county of residence
NJ = ["Atlantic", "Bergen", "Burlington", "Camden", "Cape May", "Cumberland", "Essex", "Gloucester", "Hudson", "Hunterdon", "Mercer", "Middlesex",
      "Monmouth", "Morris", "Ocean", "Passaic", "Salem", "Somerset", "Sussex", "Union", "Warren"]
for y in (2010, 2011, 2012, 2013):
    txt = pdf_text(raw / "new_jersey_admissions" / (f"Statewide_{y}.pdf" if y == 2013 else f"Atlantic_{y}.pdf"))
    part = txt.split("Substance Abuse Admissions by County and Primary Drug")[2]   # the first is the table of contents
    part = part.split("Primary Drug within County")[0]
    for c in NJ:
        m = re.search(rf"^\s*{c}\s+([\d,.\s]+)$", part, re.M)
        n = [float(v.replace(",", "")) for v in m[1].split()]
        if y == 2013:   # Alcohol, Cocaine/Crack, Heroin, Other Opiates, Marijuana, Other, Total: N and % each
            heroin, opi, tot = n[4], n[4] + n[6], n[12]
        else:            # Alcohol, Cocaine, Heroin & Opiates, Marijuana, Other, Total: N and % each
            heroin, opi, tot = None, n[4], n[10]
        rows.append(dict(state="NJ", fips=fips_of("NJ", c), county=c, year=y, year_basis="calendar", opioid_adm=int(opi),
                         heroin_adm=int(heroin) if heroin else None, all_adm=int(tot), geography="residence",
                         source="NJ DMHAS Substance Abuse Overview (Internet Archive 2017-02-18)"))
# Minnesota: county of residence; drugs (685) and alcohol (682), counts only
mn = pd.concat([pd.read_csv(raw / f"minnesota_admissions/sumn_ind{f}_county_1995_2020.csv", dtype=str).assign(Substance=lambda d: d.get("Substance", "Alcohol"))
                for f in ("685_drug_treatment_admissions", "682_alcohol_treatment_admissions")])
mn = mn[(mn.Location != "Minnesota") & (mn.DataFormat == "Number")].assign(n=lambda d: pd.to_numeric(d.Data, errors="coerce"))
for (c, y), d in mn.groupby(["Location", "TimeFrame"]):
    o = d[d.Substance == "Opioids"].iloc[0]
    rows.append(dict(state="MN", fips=fips_of("MN", c), county=c.replace(" County", ""), year=int(y), year_basis="not stated",
                     opioid_adm=None if pd.isna(o.n) else int(o.n), all_adm=int(d.n.sum()), opioid_suppressed=int(o.Data == "*"),
                     all_suppressed=int(d.Data.eq("*").sum()), geography="residence", source="SUMN.org indicators 685 and 682 (MN DHS DAANES), fetched 2026-11-04"))
# Massachusetts: town of residence, summed to counties
pages = pdf_text(raw / "massachusetts_admissions_fy14.pdf").split("\f")
ma, name = [], None
for pg in pages:
    m = re.search(r"Description of Admissions\s+To BSAS Contracted(?:/Licensed)? Programs\s+FY 2014\s*\n\s*(\S[^\n]*?)\s*\n", pg)
    if m:
        name = m[1].replace(" Residents", "")
    if "Primary Drug Trend" not in pg:
        continue
    tab = pg.split("Primary Drug Trend")[1].split("Other includes")[0]
    for r in re.findall(r"^\s+(20\d\d)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$", tab, re.M):
        pct = lambda v: 0.0 if v == "*" else float(v.rstrip("%"))
        tot = None if "-" in r[1] else int(r[1].replace(",", ""))   # "0-100": total withheld
        ma.append(dict(town=name, year=int(r[0]), tot=tot, opi=None if tot is None else tot * (pct(r[3]) + pct(r[5])) / 100,
                       her=None if tot is None else tot * pct(r[5]) / 100, star=int("*" in (r[3], r[5]))))
ma = pd.DataFrame(ma)
st = ma[ma.town == "Massachusetts"].set_index("year")
ALIAS = {"Boxboro": "Boxborough", "Foxboro": "Foxborough", "Gay Head": "Aquinnah", "Lanesboro": "Lanesborough", "Lunenberg": "Lunenburg",
         "Manchester": "Manchester-by-the-Sea", "Middleboro": "Middleborough", "New Marlboro": "New Marlborough", "North Attleboro": "North Attleborough",
         "Northboro": "Northborough", "Shelbourne": "Shelburne", "Southboro": "Southborough", "Tyngsboro": "Tyngsborough", "Westboro": "Westborough",
         "Whatley": "Whately"}   # the report's spellings
ma = ma[ma.town != "Massachusetts"].assign(fips=lambda d: d.town.map(lambda t: town.get(norm(ALIAS.get(t, t)))))
print("MA towns:", ma.town.nunique(), "unmatched:", sorted(ma[ma.fips.isna()].town.unique()))
# the statewide total less the towns with a total, shared equally among the banded towns: a rough size for what banding hides
per_band = (st.tot - ma[ma.tot.notna()].groupby("year").tot.sum()) / ma[ma.tot.isna()].groupby("year").size()
for (f, y), d in ma[ma.fips.notna()].groupby(["fips", "year"]):
    k, nb = d[d.tot.notna()], int(d.tot.isna().sum())
    rows.append(dict(state="MA", fips=f, county=lk[(lk.kind == "county") & (lk.fips == f)].key.iloc[0].replace("county:", "").title(), year=y,
                     year_basis="state fiscal year ending June", opioid_adm=round(k.opi.sum()) if len(k) else None,
                     heroin_adm=round(k.her.sum()) if len(k) else None, all_adm=int(k.tot.sum()) if len(k) else None,
                     opioid_suppressed=int(k.star.sum()), towns_banded=nb,
                     banded_share_est=round(nb * per_band[y] / (k.tot.sum() + nb * per_band[y]), 3) if len(k) else None,
                     geography="residence (towns summed)", source="MA BSAS Description of Admissions FY 2014, Table 1 (Internet Archive 2015-03-18)"))
d = pd.DataFrame(rows)
cov = d[d.state == "MA"].groupby("year")[["opioid_adm", "all_adm"]].sum().join(st[["tot", "opi"]].rename(columns={"tot": "state_all", "opi": "state_opioid"}))
print("MA towns summed against the statewide table:\n", cov.assign(all_share=lambda x: (x.all_adm / x.state_all).round(3),
                                                                   opioid_share=lambda x: (x.opioid_adm / x.state_opioid).round(3)).loc[2009:2014].to_string())
for c in ("opioid_adm", "heroin_adm", "all_adm", "opioid_suppressed", "all_suppressed", "towns_banded"):
    d[c] = d[c].astype("Int64")
d.to_csv(out, index=False)
print(d.groupby(["state", "geography"]).agg(counties=("fips", "nunique"), unmatched=("fips", lambda s: s.isna().sum()), years=("year", lambda s: f"{s.min()}-{s.max()}")).to_string())
x = d[d.year.between(2010, 2013)]
print(x.groupby(["state", "year"]).agg(opioid_adm=("opioid_adm", "sum"), all_adm=("all_adm", "sum"), opioid_suppressed=("opioid_suppressed", "sum"),
                                       towns_banded=("towns_banded", "sum")).to_string())
