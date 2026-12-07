"""Kentucky drug overdose deaths by county and year, with fentanyl-involved deaths wherever a county table prints them.

Source: the Kentucky Injury Prevention and Research Center (KIPRC, bona fide agent of the Department for Public Health),
whose county tables are also the ones in the Office of Drug Control Policy's annual Overdose Fatality Reports (odcp.ky.gov
refuses scripted requests; two ODCP editions with other public copies are saved for reference and not parsed). All counts
are from the Kentucky Death Certificate Database: underlying cause X40-X44, X60-X64, X85 or Y10-Y14 (all intents), by
county of RESIDENCE (Kentucky residents, wherever they died), except one table by county of death (OCCURRENCE: anyone who
died in Kentucky, 2012-2015). Drug types are multiple-cause codes and overlap: fentanyl is T40.4 plus "fentanyl" in the
cause-of-death text (in the 2000-2015 report the text alone), heroin T40.1, any opioid T40.0-T40.4 or T40.6, any stimulant
T40.5 or T43.6, psychostimulant T43.6, methamphetamine T43.6 plus the text, benzodiazepine T42.4, and "opioid other than
heroin, excl. fentanyl" T40.2-T40.4 without the fentanyl text. Counts of 1-4 print as "<5" and enter as lo = 1, hi = 4.

Editions, by date (years: measures): 2016-05 deaths in Kentucky 2012-15 (all drugs, occurrence); 2016-07 2011-15 (all
drugs, heroin, fentanyl); 2017-08 2012-16 (all drugs, heroin, fentanyl, benzodiazepine, other opioids); 2018-08 2013-17
(all drugs, heroin, fentanyl, benzodiazepine); 2018-11 2011-17 (any opioid) and 2008-17 (all drugs); 2019-06 2014-18 (all
drugs, any opioid, heroin, fentanyl, benzodiazepine, psychostimulant); annual reports 2021-12, 2022-06, 2023-04, 2024-05
(five years each: all drugs, any opioid, any stimulant; from 2023-04 also fentanyl and methamphetamine for the last two
years); 2026-02 county appendix of the 2020-24 report; 2026-06 supplemental workbook of the 2021-25 report (xlsx). No county
table prints fentanyl for 2019 or 2020. Where editions overlap, the CSV keeps the latest edition's figure.

Writes data/raw/state_od/ky/ky_county_year.csv (state_fips, county, fips, year, measure, lo, hi, place_basis, source_file),
one row per county, year, measure and place basis. A county missing from a table counts 0 where the report says absent
counties had no deaths, and is left blank otherwise. Downloads any source missing from data/raw/state_od/ky/ (sha256
checked), and prints each edition's county sums against the statewide totals printed in the same edition.
Usage (repo root):  python -I code/101_pull_ky_od.py
"""
import datetime as dt
import hashlib
import re
import sys
import unicodedata
import urllib.request
from pathlib import Path

import fitz  # PyMuPDF
import openpyxl
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
KY = ROOT / "data" / "raw" / "state_od" / "ky"
K = "https://kiprc.uky.edu/sites/default/files/"
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

# Kentucky's county FIPS codes are 21001, 21003, ... in this order
COUNTIES = ("Adair Allen Anderson Ballard Barren Bath Bell Boone Bourbon Boyd Boyle Bracken Breathitt Breckinridge Bullitt "
            "Butler Caldwell Calloway Campbell Carlisle Carroll Carter Casey Christian Clark Clay Clinton Crittenden "
            "Cumberland Daviess Edmonson Elliott Estill Fayette Fleming Floyd Franklin Fulton Gallatin Garrard Grant Graves "
            "Grayson Green Greenup Hancock Hardin Harlan Harrison Hart Henderson Henry Hickman Hopkins Jackson Jefferson "
            "Jessamine Johnson Kenton Knott Knox Larue Laurel Lawrence Lee Leslie Letcher Lewis Lincoln Livingston Logan "
            "Lyon McCracken McCreary McLean Madison Magoffin Marion Marshall Martin Mason Meade Menifee Mercer Metcalfe "
            "Monroe Montgomery Morgan Muhlenberg Nelson Nicholas Ohio Oldham Owen Owsley Pendleton Perry Pike Powell "
            "Pulaski Robertson Rockcastle Rowan Russell Scott Shelby Simpson Spencer Taylor Todd Trigg Trimble Union "
            "Warren Washington Wayne Webster Whitley Wolfe Woodford").split()
FIPS = {c.lower(): f"21{2 * i + 1:03d}" for i, c in enumerate(COUNTIES)}

# file, URL, sha256, edition date (later editions win), how to read it
SRC = [
    ("Drug-OD-Deaths-that-Occurred-in-Kentucky-2012-2015.pdf", K + "2020-12/Drug-OD-Deaths-that-Occurred-in-Kentucky-2012-2015.pdf",
     "f90e15905dfcf6116844ca49eae9d6c2520564734d3164cfb95a99947fc4e539", "2016-05-31",
     dict(kind="wide", pages=range(1, 5), years=range(2012, 2016), extra=1, place="occurrence")),
    ("OD-deaths-ky-residents-2000-2015.pdf", K + "2020-12/OD-deaths-ky-residents-2000-2015.pdf",
     "dd428b5225c37ef138375c3fd7e8e2e2be3b4eb3012d9ab3af9fe29009f503bb", "2016-07-01",
     dict(kind="wide", pages=range(18, 27), years=range(2011, 2016))),
    ("OD-deaths-by-county-residence-2012-2016.pdf", K + "2020-12/OD-deaths-by-county-residence-2012-2016.pdf",
     "8f44452063536de22c89c455affc82541928fc828770f3871e82ac5cd07947c2", "2017-08-08",
     dict(kind="wide", pages=range(5, 38), years=range(2012, 2017), absent_zero=True)),
    ("KY_OD_DeathsxCounty_2013-2017.pdf", K + "2020-12/KY_OD_DeathsxCounty_2013-2017.pdf",
     "4f5c9529730205eb035814b39418d6198cd9b1aa45cc275210f82ce67e634bd5", "2018-08-13",
     dict(kind="wide", pages=range(5, 25), years=range(2013, 2018), absent_zero=True)),
    ("OpioidResidentsReport.pdf", K + "2020-12/OpioidResidentsReport.pdf",
     "33e9c167003b17b626e3216f393481821c11e2cc1adbd5280eb6fd326221ed2a", "2018-11-26",
     dict(kind="wide", pages=range(2, 8), years=range(2011, 2018), absent_zero=True)),
    ("OverdoseResidentsReport.pdf", K + "2020-12/OverdoseResidentsReport.pdf",
     "6d3c573204b0f5436b5c89ddb5646e9c48df1c0659e7c2ee5783be7fc51238cb", "2018-11-27",
     dict(kind="wide", pages=range(2, 7), years=range(2008, 2018))),
    ("ResidentDeathReport2018.pdf", K + "2020-12/ResidentDeathReport2018.pdf",
     "ab47ef69055e70ad5965f0672edabee4faef5d5618c1d4c9773d64f639715aa2", "2019-06-18",
     dict(kind="block", pages=range(3, 27), years=range(2014, 2019), ncol=6,
          cols={0: "all drugs", 1: "any opioid", 2: "heroin", 3: "fentanyl", 4: "benzodiazepine", 5: "psychostimulant"})),
    ("OD Death Annual Report.pdf", K + "2022-01/OD%20Death%20Annual%20Report.pdf",
     "3f51d31c7f265b630e0b3087251f8a2baf5c9e3348baabe04e1e079708bc7f34", "2021-12-08",
     dict(kind="block", pages=range(17, 47), years=range(2016, 2021), ncol=6,
          cols={0: "all drugs", 1: "any opioid", 2: "any stimulant"})),
    ("KY Drug Overdose Deaths Annual Report 2021.pdf", K + "2022-06/KY%20Drug%20Overdose%20Deaths%20Annual%20Report%202021.pdf",
     "e5030d9674681601aba73e536fec80483f9f06741fd82d30c678d7b415b04425", "2022-06-01",
     dict(kind="block", pages=range(18, 48), years=range(2017, 2022), ncol=6,
          cols={0: "all drugs", 1: "any opioid", 2: "any stimulant"})),
    ("Drug Overdose Deaths Annual Report 2022_final.pdf", K + "2023-06/Drug%20Overdose%20Deaths%20Annual%20Report%202022_final.pdf",
     "10356a06a524a01220bfa1421bd0b4f7f38632b147ecc22c6d536fc417d61383", "2023-04-28",
     dict(kind="block", pages=range(72, 102), years=range(2018, 2023), ncol=6,
          cols={0: "all drugs", 2: "any opioid", 4: "any stimulant"}, two=list(range(25, 33)) + list(range(39, 47)),
          totals="self")),
    ("2023_2019_od2a_overdosemortalityannualreport.pdf", K + "2024-07/2023_2019_od2a_overdosemortalityannualreport.pdf",
     "21bbef7b9520a5f6951dd7086c34e40af662156ffc9d493c28fcd4ec4d258d61", "2024-05-16",
     dict(kind="block", pages=range(72, 102), years=range(2019, 2024), ncol=6,
          cols={0: "all drugs", 2: "any opioid", 4: "any stimulant"}, two=list(range(25, 33)) + list(range(39, 47)),
          totals="self")),
    ("od2a_annualoverdose_deaths_2024_2020.pdf", K + "2026-01/od2a_annualoverdose_deaths_2024_2020.pdf",
     "33afb17bfd8e83422c9716173e6c3cce19c6c8b468fcae01963218a8f7378f24", "2026-01-08", None),
    ("2024_2020_overdose-deaths-annual-report_appendix_acc.pdf", K + "2026-03/2024_2020_overdose-deaths-annual-report_appendix_acc.pdf",
     "e6c39e7a53f5e92f92f8d62256fa90580dc8de1f84290267e228382ca0e08e75", "2026-02-24",
     dict(kind="block", pages=range(21, 51), years=range(2020, 2025), ncol=6,
          cols={0: "all drugs", 2: "any opioid", 4: "any stimulant"}, two=list(range(5, 21)),
          totals="od2a_annualoverdose_deaths_2024_2020.pdf")),
    ("annual-report_drug-overdose-deaths_2021-2025_acc.pdf", K + "2026-06/annual-report_drug-overdose-deaths_2021-2025_acc.pdf",
     "da93a963464c563d530ab2c7e0c04d6ad2a6f2b6af7fee6146a114858916c10a", "2026-06-08", None),
    ("annual-report-supplemental_overdose-deaths_2025_acc.xlsx", K + "2026-06/annual-report-supplemental_overdose-deaths_2025_acc.xlsx",
     "ceaa1b974c0e0b255a2a5fc496dbbee550e9f2c43c9fa435a358e94b7ec6a1f7", "2026-06-08",
     dict(kind="xlsx", totals="annual-report_drug-overdose-deaths_2021-2025_acc.pdf")),
    # ODCP Overdose Fatality Reports from other official hosts; their county tables are KIPRC's (all drugs, residence,
    # one year), superseded by later KIPRC editions, so they are kept for reference only
    ("2018_kentucky_overdose_fatality_report__0.pdf",
     "https://www.justice.gov/d9/press-releases/attachments/2019/07/18/2018_kentucky_overdose_fatality_report__0.pdf",
     "d616658eefa3f3ea7a0ce80d80f89b52c429294826b2dad318af2bf5a26a95f3", "2019-07-18", None),
    ("ODCP Annual Fatality Report 2022.pdf", K + "2023-07/ODCP%20Annual%20Fatality%20Report%202022.pdf",
     "24b3e37c816ceb4ab4e24163d0859e332a723764e5eac983221e8bb75ac0edb8", "2023-05-10", None),
]
DATE = {s[0]: s[3] for s in SRC}

# statewide totals printed in the same edition outside the county tables (file, page, measure, totals by year)
TOTALS = [
    ("OD-deaths-ky-residents-2000-2015.pdf", 7, "all drugs", dict(zip(range(2011, 2016), (1020, 1032, 1003, 1069, 1219)))),
    ("OD-deaths-ky-residents-2000-2015.pdf", 7, "heroin", dict(zip(range(2011, 2016), (42, 129, 201, 228, 289)))),
    ("OD Death Annual Report.pdf", 5, "all drugs", dict(zip(range(2016, 2021), (1386, 1477, 1250, 1316, 1965)))),
    ("OD Death Annual Report.pdf", 5, "any opioid", dict(zip(range(2016, 2021), (960, 1091, 943, 988, 1594)))),
    ("OD Death Annual Report.pdf", 5, "any stimulant", dict(zip(range(2016, 2021), (313, 457, 439, 538, 827)))),
    ("KY Drug Overdose Deaths Annual Report 2021.pdf", 5, "all drugs", dict(zip(range(2017, 2022), (1477, 1250, 1316, 1965, 2251)))),
    ("KY Drug Overdose Deaths Annual Report 2021.pdf", 5, "any opioid", dict(zip(range(2017, 2022), (1091, 943, 988, 1594, 1791)))),
    ("KY Drug Overdose Deaths Annual Report 2021.pdf", 5, "any stimulant", dict(zip(range(2017, 2022), (457, 439, 538, 827, 1148)))),
]
COUNT = re.compile(r"(<5|\d{1,3}(?:,\d{3})+|\d+)[*†^]?")  # a few counts carry a stray marker, e.g. "15*"


def fetch(name, url, sha):
    """The saved file, downloaded first if missing; its sha256 must match the one pinned above."""
    p = KY / name
    if not p.exists():
        KY.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(url, timeout=300) as r:
            b = r.read()
        p.write_bytes(b)
        print(f"downloaded {name}: {len(b)} bytes, {dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ}")
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    if h != sha:
        raise SystemExit(f"{name}: sha256 {h} differs from the pinned {sha}; the publisher may have replaced it")
    return p


def val(x):
    """A printed count as (lo, hi): '<5' is 1-4; anything else unreadable is missing."""
    if isinstance(x, (int, float)) and not isinstance(x, bool):
        return int(x), int(x)
    m = COUNT.fullmatch("" if x is None else str(x).strip())
    if not m:
        return None, None
    return (1, 4) if m.group(1) == "<5" else (int(m.group(1).replace(",", "")),) * 2


def norm(s):
    return unicodedata.normalize("NFKC", s)


# some f-ligatures have no text in the PDFs ("Mago in" is Magoffin), so each name is also known without one of them
KEYS = {c.lower(): c for c in COUNTIES}
KEYS.update({c.lower()[:m.start()] + c.lower()[m.end():]: c for c in COUNTIES
             for lig in ("ffi", "ffl", "ff", "fi", "fl") for m in re.finditer(lig, c.lower())})
assert len(set(KEYS.values())) == len(COUNTIES) and all(KEYS[c.lower()] == c for c in COUNTIES)


def county(s):
    """The county a printed label names, or None."""
    return KEYS.get(re.sub(r"[^a-z]", "", s.lower()))


def yc(w):
    return (w[1] + w[3]) / 2


def words(page):
    return [(w[0], w[1], w[2], w[3], norm(w[4])) for w in page.get_text("words")]


def label_lines(ws, xmax, ytop):
    """Text left of x = xmax and below y = ytop, joined into lines: [(y centre, text)]."""
    lines = []
    for w in sorted((w for w in ws if w[2] < xmax and w[1] > ytop), key=lambda w: (yc(w), w[0])):
        if lines and abs(yc(w) - lines[-1][0]) <= 3:
            lines[-1][1].append(w[4])
        else:
            lines.append([yc(w), [w[4]]])
    return [(y, " ".join(t)) for y, t in lines]


def measure_of(text):
    """The drug type a page's table counts, from its title."""
    for pat, m in ((r"Involving Opioids Other than Heroin", "opioid other than heroin, excl. fentanyl"),
                   (r"Involving Heroin", "heroin"), (r"Involving Fentanyl", "fentanyl"),
                   (r"Involving Benzodiazepines", "benzodiazepine"), (r"Opioid-Involved", "any opioid")):
        if re.search(pat, text):
            return m
    return "all drugs"


def wide(doc, pages, years, extra=0, **_):
    """Tables with one row per county and one column per year (plus, with extra=1, a total column, ignored)."""
    out = []
    for pg in pages:
        t = norm(doc[pg - 1].get_text()).split()
        m = measure_of(" ".join(t))
        i = 0
        while i < len(t):
            lab, j = county(t[i]), i + 1
            if t[i] in ("Total", "All"):
                lab = "TOTAL"
            elif t[i] == "Kentucky" and t[i + 1:i + 2] == ["Total"]:
                lab, j = "TOTAL", i + 2
            elif lab is None and i + 1 < len(t) and not COUNT.fullmatch(t[i + 1]):
                lab, j = county(t[i] + t[i + 1]), i + 2  # a name split where a ligature dropped out
            v = t[j:j + len(years) + extra]
            if lab and len(v) == len(years) + extra and all(COUNT.fullmatch(x) for x in v):
                out += [(m, y, lab, x, pg) for y, x in zip(years, v)]
                i = j + len(v)
            else:
                i += 1
    return out


def block(doc, pages, years, ncol, cols, **_):
    """Tables with a block of rows (one per year) for each county, its name beside the block; read by word positions."""
    out = []
    for pg in pages:
        ws = words(doc[pg - 1])
        hdr = [w for w in ws if w[4] == "Year"]
        if not hdr:
            continue
        yx, top = hdr[0][0], hdr[0][3]
        rows = sorted((w for w in ws if w[1] > top and abs(w[0] - yx) < 25 and re.fullmatch(r"\d{4}", w[4])
                       and int(w[4]) in years), key=lambda w: w[1])
        labels = [(y, "TOTAL" if t == "Kentucky" else county(t)) for y, t in label_lines(ws, yx, top)]
        blocks = []
        for r in rows:
            if int(r[4]) == years[0]:
                blocks.append([])
            blocks[-1].append(r)
        for b in blocks:
            if [int(r[4]) for r in b] != list(years):
                raise SystemExit(f"{doc.name} p{pg}: block of years {[r[4] for r in b]}")
            lab = [c for y, c in labels if c and b[0][1] - 6 <= y <= b[-1][3] + 6]
            if len(lab) != 1:
                raise SystemExit(f"{doc.name} p{pg}: block at y={b[0][1]:.0f} has labels {lab}")
            for r in b:
                v = [w[4] for w in sorted((w for w in ws if w[0] > r[2] and abs(yc(w) - yc(r)) <= 4), key=lambda w: w[0])]
                if len(v) != ncol or not all(COUNT.fullmatch(v[k]) for k in cols):
                    raise SystemExit(f"{doc.name} p{pg}: {lab[0]} {r[4]} reads {v}")
                out += [(m, int(r[4]), lab[0], v[k], pg) for k, m in cols.items()]
    return out


def two_year(doc, pages):
    """Fentanyl and methamphetamine tables (county; rate in each of two years; count in each; percentage change), read by
    word positions: some rates sit off their row in the text stream, and a few rate cells are blank."""
    out = []
    for pg in pages:
        ws = words(doc[pg - 1])
        s = " ".join(w[4] for w in ws)
        m = [k for k in ("fentanyl", "methamphetamine") if re.search(rf"deaths involving {k}", s)]
        hdr = {}
        for w in ws:  # the header line with the four column years: rate, rate, count, count
            if re.fullmatch(r"20\d\d", w[4]):
                hdr.setdefault(round(yc(w)), []).append(w)
        hdr = [sorted(v, key=lambda w: w[0]) for k, v in sorted(hdr.items()) if len(v) >= 4]
        if len(m) != 1 or not hdr:
            raise SystemExit(f"{doc.name} p{pg}: measure {m}, no header years")
        cols = hdr[0][2:4]
        for y, lab in label_lines(ws, hdr[0][0][0], hdr[0][0][3]):
            if not county(lab):
                continue
            for c in cols:
                v = [w for w in ws if abs(yc(w) - y) <= 4 and abs((w[0] + w[2]) / 2 - (c[0] + c[2]) / 2) <= 25]
                if len(v) != 1 or not COUNT.fullmatch(v[0][4]):
                    raise SystemExit(f"{doc.name} p{pg}: {lab} {c[4]} reads {[w[4] for w in v]}")
                out.append((m[0], int(c[4]), county(lab), v[0][4], pg))
    return out


def xlsx(path):
    """KIPRC's supplemental workbook: sheet Counties (2021-2025) and sheets Fentanyl and Methamphetamine (2024-2025)."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    out = []
    for sheet in ("Counties", "Fentanyl", "Methamphetamine"):
        rows = [r for r in wb[sheet].iter_rows(values_only=True)]
        h = next(i for i, r in enumerate(rows) if r[0] == "County")
        cols = [str(c) for c in rows[h]]
        for r in rows[h + 1:]:
            if r[0] is None:
                continue
            if sheet == "Counties":
                for c, m in (("Count, All Drugs", "all drugs"), ("Count, All Opioids", "any opioid"),
                             ("Count, All Stimulants", "any stimulant")):
                    out.append((m, int(r[1]), str(r[0]).strip(), r[cols.index(c)], sheet))
            else:
                for j, c in enumerate(cols):
                    if re.fullmatch(r"\d{4} Count", c):
                        out.append((sheet.lower(), int(c[:4]), str(r[0]).strip(), r[j], sheet))
    return out


def printed_totals(path):
    """Statewide totals in tables 2.1 (all drugs, any opioid, any stimulant), 6.2.1 (fentanyl) and 6.3.1 (methamphetamine)."""
    doc, out = fitz.open(path), []
    for pg in range(doc.page_count):
        s = " ".join(norm(doc[pg].get_text()).split())
        if ". . ." in s:  # contents pages
            continue
        for tab in ("2.1", "6.2.1", "6.3.1"):
            t = re.search(rf"Table {re.escape(tab)}:(.*?)Produced by", s)
            if t and tab == "2.1":
                for y, a, o, st in re.findall(r"\b(20\d\d) ([\d,]+) [\d.]+ ([\d,]+) [\d.]+ ([\d,]+) [\d.]+", t.group(1)):
                    out += [("all drugs", int(y), a), ("any opioid", int(y), o), ("any stimulant", int(y), st)]
            elif t:
                m = "fentanyl" if tab == "6.2.1" else "methamphetamine"
                out += [(m, int(y), n) for y, _, n in re.findall(r"\b(20\d\d) ([\d,]+) ([\d,]+) [\d.]+%", t.group(1))]
    out = pd.DataFrame(out, columns=["measure", "year", "total"]).drop_duplicates()
    if out.duplicated(["measure", "year"]).any() or len(out) != 25:
        raise SystemExit(f"{path.name}: statewide totals read as {out.to_dict('records')}")
    return out.assign(total=out.total.map(lambda x: val(x)[0]))


# read every edition ---------------------------------------------------------------------------------------------------
recs, tots = [], []
for name, url, sha, date, spec in SRC:
    p = fetch(name, url, sha)
    if spec is None:
        continue
    if spec["kind"] == "xlsx":
        got = xlsx(p)
    else:
        doc = fitz.open(p)
        got = (wide if spec["kind"] == "wide" else block)(doc, **spec)
        if "two" in spec:
            got += two_year(doc, spec["two"])
    d = pd.DataFrame(got, columns=["measure", "year", "county", "raw", "where"]).assign(
        source_file=name, place_basis=spec.get("place", "residence"))
    d["county"] = d.county.map(lambda c: c if c == "TOTAL" else county(c) or f"UNKNOWN {c}")
    tot = d[d.county == "TOTAL"].drop_duplicates(["measure", "year", "raw"])  # some print it on every page
    if tot.duplicated(["measure", "year"]).any():
        raise SystemExit(f"{name}: statewide rows disagree {tot.to_dict('records')}")
    d = d[d.county != "TOTAL"]
    dup = d.duplicated(["measure", "year", "county"], keep=False)
    if dup.any():
        raise SystemExit(f"{name}: repeated cells {d[dup].head().to_dict('records')}")
    # a county missing from a table is a zero where the report says "If a county name is absent from this list, no deaths
    # were reported during this period", and a missing cell (blank lo, hi) elsewhere
    have = set(zip(d.measure, d.year, d.county.str.lower()))
    add = [(m, y, c) for m, y in set(zip(d.measure, d.year)) for c in COUNTIES if (m, y, c.lower()) not in have]
    if add:
        d = pd.concat([d, pd.DataFrame(add, columns=["measure", "year", "county"]).assign(
            raw="0" if spec.get("absent_zero") else "", where="absent", source_file=name,
            place_basis=d.place_basis.iloc[0])], ignore_index=True)
        print(f"{name}: {len(add)} cells absent from the tables, entered as {'0' if spec.get('absent_zero') else 'missing'}: "
              + ", ".join(sorted({f'{c} ({m})' for m, y, c in add}))[:300])
    recs.append(d)
    if len(tot):
        tots.append(tot.assign(total=tot.raw.map(lambda x: val(x)[0]))[["source_file", "measure", "year", "total"]])
    if spec.get("totals"):
        f = name if spec["totals"] == "self" else spec["totals"]
        tots.append(printed_totals(KY / f).assign(source_file=name))
    print(f"{name}: {len(d)} cells; " + "; ".join(f"{m} {g.year.min()}-{g.year.max()}" for m, g in d.groupby("measure")))

for name, pg, m, by_year in TOTALS:
    page = norm(fitz.open(KY / name)[pg - 1].get_text()).split()
    for y, n in by_year.items():
        if str(n) not in page and f"{n:,}" not in page:
            raise SystemExit(f"{name} p{pg}: statewide total {n} not found")
    tots.append(pd.DataFrame({"source_file": name, "measure": m, "year": list(by_year), "total": list(by_year.values())}))

d = pd.concat(recs, ignore_index=True)
bad = sorted(set(d.county[d.county.str.startswith("UNKNOWN")]))
if bad:
    raise SystemExit(f"unknown county names {bad}")
d["fips"] = d.county.str.lower().map(FIPS)
d[["lo", "hi"]] = pd.DataFrame(d.raw.map(val).tolist(), index=d.index)
d["edition"] = d.source_file.map(DATE)
odd = d[d.raw.astype(str).str.contains(r"[*†^]$")]
if len(odd):
    print(f"\n{len(odd)} counts printed with a stray marker, read as the count: "
          + "; ".join(f"{r.county} {r.year} {r.measure} '{r.raw}' ({r.source_file} p{r.where})" for r in odd.itertuples()))

# checks: 120 counties, and county sums against the printed statewide total -------------------------------------------
g = d.groupby(["source_file", "place_basis", "measure", "year"]).agg(
    counties=("lo", "count"), lo=("lo", "sum"), hi=("hi", "sum"),
    hidden=("lo", lambda s: ((s == 1) & (d.loc[s.index, "hi"] == 4)).sum()), missing=("lo", lambda s: s.isna().sum()))
g = g.reset_index().merge(pd.concat(tots).drop_duplicates(["source_file", "measure", "year"]),
                          on=["source_file", "measure", "year"], how="left")
g["check"] = "no printed total"
g.loc[g.total.notna(), "check"] = "ok"
g.loc[g.total.notna() & ((g.total < g.lo) | (g.total > g.hi)), "check"] = "MISMATCH"
print("\nCounty sums [lo, hi] against the printed statewide total (each edition, measure and year):")
with pd.option_context("display.width", 200, "display.max_rows", 500):
    print(g.assign(total=g.total.astype("Int64")).to_string(index=False))
short = g[g.counties != 120]
print(f"\n{len(g)} edition-measure-years; {(g.check == 'ok').sum()} ok, {(g.check == 'MISMATCH').sum()} mismatched, "
      f"{(g.check == 'no printed total').sum()} without a printed total; {len(short)} with other than 120 counties")

# the latest edition's figure for each county, year, measure and place basis --------------------------------------------
out = (d.sort_values("edition").drop_duplicates(["fips", "year", "measure", "place_basis"], keep="last")
       .assign(state_fips="21").sort_values(["place_basis", "measure", "fips", "year"]))
out = out[["state_fips", "county", "fips", "year", "measure", "lo", "hi", "place_basis", "source_file"]]
out[["lo", "hi"]] = out[["lo", "hi"]].astype("Int64")
out.to_csv(KY / "ky_county_year.csv", index=False)
hid = (out.lo == 1) & (out.hi == 4)
print(f"\nky_county_year.csv: {len(out)} rows, {out.lo.isna().sum()} missing, {hid.sum()} hidden as <5 "
      f"({hid.mean():.1%}); by measure and place basis:")
print(out.assign(hidden=hid).groupby(["place_basis", "measure"]).agg(years=("year", lambda s: f"{s.min()}-{s.max()}"),
      rows=("year", "size"), hidden=("hidden", "mean")).round(3).to_string())
print("\nEdition (date) behind each residence measure and year:")
with pd.option_context("display.width", 250):
    print(out[out.place_basis == "residence"].groupby(["year", "measure"]).source_file.first().map(DATE).unstack()
          .fillna("").to_string())
