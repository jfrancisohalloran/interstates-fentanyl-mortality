"""Published overdose-death tables of four states, as tidy place-by-year counts for section 35's unsuppressed checks:
Massachusetts towns, and Minnesota, Maryland and Ohio counties, read from the state health departments' PDF and Word files.

Sources, all in data/raw/state_od/ST/ (git-ignored; each NOTES.md gives URLs, checksums, definitions and edition changes):
- MA, Department of Public Health: opioid-related overdose deaths (all intents) by city/town of residence (Table 1, MA
  residents) and of death occurrence (Table 2); editions of Feb 2018 (2012-2016, residence only), Feb 2019, Feb 2020,
  Dec 2023 and Jun 2024 (2016-2023). Case definition: a broad ICD-10 list until May 2019, CDC's from Aug 2019.
- MN, Department of Health: drug overdose deaths and synthetic-opioid-involved (T40.4) overdose deaths by county of
  residence; the current 2016-2025 tables and earlier editions back to 2010-2020 (all drugs) and 2011-2021 (synthetic),
  as kept by the Internet Archive.
- MD, Vital Statistics Administration: unintentional drug- and alcohol-related intoxication deaths by jurisdiction of
  occurrence and substance (fentanyl, heroin, any opioid, cocaine, ...); the annual reports for 2017-2023 and the
  quarterly report through March 2026 (full years 2013-2025, 2025 preliminary; its 2026 year-to-date column is dropped).
- OH, Department of Health: unintentional drug overdose deaths by county of residence (no county table by drug); the
  2002-2013 county data and the 2016, 2017 and 2023 annual reports.
Each year of a measure and place basis comes from the latest edition that reports it. Counts are read from word positions
(pdfplumber: the header line's years give the columns, each number goes to the nearest one) or from Word tables. No
table hides small counts, so lo == hi throughout (the interval columns match the suppressed sources). Ids: MA towns get
the 10-digit county-subdivision GEOID by name (ma/st25_ma_cousub2020.txt, Census 2020 codes), counties their FIPS
(data/raw/cb_2015_us_county_20m.zip). Unknown places (MA "Unknown" and "Out of Massachusetts", MN "Unknown County") are
kept as rows with a blank fips; statewide and regional totals are dropped after the checks.
Checks (printed): each edition's places sum to its printed statewide total, year by year; the number of places; how
often overlapping editions disagree.
Writes data/raw/state_od/ST/ST_place_year.csv: state_fips, place, fips, year, measure, lo, hi, place_basis, source_file.
Usage (repo root):  python -I code/102_extract_state_tables.py
"""
import re
import sys
from collections import defaultdict
from pathlib import Path

import docx
import fitz
import pandas as pd
import pdfplumber
import pyogrio

sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[1]
SD = ROOT / "data" / "raw" / "state_od"
COLS = ["state_fips", "place", "fips", "year", "measure", "lo", "hi", "place_basis", "source_file"]
YEAR = re.compile(r"((?:19|20)\d\d)\*?")
NUM = re.compile(r"\d{1,3}(?:,\d{3})+|\d+")


def key(s):
    """Matching key of a place name: lower case, letters, digits and single spaces."""
    return " ".join(re.sub(r"[^a-z0-9 ]", "", re.sub(r"[-/\s]", " ", s.lower())).split())


def printed(s):
    """A label as printed, less dot leaders, stray dots (St. kept), footnote stars and odd apostrophes."""
    s = s.replace("\ufffd", "'").replace("\u2019", "'")
    return " ".join(re.sub(r"(?<!\bS[tT])\.", "", s).replace("*", "").split())


def counties(st):
    """Matching key -> 5-digit FIPS of a state's counties (Maryland's Baltimore city keyed "baltimore city")."""
    c = pyogrio.read_dataframe(ROOT / "data" / "raw" / "cb_2015_us_county_20m.zip", read_geometry=False,
                               columns=["STATEFP", "GEOID", "NAME", "LSAD"])
    c = c[c.STATEFP == st]
    return {key(n) + (" city" if lsad == "25" else ""): g for g, n, lsad in zip(c.GEOID, c.NAME, c.LSAD)}


def canon_for(places, special, alias=None, strip=None):
    """A function label -> (kind, fips) or None: kind is place, unknown (kept, no id), total or region."""
    def canon(label):
        k = key(label)
        if strip and k.endswith(strip):
            k = k[: -len(strip)]
        k = (alias or {}).get(k, k)
        if k in special:
            return special[k], ""
        return ("place", places[k]) if k in places else None
    return canon


# PDF tables from word positions ---------------------------------------------------------------------------------------
def pdf_lines(page, tol):
    """Words grouped into lines (tops within tol pt), left to right; digit runs split inside a word are rejoined."""
    ws = sorted(page.extract_words(x_tolerance=1.5, y_tolerance=2), key=lambda w: (w["top"], w["x0"]))
    lines = []
    for w in ws:
        if lines and w["top"] - lines[-1][0] <= tol:
            lines[-1][1].append(w)
        else:
            lines.append((w["top"], [w]))
    out = []
    for top, line in lines:
        m = []
        for w in sorted(line, key=lambda w: w["x0"]):
            if (m and w["x0"] - m[-1]["x1"] < 1 and re.fullmatch(r"[\d,]+", m[-1]["text"])
                    and re.fullmatch(r"[\d,]+\*?", w["text"])):
                m[-1] = {"text": m[-1]["text"] + w["text"], "x0": m[-1]["x0"], "x1": w["x1"]}
            else:
                m.append({"text": w["text"], "x0": w["x0"], "x1": w["x1"]})
        out.append((top, m))
    return out


def pdf_table(page, canon, drop=(), tol=2.5):
    """Rows (label, kind, fips, {year: count}) of a page's place-by-year table. The header is the line with the most
    years (a repeated year keeps its leftmost column); each number goes to the nearest year column within half a column.
    Labels printed apart from their numbers (Maryland's quarterly report sets them 6.5 pt below, 2.7 pt above the next
    row's; read with tol=1) are paired in order with the number rows that have no label."""
    lines = pdf_lines(page, tol)
    ny = [sum(bool(YEAR.fullmatch(w["text"])) for w in ws) for _, ws in lines]
    if not lines or max(ny) < 3:
        return []
    h = ny.index(max(ny))
    cols = []
    for w in lines[h][1]:
        if YEAR.fullmatch(w["text"]) and int(w["text"][:4]) not in [c[0] for c in cols]:
            cols.append((int(w["text"][:4]), (w["x0"] + w["x1"]) / 2, w["x0"]))
    years = [c[0] for c in cols]
    if years != list(range(years[0], years[-1] + 1)):
        raise ValueError(f"header years {years}")
    half, left = min(b[1] - a[1] for a, b in zip(cols, cols[1:])) / 2, cols[0][2] - 3
    done, labels, numbers = [], [], []
    for _, ws in lines[h + 1:]:
        label = printed(" ".join(w["text"] for w in ws if w["x1"] < left))
        cells = defaultdict(list)
        for w in ws:
            xc = (w["x0"] + w["x1"]) / 2
            j = min(range(len(cols)), key=lambda k: abs(cols[k][1] - xc))
            if w["x1"] >= left and abs(cols[j][1] - xc) <= half:
                cells[cols[j][0]].append(w["text"])
        c = canon(label) if label else None
        full = len(cells) == len(cols)
        numeric = all(len(t) == 1 and NUM.fullmatch(t[0]) for t in cells.values())
        if c is None and not (full and not label):
            if label and full and numeric:
                raise ValueError(f"unknown place {label!r}")
            continue                                    # titles, footnotes, page numbers
        if not numeric:
            raise ValueError(f"{label!r}: {dict(cells)}")
        vals = {y: int(t[0].replace(",", "")) for y, t in cells.items() if y not in drop}
        if c is None:
            numbers.append(vals)
        elif full:
            done.append((label, *c, vals))
        elif not cells:
            labels.append((label, *c))
        else:
            raise ValueError(f"{label!r}: years {sorted(cells)} of {years}")
    if len(labels) != len(numbers):
        raise ValueError(f"{len(labels)} labels without numbers, {len(numbers)} number rows without labels")
    return done + [(*lab, v) for lab, v in zip(labels, numbers)]


def page_texts(path):
    with fitz.open(path) as d:
        return [p.get_text() for p in d]


# Massachusetts ---------------------------------------------------------------------------------------------------------
def ma_canon():
    cs = pd.read_csv(SD / "ma" / "st25_ma_cousub2020.txt", sep="|", dtype=str)
    cs = cs[cs.CLASSFP != "Z9"]
    names = cs.COUSUBNAME.str.replace(r" (Town city|city|town)$", "", regex=True)
    places = dict(zip(names.map(key), cs.STATEFP + cs.COUNTYFP + cs.COUSUBFP))
    assert len(places) == 351
    alias = {"north attleboro": "north attleborough", "manchester": "manchester by the sea"}
    return canon_for(places, {"unknown": "unknown", "out of massachusetts": "unknown", "total": "total"}, alias)


def ma_docx(path, canon):
    """Rows (basis, label, kind, fips, {year: count}) of a DPH city/town Word file (several tables per basis)."""
    out = []
    for t in docx.Document(path).tables:
        rows = [[c.text.strip() for c in r.cells] for r in t.rows]
        yr = lambda c: re.match(r"((?:19|20)\d\d)", c)
        h = next(i for i, r in enumerate(rows) if sum(bool(yr(c)) for c in r[1:]) >= 3)
        basis = "occurrence" if "Occurrence" in rows[h][0] else "residence"
        cols = {j: int(yr(c).group(1)) for j, c in enumerate(rows[h]) if j and yr(c)}
        for r in rows[h + 1:]:
            if not any(r):
                continue
            c = canon(r[0])
            if c is None or any(not NUM.fullmatch(r[j]) for j in cols):
                raise ValueError(f"{path.name}: {r}")
            out.append((basis, printed(r[0]), *c, {y: int(r[j].replace(",", "")) for j, y in cols.items()}))
    return out


def ma_pdf(path, canon):
    out, basis = [], None
    with pdfplumber.open(path) as pdf:
        for page, text in zip(pdf.pages, page_texts(path)):
            if re.search(r"Table\s*2\.\s*Number", text):
                basis = "occurrence"
            elif re.search(r"Table\s*1\.\s*Number", text):
                basis = "residence"
            out += [(basis, *r) for r in pdf_table(page, canon)]
    return out


def massachusetts():
    canon, recs = ma_canon(), []
    eds = ["overdose-deaths-by-citytown-february-2018-0.docx", "Opioid-related-Overdose-Deaths-by-City-Town-February-2019.pdf",
           "opioid-related-overdose-deaths-by-citytown-february-2020-0.docx",
           "opioid-related-overdose-deaths-by-city-or-town-december-2023.pdf",
           "Opioid-related-Overdose-deaths-by-City-or-Town-June-2024.docx"]
    for order, f in enumerate(eds):
        p = SD / "ma" / f
        for basis, label, kind, fips, vals in (ma_docx(p, canon) if f.endswith(".docx") else ma_pdf(p, canon)):
            recs += [(order, f, "any opioid", basis, label, kind, fips, y, n) for y, n in vals.items()]
    return recs


# Minnesota -------------------------------------------------------------------------------------------------------------
def minnesota():
    canon = canon_for(counties("27"), {"unknown county": "unknown", "total": "total", "7 county metro": "region",
                                       "greater mn": "region"}, {"atkin": "aitkin"})
    eds = {"all drugs": ["countytotals_2010-2020_wb20220719143351.pdf", "countytotals_2011-2021_wb20230322141700.pdf",
                         "countytotals_2013-2022_wb20231124132508.pdf", "countytotals_2014-2023_wb20250720062403.pdf",
                         "countytotals_2015-2024_wb20250901002812.pdf", "countytotals.pdf"],
           "synthetic opioid": ["countysyntheticinvolvedtable_2011-2021_wb20230322141711.pdf",
                                "countysyntheticinvolvedtable_2013-2022_wb20240530191549.pdf",
                                "countysyntheticinvolvedtable_2014-2023_wb20250720060204.pdf",
                                "countysyntheticinvolvedtable_2015-2024_wb20250901002812.pdf",
                                "countysyntheticinvolvedtable.pdf"]}
    recs = []
    for measure, files in eds.items():
        for order, f in enumerate(files):
            with pdfplumber.open(SD / "mn" / f) as pdf:
                for page in pdf.pages:
                    for label, kind, fips, vals in pdf_table(page, canon):
                        recs += [(order, f, measure, "residence", label, kind, fips, y, n) for y, n in vals.items()]
    return recs


# Maryland --------------------------------------------------------------------------------------------------------------
MD_MEASURES = [("DRUG- AND ALCOHOL", "all drugs and alcohol"), ("DRUG AND ALCOHOL", "all drugs and alcohol"),
               ("PRESCRIPTION", "prescription opioid"), ("HEROIN", "heroin"), ("FENTANYL", "fentanyl"),
               ("OXYCODONE", "oxycodone"), ("METHADONE", "methadone"), ("COCAINE", "cocaine"),
               ("BENZODIAZEPINE", "benzodiazepine"), ("PHENCYCLIDINE", "phencyclidine"),
               ("METHAMPHETAMINE", "methamphetamine"), ("OPIOID", "any opioid"), ("ALCOHOL", "alcohol")]
MD_TITLE = re.compile(r"TABLE \d+[.:] (?:TOTAL )?NUMBER OF (.+?) INTOXICATION DEATHS BY PLACE OF OCCURRENCE")


def maryland():
    places = counties("24")
    regions = {k: "region" for k in ["northwest area", "baltimore metro area", "national capital area", "southern area",
                                     "eastern shore area"]}
    canon = canon_for(places, {"maryland": "total", **regions}, strip=" county")
    eds = ["Annual_2017_Drug_Intox_Report.pdf", "Annual_2018_Drug_Intox_Report.pdf", "REV_Annual_2019_Drug_Intox_Report.pdf",
           "Annual_2020_Drug_Intox_Report.pdf", "2021_AnnualIntoxDeathReport.pdf", "2022_AnnualIntoxDeathReport.pdf",
           "2023_IntoxAnnualReport_Final.pdf", "Q1_2026_IntoxQuarterlyReport.pdf"]
    recs = []
    for order, f in enumerate(eds):
        p = SD / "md" / f
        drop, tol = ((2026,), 1.0) if f.startswith("Q1_2026") else ((), 2.5)
        with pdfplumber.open(p) as pdf:
            for page, text in zip(pdf.pages, page_texts(p)):
                m = MD_TITLE.search(" ".join(text.upper().split()[:40]))
                if not m:
                    continue
                measure = next(v for k, v in MD_MEASURES if k in m.group(1))
                rows = pdf_table(page, canon, drop, tol)
                if not rows:
                    continue
                got = {r[2] for r in rows if r[1] == "place"}
                if len(got) < 24:                       # 2018 report: places with no deaths left out
                    tot = next(r[3] for r in rows if r[1] == "total")
                    if all(sum(r[3][y] for r in rows if r[1] == "place") == n for y, n in tot.items()):
                        rows += [("(not listed: 0)", "place", g, {y: 0 for y in tot}) for g in sorted(set(places.values()) - got)]
                        print(f"  MD {f} {measure}: {24 - len(got)} jurisdictions not listed; zero, as the listed ones "
                              "sum to the state total")
                    else:
                        raise ValueError(f"{f} {measure}: {len(got)} jurisdictions")
                recs += [(order, f, measure, "occurrence", label, kind, fips, y, n)
                         for label, kind, fips, vals in rows for y, n in vals.items()]
    names = {}                                          # print an omitted jurisdiction's name as other editions do
    for r in recs:
        if r[4] != "(not listed: 0)":
            names[r[6]] = r[4]
    return [r if r[4] != "(not listed: 0)" else (*r[:4], names[r[6]], *r[5:]) for r in recs]


# Ohio ------------------------------------------------------------------------------------------------------------------
def ohio():
    canon = canon_for(counties("39"), {"ohio": "total", "ohio total": "total"})
    eds = ["CountyDrugData2013.pdf", "2016-Ohio-Drug-Overdose-Report-FINAL.pdf", "ODH-2017-Ohio-Drug-Overdose-Report.pdf",
           "2023+Unintentional+Drug+Overdose+Annual+Report_FINAL.pdf"]
    recs = []
    for order, f in enumerate(eds):
        p = SD / "oh" / f
        with pdfplumber.open(p) as pdf:
            for page, text in zip(pdf.pages, page_texts(p)):
                table = re.search(r"by\s+county", text, re.I) and re.search(r"drug\s+overdose\s+deaths", text, re.I)
                if not (table or re.match(r"\s*County\b", text)):   # the 2013 file's continuation pages
                    continue
                for label, kind, fips, vals in pdf_table(page, canon):
                    recs += [(order, f, "all drugs", "residence", label, kind, fips, y, n) for y, n in vals.items()]
    return recs


# checks, latest edition, output ----------------------------------------------------------------------------------------
def finish(st, state_fips, recs, n_places):
    r = pd.DataFrame(recs, columns=["order", "source_file", "measure", "place_basis", "place", "kind", "fips", "year", "n"])
    r["pid"] = r.fips.where(r.fips != "", "?" + r.place.map(key))   # unknown places matched by name
    k = ["order", "source_file", "measure", "place_basis", "year"]
    tot = r[r.kind == "total"].groupby(k).n.agg(["first", "nunique"])
    if (tot["nunique"] > 1).any():
        raise ValueError(f"{st}: a printed total differs between pages")
    pl = r[r.kind.isin(["place", "unknown"])]
    if pl.duplicated(k + ["pid"]).any():
        raise ValueError(f"{st}: a place appears twice in a table:\n{pl[pl.duplicated(k + ['pid'], keep=False)]}")
    # latest edition for each measure, basis and year
    latest = pl.groupby(["measure", "place_basis", "year"]).order.transform("max")
    out = pl[pl.order == latest]
    chk = pl.groupby(k).n.sum().to_frame("sum").join(tot["first"].rename("total"), how="outer").reset_index()
    chk["kept"] = chk.set_index(["order", "measure", "place_basis", "year"]).index.isin(
        out.set_index(["order", "measure", "place_basis", "year"]).index)
    bad = chk[chk["sum"] != chk["total"]].assign(diff=lambda d: d["sum"] - d["total"])
    print(f"{st}: places sum to the printed statewide total in {len(chk) - len(bad)} of {len(chk)} edition-measure-"
          f"basis-years ({chk.kept.sum()} kept in the CSV, {bad.kept.sum()} of them off)")
    if len(bad):
        print(bad.drop(columns="order").to_string(index=False))
    old = pl[pl.order != latest].merge(out[["measure", "place_basis", "year", "pid", "n"]],
                                       on=["measure", "place_basis", "year", "pid"], suffixes=("", "_new"))
    d = old.n != old.n_new
    print(f"{st}: {len(old)} counts in older editions overlap the kept ones; {d.sum()} differ"
          + (f" (by up to {int((old.n - old.n_new).abs().max())})" if d.any() else ""))
    if d.any():
        print(old.assign(differs=d).groupby(["measure", "place_basis", "year"]).differs.agg(["size", "sum"]).rename(
            columns={"size": "overlaps", "sum": "differ"}).query("differ > 0").to_string())
    for (m, b), g in out.groupby(["measure", "place_basis"]):
        n = g[g.fips != ""].groupby("year").fips.nunique()
        yrs = f"{g.year.min()}-{g.year.max()}"
        src = ", ".join(f"{s} ({y.min()}-{y.max()})" for s, y in g.groupby("source_file", sort=False).year)
        flag = "" if (n == n_places).all() else f"  PLACES PER YEAR {n.to_dict()}"
        print(f"{st} {m} by {b}: {yrs}, {g.fips[g.fips != ''].nunique()} places with ids, rows {len(g)}{flag}\n    from {src}")
    out = out.assign(state_fips=state_fips, lo=out.n, hi=out.n).sort_values(
        ["measure", "place_basis", "fips", "place", "year"])
    out[COLS].to_csv(SD / st / f"{st}_place_year.csv", index=False)
    return out


def main():
    jobs = [("ma", "25", massachusetts, 351), ("mn", "27", minnesota, 87), ("md", "24", maryland, 24),
            ("oh", "39", ohio, 88)]
    for st, fips, fn, n in jobs:
        print(f"--- {st}")
        finish(st, fips, fn(), n)
    print("hidden (suppressed) cells: none (a non-numeric year cell would have stopped the run), so lo == hi in every row")


if __name__ == "__main__":
    main()
