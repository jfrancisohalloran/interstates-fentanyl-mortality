#!/usr/bin/env python3
"""Virginia fentanyl series for the arrival-date validation: Department of Forensic Science (DFS) drug submissions and Office of
the Chief Medical Examiner (OCME) fentanyl deaths. Pull and tidy only; nothing here is compared with the study's own dates.

Usage (from the repo root; any working directory works):
    python -I code/62_pull_virginia.py [--refresh] [--offline] [--skip-maps]
Always run with -I: every PDF, XLSX and HTML file read here is downloaded data and is only parsed.
Needs requests, numpy, openpyxl, PyMuPDF (fitz), Pillow, scipy, geopandas and shapely.
Local input: data/raw/cb_2015_us_county_500k.zip (county outlines, used to read the district maps).
About 5 minutes, nearly all of it reading the maps.

1. FETCH  data/raw/va_dfs/: the annual reports "Drug Cases Submitted to the Virginia Department of
          Forensic Science" (DFS with DCJS), editions CY2014-CY2025 (every edition DCJS lists, plus
          CY2022, linked from no index page), the DFS dashboard's region definitions and two index
          pages. data/raw/va_ocme/: the OCME "Fentanyl" locality x year workbook, the statewide
          quarterly reports and the forensic epidemiology page. Files already present are kept
          (--refresh downloads again). One plain request goes to the publisher with this script's
          user agent; VDH's web firewall refuses scripted requests, so a refused file is taken from
          the Internet Archive's latest capture of the same URL (sources.csv records which). A copy
          saved from a browser at the same path is used as is.
2. DFS    a. court district -> locality appendix and VSP division -> locality appendix, with FIPS;
          b. printed tables: statewide submissions by substance and year (Appendix B) and VSP
             division submissions by year (Appendix A), heroin and illicit synthetic opioids, from
             every edition that prints them (CY2020-CY2025; years 2011-2025);
          c. court district maps. No edition prints counts by court district. The CY2020-CY2025
             editions map each district's submission rate per 100,000 for three years (y-10, y-5,
             y) in seven classes, one of them "0 per 100k". The maps are raster images: each panel
             is aligned to the county outlines (plate carree, fitted per panel) and the fill
             colour inside each district is matched to the legend. Checked against the same year
             read from another edition and against rates read by hand from the DFS dashboard
             (DASHBOARD); panels shown to be wrong in the source are flagged (SOURCE_ERRORS).
3. OCME   fips x year fentanyl deaths from Fentanyl-2.xlsx (2007-2025, and Q1 2026 preliminary).
4. WRITE  tidy CSVs, checks/, README.md and MANIFEST.sha256 in both folders.

Re-runnable: downloads are skipped when present; every tidy file is rebuilt from the local files.
Writes only under data/raw/va_dfs/ and data/raw/va_ocme/.
"""
import argparse
import csv
import datetime as dt
import hashlib
import io
import re
import sys
import time
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

import requests

REPO = Path(__file__).resolve().parent.parent
DFS_DIR = REPO / 'data' / 'raw' / 'va_dfs'
OCME_DIR = REPO / 'data' / 'raw' / 'va_ocme'
COUNTY_ZIP = REPO / 'data' / 'raw' / 'cb_2015_us_county_500k.zip'
UA = 'county-research Virginia pull (academic research script; Python requests)'

# ---------------------------------------------------------------------------------------------
# Sources
# ---------------------------------------------------------------------------------------------
DCJS = 'https://www.dcjs.virginia.gov/sites/dcjs.virginia.gov/files/publications/research/'
DFSU = 'https://dfs.virginia.gov/wp-content/uploads/'
# (local file under va_dfs/, URL, note). cyYYYY = calendar year of the data. The DCJS index lists
# one copy per edition; CY2019, CY2024 and CY2025 are also posted by DFS (see EDITION_FILES).
DFS_SOURCES = [
    ('editions/cy2014_dfs.pdf', DFSU + '2015/07/CY14DfsDataReportSlidesFINAL.pdf', 'CY2014 edition (slides)'),
    ('editions/cy2015_dfs.pdf', DFSU + '2016/09/CY15DfsDataReportSlides.pdf', 'CY2015 edition (slides)'),
    ('editions/cy2016_dfs.pdf', DFSU + '2017/07/CY16DfsDataReport_Final.pdf', 'CY2016 edition (slides)'),
    ('editions/cy2017_dfs.pdf', DFSU + '2018/08/DFS-2017-Drug-Submission-Data-Report.compressed.pdf',
     'CY2017 edition (slides)'),
    ('editions/cy2018_dfs.pdf', DFSU + '2019/11/DFS2018DrugSubmissionDataReport_Final.pdf', 'CY2018 edition (slides)'),
    ('editions/cy2019_dcjs.pdf', DCJS + '2019-dfs-drug-submission-report.pdf', 'CY2019 edition, DCJS copy (used)'),
    ('editions/cy2019_dfs.pdf', DFSU + '2020/11/FINAL_DFS2019DrugSubmissionDataReport.pdf',
     'CY2019 edition, DFS copy (smaller images)'),
    ('editions/cy2020_dfs.pdf', DFSU + '2021/08/DFS2020DrugSubmissionDataReport_web.pdf', 'CY2020 edition'),
    ('editions/cy2021_dfs.pdf', DFSU + '2021DfsDrugReport_web.pdf', 'CY2021 edition'),
    ('editions/cy2022_dcjs.pdf', DCJS + 'drug-cases-submitted-virginia-department-forensic-science-cy-2022.pdf',
     'CY2022 edition (not on the DCJS index page)'),
    ('editions/cy2023_dcjs.pdf', DCJS + 'drug-cases-submitted-virginia-department-forensic-science-cy-2023.pdf',
     'CY2023 edition'),
    ('editions/cy2024_dcjs.pdf',
     DCJS + 'drug-cases-submitted-virginia-department-forensic-science-calendar-year-2024.pdf',
     'CY2024 edition, DCJS copy (used)'),
    ('editions/cy2024_dfs.pdf', DFSU + '2024DfsDrugReport_9-30-1.pdf', 'CY2024 edition, DFS copy (smaller images)'),
    ('editions/cy2025_dcjs.pdf',
     DCJS + 'drug-cases-submitted-virginia-department-forensic-science-calendar-year-2025_0.pdf',
     'CY2025 edition, DCJS copy (used)'),
    ('editions/cy2025_dfs.pdf', DFSU + '2025DfsDrugSubmissionReport_Final.pdf', 'CY2025 edition, DFS copy'),
    ('editions/dfs_submissions_and_regions.pdf', DFSU + 'Submissions-and-Regions.pdf',
     'Seized Drug Dashboard: submission and region definitions (updated 11/4/2024)'),
    ('pages/dcjs_publications-links.html',
     'https://www.dcjs.virginia.gov/criminal-justice-research-center/publications-links', 'DCJS index of editions'),
    ('pages/dfs_seized-drug-dashboard.html', 'https://dfs.virginia.gov/seized-drug-dashboard/',
     'DFS Seized Drug Dashboard page (Power BI embed; no download)'),
]
EDITION_FILES = {2014: 'cy2014_dfs.pdf', 2015: 'cy2015_dfs.pdf', 2016: 'cy2016_dfs.pdf', 2017: 'cy2017_dfs.pdf',
                 2018: 'cy2018_dfs.pdf', 2019: 'cy2019_dcjs.pdf', 2020: 'cy2020_dfs.pdf', 2021: 'cy2021_dfs.pdf',
                 2022: 'cy2022_dcjs.pdf', 2023: 'cy2023_dcjs.pdf', 2024: 'cy2024_dcjs.pdf', 2025: 'cy2025_dcjs.pdf'}
ALT_FILES = {2019: 'cy2019_dfs.pdf', 2024: 'cy2024_dfs.pdf', 2025: 'cy2025_dfs.pdf'}

VDH = 'https://www.vdh.virginia.gov/'
VDHU = VDH + 'content/uploads/sites/18/'
OCME_SOURCES = [
    ('pages/vdh_forensic-epidemiology.html', VDH + 'medical-examiner/forensic-epidemiology/',
     'OCME forensic epidemiology page (links to the tables)'),
    ('source/Fentanyl-2.xlsx', VDHU + 'Fentanyl-2.xlsx', 'locality x year table linked as "Fentanyl"'),
    ('source/Quarterly-Drug-Death-Report-FINAL-Q1-2026-1.pdf', VDHU + 'Quarterly-Drug-Death-Report-FINAL-Q1-2026-1.pdf',
     'current statewide report, Q1 2026 (definitions); optional'),
    ('source/Quarterly-Drug-Death-Report-FINAL-Q3-2025-1.pdf', VDHU + 'Quarterly-Drug-Death-Report-FINAL-Q3-2025-1.pdf',
     'statewide report, Q3 2025, Edition 2025.3 (definitions); optional'),
]
OPTIONAL = {'source/Quarterly-Drug-Death-Report-FINAL-Q1-2026-1.pdf',
            'source/Quarterly-Drug-Death-Report-FINAL-Q3-2025-1.pdf'}
SOURCES_HEADER = ['file', 'url', 'fetched_from', 'fetch_url', 'retrieved_utc', 'http_status', 'content_type',
                  'bytes', 'sha256', 'note']
WAF_MARK = b'The requested URL was rejected'

# Virginia county-equivalents, 5-digit FIPS (Census 2010 names; 51515 Bedford city became part of
# Bedford County on 2013-07-01, 51560 Clifton Forge city part of Alleghany County on 2001-07-01).
VA = {
    '51001': 'Accomack County', '51003': 'Albemarle County', '51005': 'Alleghany County',
    '51007': 'Amelia County', '51009': 'Amherst County', '51011': 'Appomattox County',
    '51013': 'Arlington County', '51015': 'Augusta County', '51017': 'Bath County',
    '51019': 'Bedford County', '51021': 'Bland County', '51023': 'Botetourt County',
    '51025': 'Brunswick County', '51027': 'Buchanan County', '51029': 'Buckingham County',
    '51031': 'Campbell County', '51033': 'Caroline County', '51035': 'Carroll County',
    '51036': 'Charles City County', '51037': 'Charlotte County', '51041': 'Chesterfield County',
    '51043': 'Clarke County', '51045': 'Craig County', '51047': 'Culpeper County',
    '51049': 'Cumberland County', '51051': 'Dickenson County', '51053': 'Dinwiddie County',
    '51057': 'Essex County', '51059': 'Fairfax County', '51061': 'Fauquier County',
    '51063': 'Floyd County', '51065': 'Fluvanna County', '51067': 'Franklin County',
    '51069': 'Frederick County', '51071': 'Giles County', '51073': 'Gloucester County',
    '51075': 'Goochland County', '51077': 'Grayson County', '51079': 'Greene County',
    '51081': 'Greensville County', '51083': 'Halifax County', '51085': 'Hanover County',
    '51087': 'Henrico County', '51089': 'Henry County', '51091': 'Highland County',
    '51093': 'Isle of Wight County', '51095': 'James City County', '51097': 'King and Queen County',
    '51099': 'King George County', '51101': 'King William County', '51103': 'Lancaster County',
    '51105': 'Lee County', '51107': 'Loudoun County', '51109': 'Louisa County',
    '51111': 'Lunenburg County', '51113': 'Madison County', '51115': 'Mathews County',
    '51117': 'Mecklenburg County', '51119': 'Middlesex County', '51121': 'Montgomery County',
    '51125': 'Nelson County', '51127': 'New Kent County', '51131': 'Northampton County',
    '51133': 'Northumberland County', '51135': 'Nottoway County', '51137': 'Orange County',
    '51139': 'Page County', '51141': 'Patrick County', '51143': 'Pittsylvania County',
    '51145': 'Powhatan County', '51147': 'Prince Edward County', '51149': 'Prince George County',
    '51153': 'Prince William County', '51155': 'Pulaski County', '51157': 'Rappahannock County',
    '51159': 'Richmond County', '51161': 'Roanoke County', '51163': 'Rockbridge County',
    '51165': 'Rockingham County', '51167': 'Russell County', '51169': 'Scott County',
    '51171': 'Shenandoah County', '51173': 'Smyth County', '51175': 'Southampton County',
    '51177': 'Spotsylvania County', '51179': 'Stafford County', '51181': 'Surry County',
    '51183': 'Sussex County', '51185': 'Tazewell County', '51187': 'Warren County',
    '51191': 'Washington County', '51193': 'Westmoreland County', '51195': 'Wise County',
    '51197': 'Wythe County', '51199': 'York County', '51510': 'Alexandria City',
    '51515': 'Bedford City', '51520': 'Bristol City', '51530': 'Buena Vista City',
    '51540': 'Charlottesville City', '51550': 'Chesapeake City', '51560': 'Clifton Forge City',
    '51570': 'Colonial Heights City', '51580': 'Covington City', '51590': 'Danville City',
    '51595': 'Emporia City', '51600': 'Fairfax City', '51610': 'Falls Church City',
    '51620': 'Franklin City', '51630': 'Fredericksburg City', '51640': 'Galax City',
    '51650': 'Hampton City', '51660': 'Harrisonburg City', '51670': 'Hopewell City',
    '51678': 'Lexington City', '51680': 'Lynchburg City', '51683': 'Manassas City',
    '51685': 'Manassas Park City', '51690': 'Martinsville City', '51700': 'Newport News City',
    '51710': 'Norfolk City', '51720': 'Norton City', '51730': 'Petersburg City',
    '51735': 'Poquoson City', '51740': 'Portsmouth City', '51750': 'Radford City',
    '51760': 'Richmond City', '51770': 'Roanoke City', '51775': 'Salem City', '51790': 'Staunton City',
    '51800': 'Suffolk City', '51810': 'Virginia Beach City', '51820': 'Waynesboro City',
    '51830': 'Williamsburg City', '51840': 'Winchester City',
}
FORMER = {'51515': ('51019', '2013-07-01', 'Bedford County'), '51560': ('51005', '2001-07-01', 'Alleghany County')}
NAME2FIPS = {v.lower(): k for k, v in VA.items()}
NAME2FIPS['clifton forge'] = '51560'
NAME2FIPS['king & queen county'] = '51097'
CURRENT = sorted(f for f in VA if f not in FORMER)            # the 133 county-equivalents since 2013


def fips_of(name):
    n = re.sub(r'\s+', ' ', name.replace('’', "'")).strip().lower()
    if n not in NAME2FIPS:
        raise ValueError(f'unknown Virginia locality name: {name!r}')
    return NAME2FIPS[n]


DISTRICTS = [str(i) for i in range(1, 32)]
DISTRICTS.insert(2, '2A')                                     # 1, 2, 2A, 3, ..., 31: 32 districts


def norm_district(label):
    """'1st', '01st', '2A', '02A', '10th' -> '1', '2A', '10'."""
    m = re.fullmatch(r'0?(\d{1,2})(st|nd|rd|th)?|0?(2A)', label.strip())
    if not m:
        return None
    d = m.group(3) or str(int(m.group(1)))
    return d if d in DISTRICTS else None


def dkey(d):
    return (int(re.match(r'\d+', d).group()), d)


# ---------------------------------------------------------------------------------------------
# 1. Fetch
# ---------------------------------------------------------------------------------------------
def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def read_sources(folder):
    p = folder / 'sources.csv'
    if not p.exists():
        return {}
    with open(p, newline='', encoding='utf-8') as f:
        return {r['file']: r for r in csv.DictReader(f)}


def looks_right(rel, content):
    """True if the bytes are the kind of file the name promises (not an error or block page)."""
    if rel.endswith('.pdf'):
        return content.startswith(b'%PDF')
    if rel.endswith('.xlsx'):
        return content.startswith(b'PK') and b'[Content_Types].xml' in content[:4096]
    return WAF_MARK not in content and b'<html' in content[:2048].lower()


def wayback_capture(url):
    """Latest Internet Archive capture of url: (timestamp, URL of the bytes as captured) or None."""
    r = requests.get('https://archive.org/wayback/available',
                     params={'url': url, 'timestamp': dt.date.today().strftime('%Y%m%d')},
                     headers={'User-Agent': UA}, timeout=60)
    snap = r.json().get('archived_snapshots', {}).get('closest') if r.ok else None
    if not snap or snap.get('status') != '200':
        return None
    return snap['timestamp'], f"https://web.archive.org/web/{snap['timestamp']}id_/{url}"


def fetch_all(folder, spec, refresh=False, offline=False):
    """Download each (file, url) unless present; rewrite sources.csv; return its rows."""
    old = read_sources(folder)
    rows = []
    for rel, url, note in spec:
        dest = folder / rel
        if dest.exists() and not refresh:
            r = dict(old.get(rel) or {'file': rel, 'url': url, 'fetched_from': 'manual (saved by hand)',
                                      'fetch_url': '', 'retrieved_utc': '', 'http_status': '', 'content_type': ''})
            r.update(bytes=dest.stat().st_size, sha256=sha256(dest), note=note)
            rows.append(r)
            continue
        if offline:
            print(f'  missing (offline): {rel}')
            continue
        got = None
        print(f'  GET {url}')
        try:
            resp = requests.get(url, headers={'User-Agent': UA}, timeout=180)
            if resp.status_code == 200 and looks_right(rel, resp.content):
                got = ('publisher', url, resp)
            else:
                print(f'    refused or not the expected file: HTTP {resp.status_code}, '
                      f'{resp.headers.get("content-type", "")}, {len(resp.content)} bytes')
        except requests.RequestException as e:
            print(f'    failed: {e}')
        if got is None:
            try:
                cap = wayback_capture(url)
            except (requests.RequestException, ValueError) as e:
                cap = None
                print(f'    Internet Archive lookup failed: {e}')
            if cap:
                print(f'    Internet Archive capture {cap[0]}')
                resp = requests.get(cap[1], headers={'User-Agent': UA}, timeout=180)
                if resp.status_code == 200 and looks_right(rel, resp.content):
                    got = (f'Internet Archive capture {cap[0]}', cap[1], resp)
        if got is None:
            print(f'    NOT RETRIEVED: {rel}' + (' (optional)' if rel in OPTIONAL else ''))
            continue
        src, furl, resp = got
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(resp.content)
        rows.append({'file': rel, 'url': url, 'fetched_from': src, 'fetch_url': furl,
                     'retrieved_utc': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
                     'http_status': resp.status_code, 'content_type': resp.headers.get('content-type', ''),
                     'bytes': len(resp.content), 'sha256': hashlib.sha256(resp.content).hexdigest(), 'note': note})
    write_csv(folder / 'sources.csv', SOURCES_HEADER, rows)
    return rows


# ---------------------------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------------------------
def write_csv(path, header, rows):
    """Write rows (dicts) to path; rewrite only if the bytes change. Returns the row count."""
    buf = io.StringIO()
    w = csv.DictWriter(buf, header, lineterminator='\n', extrasaction='raise')
    w.writeheader()
    for r in rows:
        w.writerow({k: ('' if r.get(k) is None else r.get(k)) for k in header})
    data = buf.getvalue().encode('utf-8')
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists() or path.read_bytes() != data:
        path.write_bytes(data)
    return len(rows)


def write_text(path, text):
    data = text.encode('utf-8')
    if not path.exists() or path.read_bytes() != data:
        path.write_bytes(data)


def lines_of(page, ytol=2.0):
    """Words of a PyMuPDF page grouped into lines: list of (y, [(x0, x1, word), ...]) sorted by y, x."""
    ws = sorted(page.get_text('words'), key=lambda w: (w[1], w[0]))
    out = []
    for w in ws:
        if out and abs(w[1] - out[-1][0]) <= ytol:
            out[-1][1].append((w[0], w[2], w[4]))
        else:
            out.append([w[1], [(w[0], w[2], w[4])]])
    return [(y, sorted(ws_)) for y, ws_ in out]


def num(s):
    return int(s.replace(',', ''))


# ---------------------------------------------------------------------------------------------
# 2a. Crosswalks from the appendices
# ---------------------------------------------------------------------------------------------
def parse_district_table(doc):
    """Court district -> locality names from the 'District / Locality' table (5 column groups)."""
    for pno, page in enumerate(doc):
        lines = lines_of(page)
        hdr = [(y, ws) for y, ws in lines if sum(w[2] == 'Locality' for w in ws) >= 4]
        if not hdr:
            continue
        hy, hws = hdr[0]
        groups, cur = [], []
        for x0, x1, w in hws:
            cur.append(x0)
            if w == 'Locality':
                groups.append((min(cur), x0))           # (district column x, locality column x)
                cur = []
        starts = [g[0] for g in groups] + [1e9]
        current = [None] * len(groups)
        pairs = []
        for y, ws in lines:
            if y <= hy + 1 or any(re.match(r'(www\.|CY|Drug|Updated)', w[2]) for w in ws[:1]):
                continue
            per = defaultdict(lambda: ([], []))
            for x0, x1, w in ws:
                g = max(i for i in range(len(groups)) if x0 >= starts[i] - 3) if x0 >= starts[0] - 3 else None
                if g is None:
                    continue
                (per[g][0] if x0 < groups[g][1] - 2 else per[g][1]).append(w)
            for g, (lab, loc) in sorted(per.items()):
                if lab:
                    d = norm_district(' '.join(lab))
                    if d is None:
                        continue                         # page furniture in the label column
                    current[g] = d
                name = ' '.join(loc)
                if not loc or not current[g] or is_furniture(name):
                    continue
                pairs.append((current[g], name, pno + 1))
        return pairs
    return []


def is_furniture(text):
    """Page numbers, URLs and running footers that fall inside a table's columns."""
    return bool(re.fullmatch(r'\d+', text) or re.match(r'(www\.|CY \d{4} Drug Cases|Updated )', text)
                or 'Drug Cases Submitted' in text)


def parse_vsp_table(doc):
    """VSP division -> locality names from the 'Division 1 ... Division 7' table."""
    for pno, page in enumerate(doc):
        lines = lines_of(page)
        hdr = [(y, ws) for y, ws in lines if sum(w[2] == 'Division' for w in ws) >= 7]
        if not hdr:
            continue
        hy, hws = hdr[0]
        divs = [int(hws[i + 1][2]) for i, (x0, x1, w) in enumerate(hws) if w == 'Division']
        # names are left-aligned in each column (the headers are centred, so they cannot give the
        # column edges): split each line into names at gaps > 8 pt, then take the 7 most common
        # left edges as the columns
        names = []
        for y, ws in lines:
            if y <= hy + 1:
                continue
            cur = []
            for x0, x1, w in ws:
                if cur and x0 - cur[-1][1] > 8:
                    names.append((cur[0][0], ' '.join(t[2] for t in cur)))
                    cur = []
                cur.append((x0, x1, w))
            if cur:
                names.append((cur[0][0], ' '.join(t[2] for t in cur)))
        edges = sorted(x for x, n in Counter(round(x) for x, nm in names).most_common(len(divs)))
        pairs = []
        for y, ws in lines:                          # second pass: split each line at the column edges
            if y <= hy + 1 or is_furniture(' '.join(w[2] for w in ws)):
                continue
            per = defaultdict(list)
            for x0, x1, w in ws:
                k = [i for i, e in enumerate(edges) if x0 >= e - 2]
                if k:
                    per[k[-1]].append(w)
            for k, words in sorted(per.items()):
                name = ' '.join(words)
                if not is_furniture(name):
                    pairs.append((divs[k], name, pno + 1))
        return pairs
    return []


def split_names(s):
    s = s.replace('King and Queen', 'King&Queen')
    s = re.sub(r',? and ', ', ', s)
    return [p.strip().replace('King&Queen', 'King and Queen') for p in s.split(', ') if p.strip()]


def parse_definitions(doc):
    """VSP divisions and court ('judicial') districts from the dashboard's Submissions-and-Regions.pdf."""
    t = unicodedata.normalize('NFKC', ' '.join(p.get_text() for p in doc))
    t = re.sub(r'\s+', ' ', re.sub(r'Updated \d+/\d+/\d{4}', ' ', t))
    vsp, dist = [], []
    for m in re.finditer(r'Division (\d) \([^)]*\) \S Serving the Cities of (.+?), along with the counties of (.+?)\.', t):
        vsp += [(int(m.group(1)), n if n.endswith(' City') else n + ' City') for n in split_names(m.group(2))]
        vsp += [(int(m.group(1)), n if n.endswith(' County') else n + ' County') for n in split_names(m.group(3))]
    for m in re.finditer(r'District (\d+A?) \S (.+?)(?= \S District \d| Judicial|$)', t):
        dist += [(m.group(1), n) for n in split_names(m.group(2).strip(' .'))]
    return vsp, dist


def build_crosswalks(docs, defs_doc, checks):
    """Court district and VSP division crosswalks (latest edition), with the edition-by-edition record."""
    seen = defaultdict(list)                         # (district, fips) -> editions listing it
    vseen = defaultdict(list)
    by_ed = {}
    for ed, doc in sorted(docs.items()):
        pairs = parse_district_table(doc)
        if pairs:
            got = {(d, fips_of(n)) for d, n, p in pairs}
            fl = Counter(f for d, f in got)
            dup = [f for f, k in fl.items() if k > 1]
            if dup:
                raise SystemExit(f'CY{ed}: localities in two districts: {dup}')
            by_ed[ed] = (got, pairs[0][2])
            for k in got:
                seen[k].append(ed)
        vp = parse_vsp_table(doc)
        if vp:
            for dv, n, p in vp:
                vseen[(dv, fips_of(n))].append(ed)
    latest = max(by_ed)
    cur, page = by_ed[latest]
    cur_f = {f for d, f in cur}
    missing = [f for f in CURRENT if f not in cur_f]
    if missing:
        raise SystemExit(f'CY{latest} district table misses {missing}')
    rows = []
    for (d, f), eds in sorted(seen.items(), key=lambda kv: (dkey(kv[0][0]), VA[kv[0][1]])):
        if f in FORMER:
            into, when, cname = FORMER[f]
            status = (f'former independent city: part of {cname} ({into}) since {when}; listed separately '
                      f'in the CY{min(eds)}-CY{max(eds)} editions')
        else:
            status = 'current'
            if (d, f) not in cur:
                raise SystemExit(f'{VA[f]} listed in district {d} only in older editions: {eds}')
        rows.append({'court_district': d, 'locality_name': VA[f], 'fips': f,
                     'locality_type': 'independent city' if int(f[2:]) >= 500 else 'county',
                     'status': status, 'editions_listing': f'CY{min(eds)}-CY{max(eds)}'})
    # every current locality must sit in the same district in every edition that lists it
    for f in CURRENT:
        ds = {d for (d, ff) in seen if ff == f}
        if len(ds) != 1:
            raise SystemExit(f'{VA[f]} changes district across editions: {ds}')
    for ed, (got, p) in sorted(by_ed.items()):
        checks.append({'check': f'court district table CY{ed} (page {p})',
                       'value': f'{len({d for d, f in got})} districts, {len(got)} localities',
                       'expected': '32 districts; 133 current localities (+ Bedford City, Clifton Forge in older editions)',
                       'ok': int(len({d for d, f in got}) == 32 and {f for d, f in got} >= set(CURRENT))})
    # the dashboard's definitions (Submissions-and-Regions.pdf, updated 11/4/2024)
    dvsp, ddist = parse_definitions(defs_doc)
    dd = {(d, fips_of(n)) for d, n in ddist}
    cur_now = {(d, f) for d, f in cur if f not in FORMER}
    checks.append({'check': 'court districts: report appendix (CY%d) = dashboard definitions (2024)' % latest,
                   'value': f'{len(dd & cur_now)} pairs agree; only appendix {len(cur_now - dd)}, only definitions '
                            f'{len(dd - cur_now)}', 'expected': '133 agree', 'ok': int(dd == cur_now)})
    dv_def = {fips_of(n): dv for dv, n in dvsp}
    vrows = []
    vlatest = max(e for eds in vseen.values() for e in eds)
    vfirst = min(e for eds in vseen.values() for e in eds)
    in_app = {}
    for (dv, f), eds in vseen.items():
        in_app[f] = (dv, eds)
    disagree = [VA[f] for f, (dv, eds) in in_app.items() if f in dv_def and dv_def[f] != dv]
    for f in sorted(set(in_app) | set(dv_def), key=lambda f: VA[f]):
        if f in in_app:
            dv, eds = in_app[f]
            src = f'report appendix CY{min(eds)}-CY{max(eds)}' + ('; dashboard definitions' if f in dv_def else '')
        else:
            dv, src = dv_def[f], 'dashboard definitions only (missing from the report appendix)'
        status = 'current' if f not in FORMER else \
            f'former independent city: part of {FORMER[f][2]} ({FORMER[f][0]}) since {FORMER[f][1]}'
        vrows.append({'vsp_division': dv, 'locality_name': VA[f], 'fips': f,
                      'locality_type': 'independent city' if int(f[2:]) >= 500 else 'county',
                      'status': status, 'listed_in': src})
    vrows.sort(key=lambda r: (r['vsp_division'], r['locality_name']))
    only_def = [VA[f] for f in dv_def if f not in in_app]
    checks.append({'check': f'VSP divisions: report appendix CY{vfirst}-CY{vlatest} vs dashboard definitions (2024)',
                   'value': f'{len(dv_def)} localities in the definitions; missing from the appendix: '
                            f'{", ".join(only_def) or "none"}; different division: {", ".join(disagree) or "none"}',
                   'expected': 'same division wherever both list a locality',
                   'ok': int(not disagree and {r["fips"] for r in vrows} >= set(CURRENT))})
    fips2d = {r['fips']: r['court_district'] for r in rows}
    return rows, vrows, fips2d, latest


# ---------------------------------------------------------------------------------------------
# 2b. Printed tables: Appendix A (VSP x year) and Appendix B (statewide x year)
# ---------------------------------------------------------------------------------------------
SUBSTANCE = [  # (regex on the printed row label, tidy name)
    (r'Heroin$', 'heroin'),
    (r'Fentanyl$', 'fentanyl'),
    (r'(Fentanyl Analog - )?(p-Fluorofentanyl|Para-Fluorofentanyl)$', 'fentanyl_analog_para_fluorofentanyl'),
    (r'(Fentanyl Analog - )?Acetyl Fentanyl$', 'fentanyl_analog_acetyl_fentanyl'),
    (r'(Fentanyl Analog - )?(FIBF|Fluoro-isobutyryl fentanyl)$', 'fentanyl_analog_fibf'),
    (r'(Fentanyl Analog - )?Furanyl Fentanyl$', 'fentanyl_analog_furanyl_fentanyl'),
    (r'Fentanyl Analog - Other\**$|Other$', 'fentanyl_analog_other_or_other_iso'),
    (r'Nitazenes$', 'nitazenes'),
    (r'Other Illicit Synthetic Opioids\**$', 'other_illicit_synthetic_opioids'),
]


def parse_appendix_b(doc, ed):
    """Statewide opioid rows of Appendix B: list of dicts (substance, label, year, submissions)."""
    out = []
    for pno, page in enumerate(doc):
        lines = lines_of(page)
        if not lines or not any('Appendix B' in ' '.join(w[2] for w in ws) for y, ws in lines[:3]):
            continue
        years, section, iso = None, None, False
        for y, ws in lines:
            words = [w[2] for w in ws]
            text = ' '.join(words)
            m = re.fullmatch(r'(\w[\w ]*?) ((?:CY\d{4} ?)+)', text)
            if m:
                section = m.group(1)
                years = [int(v[2:]) for v in m.group(2).split()]
                iso = False
                continue
            if section != 'Opioids' or years is None:
                continue
            if text == 'Illicit Synthetic Opioids':
                iso = True
                continue
            if text == 'Prescription Opioids':
                section = None
                continue
            vals = []
            while words and re.fullmatch(r'[\d,]+', words[-1]):
                vals.insert(0, words.pop())
            label = ' '.join(words)
            if len(vals) != len(years):
                continue
            # 'Other' under Illicit Synthetic Opioids: in CY2020-2023 it is the last ISO row (other
            # illicit synthetic opioids); 'Other' under Fentanyl Analogs appears as 'Fentanyl Analog -
            # Other' (or, CY2024, 'Other' directly after Furanyl Fentanyl).
            name = None
            for pat, nm in SUBSTANCE:
                if re.fullmatch(pat, label):
                    name = nm
                    break
            if name is None or (name != 'heroin' and not iso):
                continue
            if label == 'Other':
                name = 'fentanyl_analog_other' if ed == 2024 else 'other_illicit_synthetic_opioids'
            elif name == 'fentanyl_analog_other_or_other_iso':
                name = 'fentanyl_analog_other'
            for yr, v in zip(years, vals):
                out.append({'substance': name, 'label_as_printed': label, 'year': yr, 'submissions': num(v),
                            'source_edition': f'CY{ed}', 'source_page': pno + 1})
    return out


def parse_appendix_a(doc, ed):
    """VSP division rows of Appendix A for heroin and illicit synthetic opioids."""
    out = []
    for pno, page in enumerate(doc):
        lines = lines_of(page)
        if not lines or not any('Appendix A' in ' '.join(w[2] for w in ws) for y, ws in lines[:3]):
            continue
        drug, years, prev = None, None, None
        for y, ws in lines:
            text = ' '.join(w[2] for w in ws)
            m = re.fullmatch(r'VSP ((?:CY\d{4} ?)+)', text)
            if m:
                years = [int(v[2:]) for v in m.group(1).split()]
                drug = {'Heroin': 'heroin', 'Illicit Synthetic Opioids': 'illicit_synthetic_opioids'}.get(prev)
                continue
            m = re.fullmatch(r'VSP(\d) ((?:[\d,]+ ?)+)', text)
            if m and drug and years:
                vals = m.group(2).split()
                if len(vals) != len(years):
                    raise SystemExit(f'CY{ed} p{pno + 1}: {text}')
                for yr, v in zip(years, vals):
                    out.append({'vsp_division': int(m.group(1)), 'year': yr, 'drug': drug, 'submissions': num(v),
                                'source_edition': f'CY{ed}', 'source_page': pno + 1})
                continue
            prev = text
    return out


# Hand checks: values read off the rendered pages (not from the text layer) on 2026-10-28.
PRINTED = [
    # (edition, table, row, {year: value})
    (2021, 'B', 'fentanyl', {2012: 10, 2013: 83, 2014: 185, 2015: 429, 2016: 1189, 2017: 1709, 2018: 2355,
                             2019: 2823, 2020: 4645, 2021: 5332}),
    (2020, 'B', 'fentanyl', {2011: 44, 2012: 38, 2013: 111, 2014: 201, 2015: 453, 2016: 1217, 2017: 1735,
                             2018: 2381, 2019: 2844, 2020: 4654}),
    (2025, 'B', 'fentanyl', {2016: 1177, 2017: 1705, 2018: 2346, 2019: 2814, 2020: 4625, 2021: 5295,
                             2022: 5727, 2023: 7087, 2024: 6125, 2025: 4370}),
    (2025, 'B', 'heroin', {2016: 5415, 2017: 5225, 2018: 4626, 2019: 4415, 2020: 3177, 2021: 2149,
                           2022: 1382, 2023: 924, 2024: 1132, 2025: 1094}),
    (2021, 'A', ('illicit_synthetic_opioids', 4), {2012: 1, 2013: 2, 2014: 7, 2015: 4, 2016: 11, 2017: 23,
                                                   2018: 24, 2019: 33, 2020: 126, 2021: 210}),
    (2020, 'A', ('illicit_synthetic_opioids', 1), {2011: 17, 2012: 12, 2013: 19, 2014: 72, 2015: 121,
                                                   2016: 369, 2017: 759, 2018: 671, 2019: 775, 2020: 1277}),
]


# Spot check of the map readings: illicit-synthetic-opioid submission rates per 100,000 by court
# district shown by the DFS Seized Drug Dashboard (Power BI; 'Drug Dashboard' page, Substance =
# Illicit Synthetic Opioids, chart 'Submissions by Court Districts'), read from the rendered page on
# 2026-10-28. A district missing from the chart had no submission (rate 0). The dashboard is updated
# monthly, so it carries later revisions than the older editions.
DASHBOARD = {('illicit_synthetic_opioids', y): v for y, v in {
    2014: {'1': 1.2731, '2A': 2.1703, '2': 0.6642, '3': 4.1321, '4': 2.0293, '5': 3.2658, '6': 0.8824, '7': 5.4537,
           '8': 5.7743, '9': 1.4608, '10': 1.8790, '11': 1.6803, '12': 3.4551, '13': 9.8359, '14': 8.8045,
           '15': 3.7122, '16': 1.4306, '17': 2.0591, '18': 0.6442, '19': 2.1861, '20': 1.1451, '21': 1.1664,
           '22': 2.4493, '23': 2.2913, '24': 1.1584, '25': 3.5470, '26': 8.3112, '27': 1.4700, '28': 0.9556,
           '29': 0.8866, '30': 3.2191, '31': 3.6371},
    2015: {'1': 20.1441, '2A': 0.0, '2': 11.0254, '3': 28.9035, '4': 12.1365, '5': 24.6833, '6': 3.5200, '7': 2.1804,
           '8': 5.7709, '9': 4.3143, '10': 0.0, '11': 5.9111, '12': 7.4145, '13': 11.4712, '14': 10.6012,
           '15': 15.3153, '16': 6.2534, '17': 2.0092, '18': 1.2534, '19': 1.7353, '20': 2.8911, '21': 0.0,
           '22': 0.6166, '23': 7.3095, '24': 2.6981, '25': 2.6666, '26': 7.7321, '27': 1.8462, '28': 0.0,
           '29': 1.8119, '30': 0.0, '31': 3.7944},
    2016: {'1': 51.9783, '2A': 13.1958, '2': 23.1467, '3': 79.0193, '4': 32.7820, '5': 21.2035, '6': 11.5720,
           '7': 22.3777, '8': 24.7287, '9': 11.5012, '10': 3.1774, '11': 8.4718, '12': 32.1685, '13': 37.8926,
           '14': 30.8188, '15': 28.1263, '16': 14.9889, '17': 7.9740, '18': 6.2710, '19': 10.6846, '20': 9.7656,
           '21': 1.1914, '22': 2.4878, '23': 15.5220, '24': 2.3118, '25': 5.3568, '26': 23.3239, '27': 2.5972,
           '28': 0.0, '29': 6.4495, '30': 0.0, '31': 15.6291},
    2017: {'1': 40.7987, '2A': 2.2202, '2': 24.2052, '3': 73.3445, '4': 41.0142, '5': 51.7708, '6': 30.3268,
           '7': 45.5656, '8': 50.4596, '9': 16.3950, '10': 20.4247, '11': 19.4645, '12': 53.7303, '13': 84.3605,
           '14': 66.5855, '15': 50.9924, '16': 28.9690, '17': 17.3678, '18': 9.3331, '19': 18.9333, '20': 19.4728,
           '21': 18.0100, '22': 7.5023, '23': 52.4343, '24': 19.1916, '25': 15.1376, '26': 42.8276, '27': 11.1145,
           '28': 1.9678, '29': 9.3836, '30': 1.1141, '31': 20.0422},
    2018: {'1': 36.4952, '2A': 4.4812, '2': 16.7619, '3': 77.9333, '4': 41.1002, '5': 30.0579, '6': 38.5578,
           '7': 40.8571, '8': 38.3399, '9': 19.1362, '10': 22.4952, '11': 32.0875, '12': 50.0111, '13': 69.6284,
           '14': 51.9889, '15': 53.7976, '16': 26.3801, '17': 16.4389, '18': 5.5883, '19': 16.0611, '20': 19.6393,
           '21': 65.5762, '22': 25.2594, '23': 41.9308, '24': 18.7169, '25': 13.3512, '26': 65.9714, '27': 5.5479,
           '28': 2.9602, '29': 6.6589, '30': 2.2622, '31': 29.9064},
}.items()}
# heroin 2016, the first eight districts (enough to show that the CY2021 heroin map is not heroin 2016)
DASHBOARD[('heroin', 2016)] = {'1': 87.7394, '2A': 26.3916, '2': 48.0570, '3': 179.8729, '4': 93.4893, '5': 71.3207,
                               '6': 43.6176, '7': 64.9500}

# Map panels that do not show what their page says. The CY2021 heroin page: its 2016 and 2021 panels
# put the highest classes in the south-west and Northern Virginia and the lowest in Hampton Roads,
# against the same edition's Appendix A (2016: VSP5 1,250 heroin submissions, VSP4 58), its own text
# ("the highest rate of heroin submissions in 2021 were from VSP 1") and the dashboard (2016: 1st
# district 87.7 per 100k, read as class 2). Its 2011 panel agrees with the 2010 and 2012 heroin maps of
# the CY2020 and CY2022 editions and is kept.
SOURCE_ERRORS = {('CY2021', 'heroin', 2016), ('CY2021', 'heroin', 2021)}
SOURCE_ERROR_NOTE = ('map panel is not heroin: contradicts the same edition\'s VSP heroin counts and the DFS dashboard '
                     '(see README)')
SUSPECT_NOTE = 'same page has two wrong panels (2016, 2021); this panel agrees with the 2010 and 2012 heroin maps'


def flag_source_errors(rows):
    for r in rows:
        key = (r['source_edition'], r['drug'], int(r['year']))
        if key in SOURCE_ERRORS:
            r['confidence'], r['any_submissions'], r['note'] = 'source_error', '', SOURCE_ERROR_NOTE
        elif key[:2] == ('CY2021', 'heroin'):
            r['note'] = SUSPECT_NOTE
        else:
            r.setdefault('note', '')
    return rows


def in_class(rate, r):
    """Does a dashboard rate fall in a map reading's class (bounds as printed, to 2 decimals)?"""
    k = int(r['rate_class'])
    if k == 0:
        return rate == 0
    if rate == 0:
        return False
    lo = float(r['rate_lower'])
    hi = float(r['rate_upper']) if str(r['rate_upper']) != '' else float('inf')
    return (k == 1 or rate >= lo - 0.005) and rate < hi + 0.005


# ---------------------------------------------------------------------------------------------
# 2c. Court district maps
# ---------------------------------------------------------------------------------------------
# Legend fills of the CY2020-CY2025 maps (Office 'Blue, Accent 1' tints), class 0 ('0 per 100k') to 6.
PAL = [(255, 255, 255), (218, 227, 243), (180, 199, 231), (143, 170, 220), (68, 114, 196), (47, 85, 151),
       (32, 56, 100)]
MAP_TITLE = {'heroin': 'Heroin Submissions by Court District, Rate per 100,000',
             'illicit_synthetic_opioids': 'Illicit Synthetic Opioid Submissions by Court District, Rate per 100,000'}


class MapReader:
    """Registers the panels of a district map image to the district outlines and reads the fills."""

    def __init__(self, fips2d):
        import geopandas as gpd
        import numpy as np
        import shapely
        g = gpd.read_file(f'zip://{COUNTY_ZIP}')
        g = g[g.STATEFP == '51'].copy()
        g['district'] = g.GEOID.map(fips2d)
        if g.district.isna().any():
            raise SystemExit(f'counties without a district: {list(g.GEOID[g.district.isna()])}')
        dist = g.dissolve('district')[['geometry']].reset_index().to_crs('EPSG:4269')
        self.names = list(dist.district)
        self.X0, self.Y0, self.X1, self.Y1 = dist.total_bounds
        seg = shapely.segmentize(dist.geometry.boundary.values, (self.X1 - self.X0) / 2500)
        self.pts = shapely.get_coordinates(seg)
        self.polys = []
        for k, geom in enumerate(dist.geometry):
            for poly in getattr(geom, 'geoms', [geom]):
                self.polys.append((k, np.asarray(poly.exterior.coords), [np.asarray(h.coords) for h in poly.interiors]))
        self.np = np

    def masks(self, img, exact):
        np = self.np
        from scipy import ndimage
        f = img.astype(np.float32)
        mx = f.max(axis=2)
        mn = f.min(axis=2)
        black = mx < 70
        darkfill = (mx < 205) & ~black
        whitetxt = (mn > 215) & ndimage.binary_dilation(darkfill, iterations=3)
        text = ndimage.binary_dilation(black | whitetxt, iterations=2)
        gray = (mx - mn < 15) & (mx > 40) & (mx < 215) & ~ndimage.binary_dilation(mx < 40, iterations=3)
        sm = ndimage.gaussian_filter(f, sigma=(0.8, 0.8, 0))
        gx = ndimage.sobel(sm, axis=1)
        gy = ndimage.sobel(sm, axis=0)
        mag = np.sqrt((gx ** 2 + gy ** 2).sum(axis=2))
        lum = sm.mean(axis=2)
        ridge = ndimage.grey_closing(lum, size=(5, 5)) - lum
        edge = ((mag > 60) | ((ridge > 18) & (mx - mn < 30))) & ~text
        best = np.full(mx.shape, 1e9, np.float32)
        cls = np.full(mx.shape, -1, np.int8)
        for k, c in enumerate(PAL):
            d2 = ((f - np.array(c, np.float32)) ** 2).sum(axis=2)
            better = d2 < best
            best[better] = d2[better]
            cls[better] = k
        tol = 4 if exact else 20
        cls[(best > tol ** 2) | text] = -1
        return gray, edge, cls

    def label_image(self, a, c, d, h, w, erode):
        np = self.np
        from PIL import Image, ImageDraw
        from scipy import ndimage
        lab = Image.new('I', (w, h), -1)
        dr = ImageDraw.Draw(lab)
        for k, ext, holes in self.polys:
            dr.polygon([(a * x + c, -a * y + d) for x, y in ext], fill=k)
        for k, ext, holes in self.polys:
            for hc in holes:
                dr.polygon([(a * x + c, -a * y + d) for x, y in hc], fill=-1)
        lab = np.asarray(lab).astype(int)
        e = np.zeros(lab.shape, bool)
        e[:, 1:] |= lab[:, 1:] != lab[:, :-1]
        e[1:, :] |= lab[1:, :] != lab[:-1, :]
        far = ndimage.distance_transform_edt(~e) >= erode
        return np.where(far, lab, -1)

    def read(self, cls, lab):
        np = self.np
        out = {}
        for k, name in enumerate(self.names):
            v = cls[lab == k]
            v = v[v >= 0].astype(int)
            cnt = np.bincount(v, minlength=7) if len(v) else np.zeros(7, int)
            out[name] = cnt
        return out

    def purity(self, cls, lab):
        r = self.read(cls, lab)
        vals = [c.max() / c.sum() for c in r.values() if c.sum() >= 5]
        return float(self.np.mean(vals)) if vals else 0.0

    def chamfer_fit(self, mask, a0, c0, d0):
        np = self.np
        from scipy import ndimage, optimize
        dtr = ndimage.distance_transform_edt(~mask)
        h, w = mask.shape
        P = self.pts

        def f(p):
            a, c, d = p
            px = a * P[:, 0] + c
            py = -a * P[:, 1] + d
            ok = (px >= 0) & (px < w - 1) & (py >= 0) & (py < h - 1)
            v = np.full(len(px), 15.0)
            v[ok] = np.minimum(ndimage.map_coordinates(dtr, [py[ok], px[ok]], order=1), 15)
            return v.mean()
        x0 = np.array([a0, c0, d0])
        cands = [(f(x0), x0)]
        for dc in np.linspace(-0.03, 0.03, 7) * w:
            for dd in np.linspace(-0.05, 0.05, 7) * h:
                x = x0 + [0, dc, dd]
                cands.append((f(x), x))
        cands.sort(key=lambda t: t[0])
        best = None
        for _, x in cands[:3]:
            r = optimize.minimize(f, x, method='Nelder-Mead',
                                  options={'xatol': 1e-6, 'fatol': 1e-6, 'maxiter': 3000, 'maxfev': 6000})
            r = optimize.minimize(f, r.x, method='Nelder-Mead',
                                  options={'xatol': 1e-7, 'fatol': 1e-7, 'maxiter': 3000, 'maxfev': 6000})
            if best is None or r.fun < best.fun:
                best = r
        return best.x, best.fun

    def panels(self, img):
        np = self.np
        H = img.shape[0]
        rows = (img.astype(np.int32).sum(axis=2) < 720).any(axis=1)
        runs, s = [], None
        for i, v in enumerate(list(rows) + [False]):
            if v and s is None:
                s = i
            if not v and s is not None:
                runs.append([s, i])
                s = None
        merged = []
        for r in runs:                                   # close small gaps (labels, leader lines)
            if merged and r[0] - merged[-1][1] < 0.01 * H:
                merged[-1][1] = r[1]
            else:
                merged.append(r)
        return [tuple(r) for r in merged if r[1] - r[0] > 0.05 * H]

    def fit_image(self, img, exact):
        np = self.np
        H, W, _ = img.shape
        gray, edge, cls = self.masks(img, exact)
        nonwhite = img.astype(np.int32).sum(axis=2) < 720
        erode = 2 if W > 1100 else 1
        res = []
        for (r0, r1) in self.panels(img):
            h = r1 - r0
            cols = np.nonzero(nonwhite[r0:r1].any(axis=0))[0]
            a0 = 0.1143 * W                              # px per degree, from the CY2020 and CY2025 fits
            init = (a0, cols.min() - a0 * self.X0, a0 * self.Y1)
            cands = []
            for nm, m in (('gray lines', gray), ('colour edges', edge)):
                if m[r0:r1].sum() < 50:
                    continue
                p, fun = self.chamfer_fit(m[r0:r1], *init)
                lab = self.label_image(*p, h, W, erode)
                cands.append((self.purity(cls[r0:r1], lab), nm, p, fun, lab))
            cands.sort(key=lambda t: -t[0])
            pur, nm, p, fun, lab = cands[0]
            res.append({'rows': (r0, r1), 'p': p, 'method': nm, 'chamfer': fun, 'purity': pur,
                        'counts': self.read(cls[r0:r1], lab)})
        return res


def legend_classes(text):
    """Class bounds from the legend text: [(class, lower, upper, label)] for classes 0-6."""
    t = re.sub(r'\s+', ' ', text)
    ups = sorted({float(v) for v in re.findall(r'Up to ([\d.]+) per ?100k', t)})
    rng = sorted({(float(a), float(b)) for a, b in re.findall(r'([\d.]+) to ([\d.]+) per ?100k', t)})
    over = sorted({float(v) for v in re.findall(r'Over ([\d.]+) per ?100k', t)})
    if len(ups) != 1 or len(rng) != 4 or len(over) != 1 or '0 per 100k' not in t:
        raise SystemExit(f'legend not understood: {ups} {rng} {over}')
    out = [(0, 0.0, 0.0, '0 per 100k'), (1, 0.0, ups[0], f'Up to {ups[0]:g} per 100k')]
    for k, (a, b) in enumerate(rng):
        out.append((k + 2, a, b, f'{a:g} to {b:g} per 100k'))
    out.append((6, over[0], None, f'Over {over[0]:g} per 100k'))
    for (k, lo, hi, _), (k2, lo2, hi2, _) in zip(out[1:-1], out[2:]):
        if abs(lo2 - hi) > 0.0101:
            raise SystemExit(f'legend classes not contiguous: {out}')
    return out


def legend_fills(page):
    """Fill colours of the legend swatches (small filled squares on the page, inside the page)."""
    fills = set()
    for d in page.get_drawings():
        f, r = d.get('fill'), d['rect']
        if f is None or not (8 < r.width < 30 and 8 < r.height < 30) or r.x0 < 0 or r.x1 > page.rect.width:
            continue
        fills.add(tuple(round(v * 255) for v in f[:3]))
    return fills


def read_maps(docs, fips2d, checks, overlay_dir):
    """All district map readings (long format) and the per-panel diagnostics."""
    import fitz  # noqa: F401  (documents are already open)
    import numpy as np
    from PIL import Image, ImageDraw
    reader = MapReader(fips2d)
    rows, panels = [], []
    overlay_dir.mkdir(parents=True, exist_ok=True)
    for ed in sorted(docs):
        if ed < 2020:
            continue
        doc = docs[ed]
        for drug, title in MAP_TITLE.items():
            pages = [i for i, p in enumerate(doc) if title in re.sub(r'\s+', ' ', p.get_text())]
            if len(pages) != 1:
                raise SystemExit(f'CY{ed} {drug}: map page not found ({pages})')
            page = doc[pages[0]]
            text = page.get_text()
            classes = legend_classes(text)
            fills = legend_fills(page)
            pal_ok = all(any(max(abs(a - b) for a, b in zip(c, f)) <= 3 for f in fills) for c in PAL)
            checks.append({'check': f'CY{ed} {drug} map legend fills = palette', 'value': len(fills),
                           'expected': 'all 7 classes', 'ok': int(pal_ok)})
            if not pal_ok:
                raise SystemExit(f'CY{ed} {drug}: legend colours differ from the palette: {sorted(fills)}')
            # panel years and statewide rates, with their vertical position on the page
            words = page.get_text('words')
            labels = []
            for i, w in enumerate(words[:-2]):           # 'CY 2015' panel labels, not the 'CY 2025 Drug ...' footer
                if w[4] == 'CY' and re.fullmatch(r'20\d\d', words[i + 1][4]) and words[i + 2][4] != 'Drug':
                    labels.append((w[1], int(words[i + 1][4])))
            rates = [(w[1], float(words[i + 2][4])) for i, w in enumerate(words[:-2])
                     if w[4] == 'Statewide' and words[i + 1][4] == 'Rate:']
            if len(labels) != 3 or len(rates) != 3 or [y for _, y in sorted(labels)] != [ed - 10, ed - 5, ed]:
                raise SystemExit(f'CY{ed} {drug}: panel labels {labels} rates {rates}')
            big = max(page.get_images(full=True), key=lambda im: im[2] * im[3])
            x = doc.extract_image(big[0])
            img = np.asarray(Image.open(io.BytesIO(x['image'])).convert('RGB'))
            rect = page.get_image_rects(big[0])[0]
            t0 = time.time()
            res = reader.fit_image(img, exact=(x['ext'] == 'png'))
            if len(res) != 3:
                raise SystemExit(f'CY{ed} {drug}: {len(res)} map panels found')
            H, W, _ = img.shape
            over = Image.fromarray(img.copy())
            dr = ImageDraw.Draw(over)
            for pi, r in enumerate(res):
                r0, r1 = r['rows']
                ymid = rect.y0 + (r0 + r1) / 2 * rect.height / H
                ytop = rect.y0 + r0 * rect.height / H
                ybot = rect.y0 + r1 * rect.height / H
                # the year label nearest the panel's vertical extent
                lab_y, year = min(labels, key=lambda t: 0 if ytop - 30 <= t[0] <= ybot else abs(t[0] - ymid))
                st_rate = min(rates, key=lambda t: abs(t[0] - lab_y))[1]
                if sorted(labels).index((lab_y, year)) != pi:
                    raise SystemExit(f'CY{ed} {drug}: panel order differs from the year labels')
                a, c, d = r['p']
                panels.append({'source_edition': f'CY{ed}', 'drug': drug, 'year': year, 'page': pages[0] + 1,
                               'image_px': f'{W}x{H}', 'image_format': x['ext'], 'panel_rows': f'{r0}-{r1}',
                               'fit_on': r['method'], 'px_per_degree': round(a, 3),
                               'mean_boundary_distance_px': round(r['chamfer'], 3),
                               'mean_district_purity': round(r['purity'], 4), 'statewide_rate': st_rate})
                for xx, yy in np.c_[a * reader.pts[:, 0] + c, -a * reader.pts[:, 1] + d + r0][::2]:
                    dr.point((xx, yy), fill=(255, 0, 0))
                for name, cnt in r['counts'].items():
                    n = int(cnt.sum())
                    top = int(cnt.argmax()) if n else -1
                    share = cnt[top] / n if n else 0.0
                    nonwhite_share = 1 - cnt[0] / n if n else 0.0
                    if n >= 25 and share >= 0.85 and not (top == 0 and nonwhite_share >= 0.1):
                        conf = 'ok'
                    elif n >= 5 and share >= 0.5:
                        conf = 'low'
                    else:
                        conf = 'unreadable'
                    k = top if conf != 'unreadable' else None
                    cl = classes[k] if k is not None else None
                    rows.append({'court_district': name, 'year': year, 'drug': drug,
                                 'rate_class': k if k is not None else '',
                                 'rate_lower': '' if cl is None else cl[1],
                                 'rate_upper': '' if cl is None or cl[2] is None else cl[2],
                                 'class_label': '' if cl is None else cl[3],
                                 'any_submissions': '' if k is None else int(k > 0),
                                 'statewide_rate': st_rate, 'source_edition': f'CY{ed}',
                                 'source_page': pages[0] + 1, 'n_pixels': n, 'class_share': round(share, 3),
                                 'confidence': conf})
            small = over.resize((W // 2, H // 2)) if W > 1500 else over
            small.save(overlay_dir / f'cy{ed}_{drug}.jpg', quality=82)
            print(f'    CY{ed} {drug}: {W}x{H} {x["ext"]}, {time.time() - t0:.0f}s, purity '
                  + ' '.join(f'{p["mean_district_purity"]:.3f}' for p in panels[-3:]))
    return rows, panels


# ---------------------------------------------------------------------------------------------
# 3. OCME workbook
# ---------------------------------------------------------------------------------------------
def parse_ocme(path, checks):
    import openpyxl
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    ws = wb.worksheets[0]
    grid = [list(r) for r in ws.iter_rows(values_only=True)]
    title = grid[0][0]
    hi = next(i for i, r in enumerate(grid) if r[0] == 'Locality of Injury')
    head, sub = grid[hi], grid[hi + 1]
    cols = []                                          # (column index, year, period, rate column or None)
    for j, v in enumerate(head):
        s = str(v).strip() if v is not None else ''
        if re.fullmatch(r'20\d\d', s):
            if sub[j] != 'n' or sub[j + 1] != 'rate':
                raise SystemExit(f'OCME: unexpected sub-header at column {j}')
            cols.append((j, int(s), 'full year', j + 1))
        elif re.match(r'Q1 2026', s):
            cols.append((j, 2026, 'Q1 (Jan-Mar), preliminary', None))
        elif s.startswith('TOTAL'):
            tot_col = j
    years = [y for _, y, p, _ in cols if p == 'full year']
    if years != list(range(2007, max(years) + 1)):
        raise SystemExit(f'OCME: years {years}')
    out, total, notes = [], None, []
    for r in grid[hi + 2:]:
        name = r[0]
        if name is None:
            continue
        name = str(name).strip()
        if name.startswith('*'):
            notes.append(name)
            continue
        if name == 'TOTAL':
            total = r
            continue
        if name in ('Out of State', 'Unknown'):
            fips, note = '', 'locality of injury outside Virginia' if name == 'Out of State' else 'locality of injury unknown'
        else:
            fips = fips_of(name)
            note = ''
        rowsum = 0
        for j, yr, period, rj in cols:
            v = r[j]
            rate = r[rj] if rj is not None else None
            n_note = note
            if v == '**':
                n, n_note = None, 'combined with Bedford County (51019) from 2014 (source note)'
            else:
                n = int(v)
                if period == 'full year':
                    rowsum += n
            out.append({'fips': fips, 'locality_name': name, 'year': yr, 'period': period, 'fentanyl_deaths': n,
                        'rate_per_100k': '' if rate in (None, 'ND', '**') else round(float(rate), 4),
                        'preliminary': int(period != 'full year'), 'note': n_note})
        if r[tot_col] != rowsum:
            raise SystemExit(f'OCME: {name} total {r[tot_col]} != sum {rowsum}')
    # totals: every year's TOTAL equals the sum over rows
    for j, yr, period, rj in cols:
        s = sum(o['fentanyl_deaths'] or 0 for o in out if o['year'] == yr and o['period'] == period)
        checks.append({'check': f'OCME {yr} {period}: sum of rows = TOTAL row', 'value': s,
                       'expected': total[j], 'ok': int(s == total[j])})
    got = {o['fips'] for o in out if o['fips']}
    checks.append({'check': 'OCME localities', 'value': f'{len(got)} FIPS (incl. 51515 Bedford City)',
                   'expected': '133 current + 51515', 'ok': int(got == set(CURRENT) | {'51515'})})
    totals = {yr: total[j] for j, yr, p, rj in cols}
    for yr, v in OCME_Q3_2025_PRINTED.items():
        checks.append({'check': f'OCME {yr} statewide total = Q3 2025 report (Edition 2025.3, p.23)', 'value': totals[yr],
                       'expected': v, 'ok': int(totals[yr] == v)})
    return out, title, notes, totals


# Annual fatal fentanyl overdoses printed in the Q3 2025 report (Edition 2025.3, page 23, 'Total
# Fatalities'), read off the rendered page on 2026-10-28. 2025 there is a predicted total (783).
OCME_Q3_2025_PRINTED = {2007: 48, 2008: 68, 2009: 43, 2010: 64, 2011: 54, 2012: 50, 2013: 102, 2014: 134, 2015: 225,
                        2016: 622, 2017: 769, 2018: 813, 2019: 964, 2020: 1659, 2021: 2039, 2022: 1986, 2023: 1939,
                        2024: 1093}


# ---------------------------------------------------------------------------------------------
# 4. README and manifest
# ---------------------------------------------------------------------------------------------
def manifest(folder):
    lines = []
    for p in sorted(folder.rglob('*')):
        if p.is_file() and p.name != 'MANIFEST.sha256':
            lines.append(f'{sha256(p)} *{p.relative_to(folder).as_posix()}')
    write_text(folder / 'MANIFEST.sha256', '\n'.join(lines) + '\n')


def md_table(header, rows):
    out = ['| ' + ' | '.join(header) + ' |', '|' + '---|' * len(header)]
    out += ['| ' + ' | '.join(str(c) for c in r) + ' |' for r in rows]
    return '\n'.join(out)


# ---------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--refresh', action='store_true', help='download every source again')
    ap.add_argument('--offline', action='store_true', help='no network; use local files only')
    ap.add_argument('--skip-maps', action='store_true', help='keep the existing map readings')
    a = ap.parse_args()
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')
    DFS_DIR.mkdir(parents=True, exist_ok=True)
    OCME_DIR.mkdir(parents=True, exist_ok=True)
    print('1. fetch')
    dfs_src = fetch_all(DFS_DIR, DFS_SOURCES, a.refresh, a.offline)
    ocme_src = fetch_all(OCME_DIR, OCME_SOURCES, a.refresh, a.offline)

    import fitz
    fitz.TOOLS.mupdf_display_errors(False)
    print('2. DFS')
    docs = {ed: fitz.open(DFS_DIR / 'editions' / fn) for ed, fn in EDITION_FILES.items()}
    checks = []
    defs_doc = fitz.open(DFS_DIR / 'editions' / 'dfs_submissions_and_regions.pdf')
    xw, vxw, fips2d, xw_ed = build_crosswalks(docs, defs_doc, checks)
    write_csv(DFS_DIR / 'va_court_district_localities.csv',
              ['court_district', 'locality_name', 'fips', 'locality_type', 'status', 'editions_listing'], xw)
    write_csv(DFS_DIR / 'va_vsp_division_localities.csv',
              ['vsp_division', 'locality_name', 'fips', 'locality_type', 'status', 'listed_in'], vxw)

    state, vsp = [], []
    for ed, doc in sorted(docs.items()):
        state += parse_appendix_b(doc, ed)
        vsp += parse_appendix_a(doc, ed)
    for ed, fn in ALT_FILES.items():                  # second copies: same printed numbers?
        alt = fitz.open(DFS_DIR / 'editions' / fn)
        same = ([(r['substance'], r['year'], r['submissions']) for r in parse_appendix_b(alt, ed)] ==
                [(r['substance'], r['year'], r['submissions']) for r in state if r['source_edition'] == f'CY{ed}'] and
                [(r['vsp_division'], r['year'], r['drug'], r['submissions']) for r in parse_appendix_a(alt, ed)] ==
                [(r['vsp_division'], r['year'], r['drug'], r['submissions']) for r in vsp
                 if r['source_edition'] == f'CY{ed}'])
        checks.append({'check': f'CY{ed}: {fn} prints the same Appendix A/B values as {EDITION_FILES[ed]}',
                       'value': 'same' if same else 'DIFFERENT', 'expected': 'same', 'ok': int(same)})
    for ed, tab, row, vals in PRINTED:
        for yr, v in vals.items():
            if tab == 'B':
                got = [r['submissions'] for r in state if r['source_edition'] == f'CY{ed}' and r['substance'] == row
                       and r['year'] == yr]
                what = f'CY{ed} Appendix B {row} {yr}'
            else:
                got = [r['submissions'] for r in vsp if r['source_edition'] == f'CY{ed}' and r['drug'] == row[0]
                       and r['vsp_division'] == row[1] and r['year'] == yr]
                what = f'CY{ed} Appendix A VSP{row[1]} {row[0]} {yr}'
            checks.append({'check': f'printed value {what}', 'value': got[0] if len(got) == 1 else got,
                           'expected': v, 'ok': int(got == [v])})
    sk = {'heroin': 0, 'fentanyl': 1}
    state.sort(key=lambda r: (sk.get(r['substance'], 2), r['substance'], r['year'], r['source_edition']))
    write_csv(DFS_DIR / 'va_dfs_statewide_year.csv',
              ['substance', 'label_as_printed', 'year', 'submissions', 'source_edition', 'source_page'], state)
    vsp.sort(key=lambda r: (r['drug'], r['vsp_division'], r['year'], r['source_edition']))
    write_csv(DFS_DIR / 'va_dfs_vsp_division_year.csv',
              ['vsp_division', 'year', 'drug', 'submissions', 'source_edition', 'source_page'], vsp)
    # revisions: the same series and year printed differently by different editions
    rev = []
    for key_fields, data, label in ((('substance', 'year'), state, 'statewide'),
                                    (('drug', 'vsp_division', 'year'), vsp, 'VSP')):
        grp = defaultdict(dict)
        for r in data:
            grp[tuple(r[k] for k in key_fields)][r['source_edition']] = r['submissions']
        for k, by in sorted(grp.items(), key=lambda kv: tuple(str(x) for x in kv[0])):
            if len(set(by.values())) > 1:
                rev.append({'table': label, 'series': ' '.join(str(x) for x in k[:-1]), 'year': k[-1],
                            'values_by_edition': '; '.join(f'{e}: {v}' for e, v in sorted(by.items()))})
    write_csv(DFS_DIR / 'checks' / 'edition_revisions.csv', ['table', 'series', 'year', 'values_by_edition'], rev)

    map_hdr = ['court_district', 'year', 'drug', 'rate_class', 'rate_lower', 'rate_upper', 'class_label',
               'any_submissions', 'statewide_rate', 'source_edition', 'source_page', 'n_pixels', 'class_share',
               'confidence', 'note']
    pan_hdr = ['source_edition', 'drug', 'year', 'page', 'image_px', 'image_format', 'panel_rows', 'fit_on',
               'px_per_degree', 'mean_boundary_distance_px', 'mean_district_purity', 'statewide_rate']
    map_csv = DFS_DIR / 'va_dfs_fentanyl_district_year.csv'
    if a.skip_maps and map_csv.exists():
        with open(map_csv, newline='', encoding='utf-8') as f:
            mrows = list(csv.DictReader(f))
        with open(DFS_DIR / 'checks' / 'map_panels.csv', newline='', encoding='utf-8') as f:
            mpanels = list(csv.DictReader(f))
        print('    maps: kept the existing readings (--skip-maps)')
    else:
        print('    reading the district maps')
        mrows, mpanels = read_maps(docs, fips2d, checks, DFS_DIR / 'checks' / 'map_overlays')
        mrows.sort(key=lambda r: (r['drug'] != 'illicit_synthetic_opioids', dkey(r['court_district']), r['year'],
                                  r['source_edition']))
        write_csv(DFS_DIR / 'checks' / 'map_panels.csv', pan_hdr, mpanels)
    flag_source_errors(mrows)
    write_csv(map_csv, map_hdr, mrows)
    # the same year read from two editions: do the class intervals overlap?
    ov = []
    grp = defaultdict(list)
    for r in mrows:
        if str(r['rate_class']) != '' and r['confidence'] != 'source_error':
            grp[(r['drug'], r['court_district'], int(r['year']))].append(r)
    for (drug, d, yr), rs in sorted(grp.items(), key=lambda kv: (kv[0][0], dkey(kv[0][1]), kv[0][2])):
        if len(rs) < 2:
            continue
        lo = max(float(r['rate_lower']) for r in rs)
        his = [float(r['rate_upper']) for r in rs if str(r['rate_upper']) != '']
        hi = min(his) if his else float('inf')
        ks = sorted(int(r['rate_class']) for r in rs)
        zero = [k == 0 for k in ks]
        consistent = (all(zero) or not any(zero)) and (lo <= hi if not all(zero) else True)
        ov.append({'drug': drug, 'court_district': d, 'year': yr,
                   'readings': '; '.join(f"{r['source_edition']}: class {r['rate_class']} ({r['class_label']}, "
                                         f"{r['confidence']})" for r in rs),
                   'consistent': int(consistent), 'zero_vs_lowest': int(not consistent and ks == [0, 1])})
    write_csv(DFS_DIR / 'checks' / 'map_overlap.csv',
              ['drug', 'court_district', 'year', 'readings', 'consistent', 'zero_vs_lowest'], ov)
    near = [o for o in ov if o['zero_vs_lowest']]
    checks.append({'check': 'district-years read from two editions: classes overlap',
                   'value': f"{sum(o['consistent'] for o in ov)} of {len(ov)}"
                            + ''.join(f"; {o['drug']} district {o['court_district']} {o['year']}: {o['readings']}"
                                      for o in ov if not o['consistent']),
                   'expected': 'all, or zero vs the lowest class (a few submissions revised away)',
                   'ok': int(all(o['consistent'] or o['zero_vs_lowest'] for o in ov))})
    legends = {}
    for ed, doc in docs.items():
        for drug, title in MAP_TITLE.items():
            pg = [p for p in doc if title in re.sub(r'\s+', ' ', p.get_text())]
            if pg:
                legends[(f'CY{ed}', drug)] = legend_classes(pg[0].get_text())
    spot = []
    for r in mrows:
        key = (r['drug'], int(r['year']))
        if key not in DASHBOARD or r['court_district'] not in DASHBOARD[key] or str(r['rate_class']) == '':
            continue
        rate = DASHBOARD[key][r['court_district']]
        kd = [k for k, lo, hi, lab in legends[(r['source_edition'], r['drug'])]
              if in_class(rate, {'rate_class': k, 'rate_lower': lo, 'rate_upper': '' if hi is None else hi})][0]
        spot.append({'drug': r['drug'], 'court_district': r['court_district'], 'year': key[1], 'dashboard_rate': rate,
                     'source_edition': r['source_edition'], 'rate_class': r['rate_class'], 'dashboard_class': kd,
                     'class_label': r['class_label'], 'confidence': r['confidence'],
                     'agrees': int(int(r['rate_class']) == kd)})
    spot.sort(key=lambda s: (s['drug'], s['year'], s['source_edition'], dkey(s['court_district'])))
    write_csv(DFS_DIR / 'checks' / 'dashboard_spotcheck.csv',
              ['drug', 'court_district', 'year', 'dashboard_rate', 'source_edition', 'rate_class', 'dashboard_class',
               'class_label', 'confidence', 'agrees'], spot)
    for drug, ed, yr in sorted({(s['drug'], s['source_edition'], s['year']) for s in spot}):
        ss = [s for s in spot if (s['drug'], s['source_edition'], s['year']) == (drug, ed, yr)]
        miss = [f"{s['court_district']} (map class {s['rate_class']}, dashboard class {s['dashboard_class']})"
                for s in ss if not s['agrees']]
        far = [s for s in ss if abs(int(s['rate_class']) - s['dashboard_class']) > 1]
        bad_src = (ed, drug, yr) in SOURCE_ERRORS
        checks.append({'check': f'map {ed} {drug} {yr} vs DFS dashboard rates (2026-10-28)',
                       'value': f"{sum(s['agrees'] for s in ss)} of {len(ss)} districts in the same class"
                                + (f"; differ: {'; '.join(miss)}" if miss else ''),
                       'expected': 'same class, or one class apart where counts were revised later'
                                   if not bad_src else 'disagreement (panel flagged source_error)',
                       'ok': int(bool(far) == bad_src)})
    write_csv(DFS_DIR / 'checks' / 'checks.csv', ['check', 'value', 'expected', 'ok'], checks)

    print('3. OCME')
    ocme_checks = []
    xlsx = OCME_DIR / 'source' / 'Fentanyl-2.xlsx'
    if xlsx.exists():
        orows, title, notes, totals = parse_ocme(xlsx, ocme_checks)
        orows.sort(key=lambda r: (r['fips'] == '', r['fips'], r['locality_name'], r['year']))
        write_csv(OCME_DIR / 'va_ocme_fentanyl_locality_year.csv',
                  ['fips', 'locality_name', 'year', 'period', 'fentanyl_deaths', 'rate_per_100k', 'preliminary',
                   'note'], orows)
        write_csv(OCME_DIR / 'checks.csv', ['check', 'value', 'expected', 'ok'], ocme_checks)
    else:
        orows, title, notes, totals = [], '', [], {}
        print('    Fentanyl-2.xlsx missing: save it from', OCME_SOURCES[1][1], 'into', xlsx.parent)

    print('4. README, MANIFEST')
    write_text(DFS_DIR / 'README.md', dfs_readme(dfs_src, xw, vxw, xw_ed, state, vsp, mrows, mpanels, ov, checks, rev))
    write_text(OCME_DIR / 'README.md', ocme_readme(ocme_src, orows, title, notes, totals, ocme_checks))
    manifest(DFS_DIR)
    manifest(OCME_DIR)
    bad = [c for c in checks + ocme_checks if not int(c['ok'])]
    print(f'done: {len(checks) + len(ocme_checks)} checks, {len(bad)} failed')
    for c in bad:
        print('   FAILED', c)


# README text is generated so its numbers always match the files.
def sources_table(src):
    return md_table(['file', 'URL', 'fetched from', 'retrieved (UTC)', 'bytes'],
                    [[f"`{r['file']}`", r['url'], r['fetched_from'], r['retrieved_utc'], r['bytes']] for r in src])


def rows_in(path):
    with open(path, newline='', encoding='utf-8') as f:
        return sum(1 for _ in f) - 1


def dfs_readme(src, xw, vxw, xw_ed, state, vsp, mrows, mpanels, ov, checks, rev):
    dates = sorted({r['retrieved_utc'][:10] for r in src if r.get('retrieved_utc')})
    eds = sorted({r['source_edition'] for r in state})
    fent = {(r['year'], r['source_edition']): r['submissions'] for r in state if r['substance'] == 'fentanyl'}
    fyears = sorted({y for y, e in fent})
    ftab = md_table(['year'] + eds, [[y] + [f'{fent[(y, e)]:,}' if (y, e) in fent else '' for e in eds]
                                      for y in fyears])
    iso = [r for r in mrows if r['drug'] == 'illicit_synthetic_opioids']
    myears = sorted({int(r['year']) for r in iso})
    by = defaultdict(list)
    for r in iso:
        by[(int(r['year']), r['source_edition'])].append(r)
    zt = []
    for (y, e), rs in sorted(by.items()):
        z = sorted((r['court_district'] for r in rs if str(r['rate_class']) == '0'), key=dkey)
        sw = rs[0]['statewide_rate']
        zt.append([y, e, sw, len(z), ', '.join(z) or '-',
                   sum(r['confidence'] == 'low' for r in rs), sum(r['confidence'] == 'unreadable' for r in rs)])
    conf = Counter(r['confidence'] for r in mrows)
    pur = [float(p['mean_district_purity']) for p in mpanels]

    def dist_rng(fmt):
        v = [float(p['mean_boundary_distance_px']) for p in mpanels if p['image_format'] == fmt]
        return f'{min(v):.1f}-{max(v):.1f}' if v else 'n/a'
    n_ok = sum(int(o['consistent']) for o in ov)
    not_ok = [o for o in ov if not int(o['consistent'])]
    spot_checks = [c for c in checks if c['check'].startswith('map CY') and 'dashboard' in c['check']]
    spot_lines = '\n'.join(f"- {c['check'].replace(' vs DFS dashboard rates (2026-10-28)', '')}: {c['value']}"
                           for c in spot_checks)
    gaps = []                                       # distance from the dashboard rate to the class read
    with open(DFS_DIR / 'checks' / 'dashboard_spotcheck.csv', newline='', encoding='utf-8') as f:
        for s in csv.DictReader(f):
            if s['agrees'] == '1' or s['confidence'] == 'source_error' or s['source_edition'] == 'CY2020':
                continue
            m = [r for r in mrows if r['court_district'] == s['court_district'] and str(r['year']) == s['year']
                 and r['drug'] == s['drug'] and r['source_edition'] == s['source_edition']][0]
            lo, hi = float(m['rate_lower']), (float(m['rate_upper']) if str(m['rate_upper']) != '' else 1e9)
            rate = float(s['dashboard_rate'])
            gaps.append(lo - rate if rate < lo else rate - hi)
    max_gap = max(gaps) if gaps else 0.0
    files = [
        ('va_dfs_fentanyl_district_year.csv', 'court district x year x drug x edition: submission-rate class read '
         'from the district maps (CY2020-CY2025 editions); the only district-level DFS data the reports give'),
        ('va_court_district_localities.csv', 'court district -> locality (FIPS), from the report appendix'),
        ('va_dfs_statewide_year.csv', 'statewide submissions by substance (heroin, fentanyl, each analog, other '
         'illicit synthetic opioids) and year, as printed in Appendix B of each CY2020-CY2025 edition'),
        ('va_dfs_vsp_division_year.csv', 'VSP division x year submissions, heroin and illicit synthetic opioids, as '
         'printed in Appendix A of each CY2020-CY2025 edition'),
        ('va_vsp_division_localities.csv', 'VSP division -> locality (FIPS)'),
        ('checks/checks.csv', 'every check this script runs (crosswalks, printed values read off the rendered '
         'pages, second copies, map legends, cross-edition map agreement)'),
        ('checks/edition_revisions.csv', 'statewide and VSP values that differ between editions'),
        ('checks/map_panels.csv', 'one row per map panel: image, registration fit, purity, statewide rate'),
        ('checks/map_overlap.csv', 'district-years read from two editions, with whether their classes overlap'),
        ('checks/dashboard_spotcheck.csv', 'map classes against the dashboard rates read by hand (2014-2018)'),
        ('checks/map_overlays/*.jpg', 'each map with the fitted district outlines drawn in red (inspect these)'),
        ('sources.csv', 'every downloaded file: URL, where it was fetched from, time, size, sha256'),
    ]
    ftable = md_table(['file', 'rows', 'contents'],
                      [[f'`{f}`', rows_in(DFS_DIR / f) if f.endswith('.csv') else '', c] for f, c in files])
    bad = [c for c in checks if not int(c['ok'])]
    rev_fent = [r for r in rev if r['series'] == 'fentanyl']
    last = max(int(r['source_edition'][2:]) for r in vsp)
    iso_last = sum(r['submissions'] for r in vsp if r['drug'] == 'illicit_synthetic_opioids'
                   and r['year'] == last and r['source_edition'] == f'CY{last}')
    fent_last = fent.get((last, f'CY{last}'), 0)
    return f"""# Virginia DFS drug submissions: fentanyl and heroin, statewide, by VSP division and by court district

Pulled for the descriptive validation of arrival dates.
Everything here is written by `code/62_pull_virginia.py` (pull and tidy only; no comparison with the
study's own dates). Downloaded {', '.join(dates)}.

**The reports do not print fentanyl counts by court district.** At court-district level every edition
shows only choropleth maps of the submission *rate* per 100,000, as raster images. What exists as numbers
is statewide (Appendix B: fentanyl, each fentanyl analog, other illicit synthetic opioids, heroin) and by
the seven Virginia State Police (VSP) divisions (Appendix A: the illicit-synthetic-opioid category, which
is mostly fentanyl, and heroin). `va_dfs_fentanyl_district_year.csv` therefore holds the rate class read
from the maps (including the class "0 per 100k", i.e. no submission that year), not counts.

## Rerun

```
python -I code/62_pull_virginia.py            # from the repo root; about 5 minutes (the maps)
python -I code/62_pull_virginia.py --skip-maps   # keep the map readings, rebuild everything else
```

Needs requests, numpy, openpyxl, PyMuPDF, Pillow, scipy, geopandas, shapely, and the local
`data/raw/cb_2015_us_county_500k.zip`. Downloads are skipped when the file exists (`--refresh` to
download again, `--offline` for no network). Files are rewritten only when their bytes change.

## Files

{ftable}

### `va_dfs_fentanyl_district_year.csv`

| column | meaning |
|---|---|
| `court_district` | 1-31 and 2A (32 districts; `va_court_district_localities.csv` gives the localities) |
| `year` | calendar year mapped |
| `drug` | `illicit_synthetic_opioids` (the fentanyl category; definition below) or `heroin` |
| `rate_class` | 0-6 as in the map legend; 0 = "0 per 100k" (no submission); empty = unreadable |
| `rate_lower`, `rate_upper` | the class bounds per 100,000 printed in that map's legend (class 1 is "up to" `rate_upper`, above 0; class 6 has no upper bound) |
| `class_label` | the legend text |
| `any_submissions` | 1 if class >= 1, 0 if class 0, empty if unreadable |
| `statewide_rate` | the statewide rate printed beside that map panel |
| `source_edition`, `source_page` | CY edition and PDF page |
| `n_pixels`, `class_share` | fill pixels read inside the district (labels and boundary lines excluded) and the share in the chosen class |
| `confidence` | `ok`: >= 25 pixels and >= 85% in one class; `low`: >= 5 pixels and >= 50%; `unreadable` otherwise (class empty). A class-0 reading with >= 10% coloured pixels is never `ok`. `source_error`: the printed panel is wrong (below); the class shows what is printed, `any_submissions` is empty |
| `note` | why a row is `source_error`, or a warning |

Use `confidence` in (`ok`, `low`). Coverage: {len(myears)} years ({myears[0]}-{myears[-1]}), each mapped by the
edition five or ten years later (CY2020 edition: 2010, 2015, 2020; CY2021: 2011, 2016, 2021; ... CY2025:
2015, 2020, 2025), so 2015 and 2020 are read twice. Every year has a "0 per 100k" class. Readings:
{conf['ok']} `ok`, {conf['low']} `low`, {conf['unreadable']} `unreadable`, {conf['source_error']} `source_error`
(all drugs, years and editions; {len(mrows)} rows).

**Wrong panels in the source.** The CY2021 edition's heroin map (page 12) is not heroin in its 2016 and
2021 panels: they put the highest classes in the south-west and Northern Virginia and the lowest in
Hampton Roads, against the same edition's Appendix A (2016: VSP5, Hampton Roads, 1,250 heroin
submissions; VSP4, the south-west, 58), its own text for 2021 ("Both the highest number and the highest
rate of heroin submissions in 2021 were from VSP 1", Richmond) and the dashboard (2016: 1st district 87.7
per 100,000, the top class, read as class 2). Those 64 rows are `source_error`. Its 2011 panel agrees with
the CY2020 (2010) and CY2022 (2012) heroin maps and is kept, with a note. No two map images are identical
(hashes), and no other panel contradicts the checks below.

Illicit synthetic opioids, districts read as class 0 ("0 per 100k") by map year:

{md_table(['year', 'edition', 'statewide rate', 'districts at 0', 'which', 'low-confidence', 'unreadable'], zt)}

## How the maps were read

The CY2020-CY2025 editions draw each map page as one raster image holding three Virginia panels (years
y-10, y-5, y). The CY2022-CY2025 images are 2192 x 2837 PNGs with flat legend colours; the CY2020 and
CY2021 images are 705 x 913 and 702 x 908 JPEGs. For each panel:

1. District outlines: 2015 Census cartographic county boundaries (`cb_2015_us_county_500k`) dissolved by
   `va_court_district_localities.csv`.
2. Registration: the maps are drawn in plain longitude/latitude (plate carree; a free aspect ratio fitted
   to 1.000-1.001). Scale and offset are fitted per panel by chamfer matching of the outlines to the image's
   boundary lines (grey line pixels, or colour edges), and the fit with the more uniform district fills is kept.
3. Reading: inside each district (2 px, or 1 px for the small JPEGs, in from its outline; black and white
   label text excluded) every pixel is matched to the seven legend fills (exactly for PNG, within 20 RGB
   units for JPEG) and the most common class is taken. The legend fills were checked against the swatches
   drawn on each page; the class bounds are parsed from the legend text.

Fit diagnostics (`checks/map_panels.csv`): mean share of each district's pixels in its modal class
{min(pur):.3f}-{max(pur):.3f}; mean distance from the outlines to the boundary pixels of the mask used
{dist_rng('png')} px on the PNGs and {dist_rng('jpeg')} px on the JPEGs (their faint, blurred lines leave
few boundary pixels, so the distance is large even where the outlines sit on the boundaries). Inspect
`checks/map_overlays/` for the registration.

Agreement between editions: of {len(ov)} district-years read from two editions (2015 and 2020, both
drugs), {n_ok} have overlapping class intervals and the same zero/non-zero reading
(`checks/map_overlap.csv`){'; ' + '; '.join(f"the other, {o['drug']} district {o['court_district']} {o['year']}, is {o['readings']}" for o in not_ok) if not_ok else ''}.

Against the DFS dashboard. The dashboard's exact illicit-synthetic-opioid rates by court district were read
by hand on 2026-10-28 for 2014-2018 (all 32 districts; a district absent from its chart has rate 0), plus
heroin 2016 for eight districts (`DASHBOARD` in the script; `checks/dashboard_spotcheck.csv` compares each
with the class read from the map, using that map's legend):

{spot_lines}

The dashboard carries later revisions. Every difference (apart from the `source_error` panel) is one
class. The CY2020 edition's 2015 panel accounts for six: it predates the CY2021 revision of 2012-2015
(statewide 2015 rate 6.8 there, 6.4 in CY2025), all six are one class higher than the dashboard, and the
dashboard puts the 21st district at 0 in 2015, as the CY2025 edition does. Each of the other differences
lies within {max_gap:.2f} per 100,000 of the class bound (about one submission in those districts).

Limits of the readings: the smallest districts (17th Arlington/Falls Church, 18th Alexandria, 3rd
Portsmouth, 7th Newport News, 8th Hampton, 13th Richmond City, 4th Norfolk) are a few pixels wide and partly
covered by labels, so they are often `low` or `unreadable`, above all on the CY2020-CY2021 JPEGs. The Eastern
Shore (2A) is drawn thinner than the Census outline, so some background white enters its reading (its
`class_share` is lower). The classes are wide; a district at class 1 can have one submission or many.

## The printed tables

`va_dfs_statewide_year.csv` and `va_dfs_vsp_division_year.csv` keep every edition's value (each edition
prints ten years), so revisions are visible. Statewide fentanyl submissions as printed:

{ftab}

Verification: the values for CY2020 fentanyl 2011-2020, CY2021 fentanyl 2012-2021, CY2025 fentanyl and
heroin 2016-2025, and two VSP rows (CY2020 VSP1 and CY2021 VSP4, illicit synthetic opioids) were read off
the rendered pages and match the parsed values (`checks/checks.csv`, "printed value"). The second copies
of CY2019, CY2024 and CY2025 (DFS site) print the same Appendix A/B numbers as the copies used.

Revisions between editions: {len(rev)} series-years differ ({len(rev_fent)} for fentanyl;
`checks/edition_revisions.csv`). The large one is between the CY2020 and CY2021 editions, which lowered the
early fentanyl years (2012: 38 to 10; 2013: 111 to 83; 2014: 201 to 185; 2015: 453 to 429) and the VSP
illicit-synthetic-opioid counts for 2012-2015; later editions differ by a few submissions. The CY2025
edition says annual totals may be slightly lower than in earlier reports because fewer than 0.1% of
submissions had been double-counted. Use one edition per series, or the latest edition for each year.

## Sources

{sources_table(src)}

Editions: CY2014-CY2025, every edition listed on the DCJS "Publications & Links" page
(`pages/dcjs_publications-links.html`) plus CY2022, which that page omits (found by search on the DCJS
site). CY2014-CY2019 are slide decks: charts without printed counts, VSP shares and rates, and (from CY2016)
one district map per drug for the current year only, with classes relative to the statewide rate
(CY2017-CY2019) or absolute classes without a zero class (CY2016). Those maps are not read; the CY2020-CY2025
maps cover their years. No edition before CY2014 was found on the DCJS or DFS sites.

The DFS **Seized Drug Dashboard** (`pages/dfs_seized-drug-dashboard.html`; Power BI "publish to web" at
app.powerbigov.us) offers **no download or export**. On 2026-10-28 it showed submissions by substance and,
for a chosen year (2014-2026) and substance (including "Illicit Synthetic Opioids"), the rate per 100,000
for each VSP division and court district, with monthly counts on its Court Districts page; it is updated
monthly. Its definitions (`editions/dfs_submissions_and_regions.pdf`) count a submission once per drug
category, as the reports do. Exact district rates (hence counts, with the population) for 2014 on could
only be transcribed from it by hand.

## Definitions

- **Submission** (the reports' "case"): a law-enforcement submission to the DFS Controlled Substances
  Section. Counted once per drug category if at least one substance in the category was identified, however
  many items or substances it held; a submission with drugs from two categories counts in both. Subcategory
  rows (e.g. each fentanyl analog) are counted the same way, so they do not sum to the category. Data are
  DFS's monthly submissions to NFLIS; marijuana is excluded.
- **Fentanyl** (Appendix B row): illicitly produced fentanyl. Fentanyl in pharmaceutical form (transdermal
  patches) is counted with prescription opioids (CY2015-CY2017 footnotes; CY2020+ text). Analogs are separate
  rows.
- **Illicit synthetic opioids** (Appendix A, maps): "fentanyl cases in which the drug is not in the form of
  a transdermal patch, all fentanyl derivatives, U-47700, and other illicitly-produced synthetic opioids"
  (CY2017 edition); later editions add nitazenes. The CY2015-CY2016 editions call the category "Illicit
  Fentanyl". Fentanyl is most of it (CY{last}: {fent_last:,} fentanyl submissions statewide; the
  category's VSP division counts sum to {iso_last:,}).
- **Rates** per 100,000 population, Weldon Cooper Center population estimates.
- **Geography**: the reports assign submissions to VSP divisions and court districts and list the localities
  of each in their appendix; they do not say how a submission is located (presumably by the submitting
  agency). Regional counts "might not sum to statewide totals".

## Crosswalks

`va_court_district_localities.csv`: the 32 court districts as listed in every edition CY2016-CY{xw_ed}
(identical in all; the same 133 current localities as the dashboard definitions of 11/4/2024). Independent
cities are listed individually and placed in a district like counties: eight cities are districts on their
own (1st Chesapeake, 2nd Virginia Beach, 3rd Portsmouth, 4th Norfolk, 7th Newport News, 8th Hampton, 13th
Richmond, 18th Alexandria); the others sit with neighbouring counties (e.g. Fairfax City in the 19th with
Fairfax County, Falls Church in the 17th with Arlington, Manassas and Manassas Park in the 31st, Hopewell in
the 6th while Petersburg is in the 11th). Every edition still lists **Bedford City** (24th; part of Bedford
County, 51019, since 2013-07-01) and **Clifton Forge** (25th; part of Alleghany County, 51005, since
2001-07-01); they are kept with FIPS 51515 and 51560 and flagged, and both sit in the same district as the
county that absorbed them, so district totals are unaffected. {len([r for r in xw if r['status'] == 'current'])}
current localities map to districts.

`va_vsp_division_localities.csv`: the seven VSP divisions from the CY2020-CY2025 appendix, which omits
**Covington City** (51580); it is placed in Division 6 from the dashboard definitions, which agree with the
appendix on every other locality. Bedford City appears in the appendix (Division 6).

## Checks

{len(checks)} checks, {len(bad)} failed (`checks/checks.csv`).
{''.join(chr(10) + '- FAILED: ' + c['check'] + ' -> ' + str(c['value']) for c in bad)}

## Caveats

- DFS submissions measure drugs seized and sent for testing, so they follow enforcement and lab practice
  as well as supply.
- At district level only rate classes exist, for illicit synthetic opioids (not fentanyl alone) and heroin,
  and only one map per year; first appearance can be dated from the "0 per 100k" class but a count
  threshold (e.g. at least 3) cannot, except through the dashboard.
- The CY2024 illicit-synthetic-opioid legend repeats the CY2023 class bounds exactly (the heroin legends
  differ); the classes are taken as printed.
- Editions revise earlier years (above); the map of a year by different editions can differ for the same
  reason.
"""


def ocme_readme(src, orows, title, notes, totals, checks):
    dates = sorted({r['retrieved_utc'][:10] for r in src if r.get('retrieved_utc')})
    x = next((r for r in src if r['file'] == 'source/Fentanyl-2.xlsx'), None)
    ts = re.search(r'(\d{4})(\d\d)(\d\d)(\d\d)(\d\d)(\d\d)', x['fetched_from'] if x else '')
    how = (f"the Internet Archive's capture of {x['url']} taken {ts.group(1)}-{ts.group(2)}-{ts.group(3)} "
           f"{ts.group(4)}:{ts.group(5)}:{ts.group(6)} UTC (after the July 2026 update, before the next release)"
           if ts else f"{x['url'] if x else ''}, {x['fetched_from'] if x else 'not retrieved'}")
    full = [r for r in orows if r['period'] == 'full year']
    unk = max(((r['fentanyl_deaths'] or 0, r['year']) for r in full if r['locality_name'] == 'Unknown'), default=(0, 0))
    oos = max(((r['fentanyl_deaths'] or 0, r['year']) for r in full if r['locality_name'] == 'Out of State'),
              default=(0, 0))
    fy = sorted({r['year'] for r in orows if r['period'] == 'full year'})
    locs = sorted({r['fips'] for r in orows if r['fips']})
    yrs = [y for y in totals if y != 2026]
    tot = md_table(['year'] + [str(y) for y in yrs], [['deaths'] + [f'{totals[y]:,}' for y in yrs]])
    bad = [c for c in checks if not int(c['ok'])]
    n_any = defaultdict(int)
    for r in orows:
        if r['period'] == 'full year' and r['fips'] and r['fentanyl_deaths']:
            n_any[r['year']] += 1
    anyt = md_table(['year'] + [str(y) for y in fy], [['localities with >= 1 death'] + [n_any[y] for y in fy]])
    note_lines = '\n'.join(f'> {n}' for n in notes)
    return f"""# Virginia OCME fentanyl deaths by locality and year, {fy[0]}-{fy[-1]}

Pulled for the descriptive validation of arrival dates.
Written by `code/62_pull_virginia.py` (pull and tidy only). Downloaded {', '.join(dates)}.

## Rerun

```
python -I code/62_pull_virginia.py      # from the repo root (also rebuilds data/raw/va_dfs/)
```

## Source

The Office of the Chief Medical Examiner's "Fatal Overdose Tables - Deaths by locality and year", linked
as "Fentanyl" from https://www.vdh.virginia.gov/medical-examiner/forensic-epidemiology/ ("Fatal Drug
Overdose Trends - updated numbers as of July 2026"; the statewide report beside it is the Q1 2026
Quarterly Drug Death Report; the page says the next tables are due October 2026 and was last updated
August 26, 2026 when checked on 2026-10-28). Workbook title:

> {title}

**How it was fetched.** VDH's web firewall answers scripted requests with an "Access Request Rejected"
page, so the script takes VDH files from the Internet Archive's latest capture of the same URL (the raw
bytes, `id_`). The workbook is {how}; {x['bytes'] if x else ''} bytes, sha256
`{x['sha256'] if x else ''}`. To use VDH's own copy instead, save it from a browser over
`source/Fentanyl-2.xlsx` and rerun: a file already in place is kept and read. The Q1 2026 report could not
be fetched (refused by VDH, not archived); the definitions below come from the workbook's notes and the Q3
2025 report (Edition 2025.3, published January 2026; archived copy).

{sources_table(src)}

## `va_ocme_fentanyl_locality_year.csv`

| column | meaning |
|---|---|
| `fips` | 5-digit FIPS; empty for "Out of State" and "Unknown" |
| `locality_name` | as in the workbook (county or independent city of injury) |
| `year` | year of death |
| `period` | `full year`, or `Q1 (Jan-Mar), preliminary` for 2026 |
| `fentanyl_deaths` | number of deaths; empty for Bedford City from 2014 (counted in Bedford County) |
| `rate_per_100k` | the workbook's rate (empty where it shows ND, no denominator) |
| `preliminary` | 1 for the 2026 quarter, which the workbook marks incomplete and preliminary |
| `note` | Bedford City, Out of State and Unknown rows |

{len(orows)} rows: {len(locs)} FIPS (the 133 county-equivalents and Bedford City, 51515) plus "Out of
State" and "Unknown", {fy[0]}-{fy[-1]} and Q1 2026. The workbook's TOTAL row is not copied; every year's
rows sum to it (`checks.csv`).

## What is counted

- **Fentanyl**: deaths in which fentanyl **caused or contributed** to death; drugs only detected are not
  counted. "Illicit and pharmaceutically produced fatal fentanyl overdoses are represented ... This includes
  all different types of fentanyl analogs (acetyl fentanyl, furanyl fentanyl, etc.)" (workbook note; the Q3
  2025 report: "'fentanyl' includes all pharmaceutically produced fentanyl, illicitly produced fentanyl, and
  fentanyl analogs"). A death with several drugs counts under each.
- **All manners** of fatal overdose: accident, homicide, suicide and undetermined; OCME-accepted cases
  with a full autopsy or an external exam.
- **Place**: the locality where the injury occurred (OCME: "locality of occurrence and not residential
  status of the decedent"). Not residence, so not comparable one-to-one with NCHS/WONDER counts by residence.
- **Time**: year of death.
- **Suppression**: none. Counts of 1-4 are shown; rates from counts under 5 are flagged unreliable in the
  notes but not suppressed.
- **Provisional**: the workbook marks only Q1 2026 as preliminary. OCME says its numbers are preliminary,
  "most likely slightly under reported at the time of publication" and revised in later editions; recent
  years (2025 above all) may still rise.

Workbook notes, verbatim:

{note_lines}

Statewide totals (TOTAL row):

{tot}

The {yrs[0]}-2024 totals equal those printed in the Q3 2025 report (Edition 2025.3, page 23); that report
predicted 783 for 2025, this workbook has {totals.get(2025, '')}.

Localities with at least one fentanyl death:

{anyt}

## Checks

{len(checks)} checks, {len(bad)} failed (`checks.csv`): every locality row sums to its TOTAL column, every
year's rows sum to the TOTAL row, the 133 county-equivalents plus Bedford City are all present, and the
statewide totals match the Q3 2025 report.
{''.join(chr(10) + '- FAILED: ' + c['check'] + ' -> ' + str(c['value']) for c in bad)}

## Caveats

- Since May 12, 2025 VDH asks that public-facing releases use its Drug Overdose Deaths dashboard; the page
  says OCME's numbers "may vary from the numbers and rates in the dashboard because different populations
  are included in the data". These tables are the medical examiner's own series.
- Deaths with the locality of injury unknown (up to {unk[0]} a year, {unk[1]}) or out of state (up to
  {oos[0]}, {oos[1]}) have no FIPS and cannot be placed.
- Bedford City (51515) has its own row through 2013 and is combined with Bedford County from 2014.
- 2007-2020 rates use NCHS bridged-race population estimates, 2021 on Census single-race estimates, 2025
  the 2024 estimates (workbook notes).
"""


if __name__ == '__main__':
    main()
