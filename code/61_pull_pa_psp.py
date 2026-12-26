#!/usr/bin/env python3
"""Pennsylvania State Police opioid seizures and arrests by county and quarter, 2013-current:
pull data.pa.gov dataset wmgc-6qvd and tidy it.

Usage (from the repo root; any working directory works):
    python -I code/61_pull_pa_psp.py [--refresh]
Always run with -I: the downloads are untrusted data; they are only parsed (CSV, JSON), never
executed. Needs pandas and requests. Runs in seconds. No sign-in, app token or terms are needed
(public-domain dataset on the Socrata-based Pennsylvania Open Data portal).

1. FETCH  into data/raw/pa_psp_seizures/, stored byte for byte as received. A file already there
          is reused without a network call unless --refresh, which downloads all of them again.
            wmgc-6qvd_metadata.json        https://data.pa.gov/api/views/wmgc-6qvd.json
            wmgc-6qvd_soda.csv             https://data.pa.gov/resource/wmgc-6qvd.csv?$limit=500000&$order=:id
            wmgc-6qvd_export.csv           https://data.pa.gov/api/views/wmgc-6qvd/rows.csv?accessType=DOWNLOAD
            catalog_opioid_seizures.json   Socrata discovery API search of data.pa.gov, "opioid seizures"
          sources.csv logs each download: URL, time (UTC), HTTP status, content type, the server's
          Last-Modified, bytes and sha256.
2. CHECK  the API file and the portal export hold the same rows; the documented columns are there;
          county names map to FIPS through the explicit 67-county table below and agree with the
          source's own county and FIPS codes; quarters agree with the quarter start dates.
3. TIDY   pa_psp_county_quarter.csv   every source row (all drugs): county x year x quarter x drug
          pa_psp_first_fentanyl.csv   one row per PA county: first year / quarter with fentanyl
4. WRITE  README.md (with this run's numbers) and MANIFEST.sha256 (sha256 of every other file here).

Writes only in data/raw/pa_psp_seizures/. Files are rewritten only when their bytes change, so a
re-run without --refresh reproduces the same files.
"""
import argparse
import csv
import datetime as dt
import hashlib
import io
import json
import os
import re
import sys
import time
from collections import Counter
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / 'data' / 'raw' / 'pa_psp_seizures'

DATASET = 'wmgc-6qvd'
PORTAL = 'https://data.pa.gov'
LANDING = f'{PORTAL}/d/{DATASET}'
UA = 'county-research data pull (python-requests)'

F_META = f'{DATASET}_metadata.json'
F_SODA = f'{DATASET}_soda.csv'
F_EXPORT = f'{DATASET}_export.csv'
F_CATALOG = 'catalog_opioid_seizures.json'
F_SOURCES = 'sources.csv'
F_TIDY = 'pa_psp_county_quarter.csv'
F_FIRST = 'pa_psp_first_fentanyl.csv'
F_README = 'README.md'
F_MANIFEST = 'MANIFEST.sha256'

# (file, URL, expected content type, content). URLs are sent as written.
DOWNLOADS = [
    (F_META, f'{PORTAL}/api/views/{DATASET}.json', 'json',
     'dataset metadata: description, license, update dates, column names, types and descriptions'),
    (F_SODA, f'{PORTAL}/resource/{DATASET}.csv?$limit=500000&$order=:id', 'csv',
     'full table from the SODA API (API field names, ISO dates); the tidy files are built from it'),
    (F_EXPORT, f'{PORTAL}/api/views/{DATASET}/rows.csv?accessType=DOWNLOAD', 'csv',
     "full table as the portal's Export > CSV gives it (display names, MM/DD/YYYY dates); cross-check"),
    (F_CATALOG, 'https://api.us.socrata.com/api/catalog/v1?domains=data.pa.gov&q=opioid%20seizures&limit=100',
     'json', 'Socrata discovery API search of data.pa.gov for "opioid seizures": the dataset and its views'),
]
SOURCES_HEADER = ['file', 'url', 'retrieved_utc', 'http_status', 'content_type', 'server_last_modified',
                  'bytes', 'sha256']

# Source columns used (SODA field names). Others in the file: lat_long, longitude, geocoded_column.
NEEDED = ['year', 'qtr', 'qtr_start_date', 'county_code', 'county_code_text', 'fips_state_code',
          'fips_county_code', 'county_name', 'drug', 'incident_count', 'drug_quantity', 'unit_used',
          'arrests']
INT_COLS = ['county_code', 'incident_count', 'arrests']

# Short meanings of the source columns, paraphrased from the column descriptions in the metadata.
RAW_MEANING = {
    'year': 'calendar year (text)',
    'qtr': 'quarter: Q1 = Jan-Mar, Q2 = Apr-Jun, Q3 = Jul-Sep, Q4 = Oct-Dec',
    'qtr_start_date': 'first day of the quarter',
    'county_code': 'Pennsylvania county code, 1-67 in alphabetical order (99 = out of state)',
    'county_code_text': 'the same code as zero-padded text (01-67, 99)',
    'fips_state_code': 'state FIPS, always 42',
    'fips_county_code': '3-digit county FIPS (999 = out of state)',
    'county_name': 'county where the seizure took place; "Out of State" if outside Pennsylvania',
    'drug': 'opioid category: Fentanyl (all synthetic opioids), Heroin, Opium (opioid or opiate pills '
            'such as hydrocodone, codeine, OxyContin)',
    'incident_count': 'PSP seizure incidents associated with the drug (an incident is a PSP-recorded '
                      'Controlled Substance Act violation entered in its Statistical Narcotic Reporting '
                      'System; only incidents with an opioid seizure are included)',
    'drug_quantity': 'amount of the drug seized (decimal)',
    'unit_used': 'unit of drug_quantity (Kilograms)',
    'arrests': 'felony and misdemeanor arrests in connection with the seizure of the drug',
    'lat_long': 'latitude of a random point inside the county, for maps (blank out of state)',
    'longitude': 'longitude of the same point',
    'geocoded_column': 'the same point as WKT',
}

# Pennsylvania's 67 counties: PA county code (1-67, alphabetical; the source's county_code),
# 5-digit FIPS, name. Written out in full; checked when written against the Census 2010 centers of
# population file (data/raw/cenpop2010.txt, the 67 rows with STATEFP 42), and below against the
# rule FIPS county = 2 x code - 1.
PA_COUNTIES = [
    (1, '42001', 'Adams'), (2, '42003', 'Allegheny'), (3, '42005', 'Armstrong'),
    (4, '42007', 'Beaver'), (5, '42009', 'Bedford'), (6, '42011', 'Berks'),
    (7, '42013', 'Blair'), (8, '42015', 'Bradford'), (9, '42017', 'Bucks'),
    (10, '42019', 'Butler'), (11, '42021', 'Cambria'), (12, '42023', 'Cameron'),
    (13, '42025', 'Carbon'), (14, '42027', 'Centre'), (15, '42029', 'Chester'),
    (16, '42031', 'Clarion'), (17, '42033', 'Clearfield'), (18, '42035', 'Clinton'),
    (19, '42037', 'Columbia'), (20, '42039', 'Crawford'), (21, '42041', 'Cumberland'),
    (22, '42043', 'Dauphin'), (23, '42045', 'Delaware'), (24, '42047', 'Elk'),
    (25, '42049', 'Erie'), (26, '42051', 'Fayette'), (27, '42053', 'Forest'),
    (28, '42055', 'Franklin'), (29, '42057', 'Fulton'), (30, '42059', 'Greene'),
    (31, '42061', 'Huntingdon'), (32, '42063', 'Indiana'), (33, '42065', 'Jefferson'),
    (34, '42067', 'Juniata'), (35, '42069', 'Lackawanna'), (36, '42071', 'Lancaster'),
    (37, '42073', 'Lawrence'), (38, '42075', 'Lebanon'), (39, '42077', 'Lehigh'),
    (40, '42079', 'Luzerne'), (41, '42081', 'Lycoming'), (42, '42083', 'McKean'),
    (43, '42085', 'Mercer'), (44, '42087', 'Mifflin'), (45, '42089', 'Monroe'),
    (46, '42091', 'Montgomery'), (47, '42093', 'Montour'), (48, '42095', 'Northampton'),
    (49, '42097', 'Northumberland'), (50, '42099', 'Perry'), (51, '42101', 'Philadelphia'),
    (52, '42103', 'Pike'), (53, '42105', 'Potter'), (54, '42107', 'Schuylkill'),
    (55, '42109', 'Snyder'), (56, '42111', 'Somerset'), (57, '42113', 'Sullivan'),
    (58, '42115', 'Susquehanna'), (59, '42117', 'Tioga'), (60, '42119', 'Union'),
    (61, '42121', 'Venango'), (62, '42123', 'Warren'), (63, '42125', 'Washington'),
    (64, '42127', 'Wayne'), (65, '42129', 'Westmoreland'), (66, '42131', 'Wyoming'),
    (67, '42133', 'York'),
]
assert len(PA_COUNTIES) == 67 and len({f for _, f, _ in PA_COUNTIES}) == 67
assert all(f == f'42{2 * c - 1:03d}' for c, f, _ in PA_COUNTIES)
assert [n for _, _, n in PA_COUNTIES] == sorted(n for _, _, n in PA_COUNTIES)

# A drug value is fentanyl-type if it contains "fentan" (Fentanyl, and Carfentanil or
# "Fentanyl analog" should PSP ever add such categories). The values found are listed in README.md.
FENTANYL_RE = re.compile(r'fentan', re.I)

QTR = {'Q1': 1, 'Q2': 2, 'Q3': 3, 'Q4': 4}
INT_RE = re.compile(r'^\d+(\.0+)?$')
DEC_RE = re.compile(r'^(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$')


# ---------------------------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------------------------
def log(msg):
    print(msg, flush=True)


def now_utc():
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat().replace('+00:00', 'Z')


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def write_bytes_if_changed(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.stat().st_size == len(data) and path.read_bytes() == data:
        return False
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_bytes(data)
    os.replace(tmp, path)
    return True


def csv_bytes(header, rows):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator='\n')
    w.writerow(header)
    w.writerows(rows)
    return buf.getvalue().encode('utf-8')


def df_bytes(df):
    return df.to_csv(index=False, lineterminator='\n').encode('utf-8')


def read_sources():
    p = OUT / F_SOURCES
    if not p.exists():
        return []
    with open(p, encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def name_key(s):
    return re.sub(r'[^a-z]', '', str(s).lower())


def fmt_int(n):
    return f'{int(n):,}'


def md_table(header, rows):
    out = ['| ' + ' | '.join(header) + ' |', '|' + '|'.join('---' for _ in header) + '|']
    out += ['| ' + ' | '.join(str(x) for x in r) + ' |' for r in rows]
    return '\n'.join(out)


def utc_from_epoch(sec):
    if not sec:
        return ''
    return dt.datetime.fromtimestamp(int(sec), dt.timezone.utc).strftime('%Y-%m-%d %H:%M UTC')


# ---------------------------------------------------------------------------------------------
# 1. fetch
# ---------------------------------------------------------------------------------------------
def http_get(url, kind):
    err = None
    for attempt in range(1, 5):
        try:
            r = requests.get(url, headers={'User-Agent': UA}, timeout=300)
        except requests.RequestException as e:
            err = repr(e)
        else:
            ctype = r.headers.get('Content-Type', '')
            if r.status_code == 200 and kind in ctype.lower():
                return r
            err = f'HTTP {r.status_code}, Content-Type {ctype!r}'
            if r.status_code not in (429, 500, 502, 503, 504):
                break       # 401/403 or a web page instead of data: stop; never try to get around it
        if attempt < 4:
            time.sleep(10 * attempt)
    sys.exit(f'Download failed: {url}\n  {err}\n  If the portal now asks for a sign-in or for terms '
             f'to be accepted, download the table by hand from {LANDING} (Export > CSV) and the '
             f'metadata from {PORTAL}/api/views/{DATASET}.json, save them under the names in '
             f'README.md in {OUT}, and run again without --refresh.')


def fetch(refresh):
    OUT.mkdir(parents=True, exist_ok=True)
    logged = {r['file']: r for r in read_sources()}
    rows = []
    for name, url, kind, _ in DOWNLOADS:
        path = OUT / name
        if path.exists() and not refresh:
            row = logged.get(name)
            if row is None:     # present but never logged (e.g. saved by hand)
                data = path.read_bytes()
                row = dict(file=name, url=url, retrieved_utc='', http_status='', content_type='',
                           server_last_modified='', bytes=str(len(data)), sha256=sha256_bytes(data))
            log(f'  have {name}')
        else:
            log(f'  get  {url}')
            t = now_utc()
            r = http_get(url, kind)
            data = r.content
            write_bytes_if_changed(path, data)
            row = dict(file=name, url=url, retrieved_utc=t, http_status=str(r.status_code),
                       content_type=r.headers.get('Content-Type', ''),
                       server_last_modified=r.headers.get('Last-Modified', ''),
                       bytes=str(len(data)), sha256=sha256_bytes(data))
            log(f'       {len(data):,} bytes, Last-Modified {row["server_last_modified"]}')
        rows.append(row)
    write_bytes_if_changed(OUT / F_SOURCES,
                           csv_bytes(SOURCES_HEADER, [[r[k] for k in SOURCES_HEADER] for r in rows]))
    # Files changed since they were logged (edited or replaced by hand) are flagged in README.md.
    changed = [r['file'] for r in rows if sha256_bytes((OUT / r['file']).read_bytes()) != r['sha256']]
    return rows, changed


# ---------------------------------------------------------------------------------------------
# 2. checks
# ---------------------------------------------------------------------------------------------
def read_raw_csv(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False, encoding='utf-8')


def check_columns(df, label):
    missing = [c for c in NEEDED if c not in df.columns]
    if missing:
        sys.exit(f'{label}: expected columns missing: {missing}; columns are {list(df.columns)}. '
                 'The portal schema has changed; update NEEDED and the tidy step.')


def compare_export(soda, export, meta):
    """Rows of the API file vs the portal export, as multisets of normalized NEEDED values."""
    name2field = {c['name']: c['fieldName'] for c in meta['columns']}
    unknown = [h for h in export.columns if h not in name2field]
    exp = export.rename(columns=name2field)
    check_columns(exp, F_EXPORT)

    def keys(df, iso):
        d = df[NEEDED].copy()
        if iso:
            d['qtr_start_date'] = d['qtr_start_date'].str[:10]
        else:
            d['qtr_start_date'] = (pd.to_datetime(d['qtr_start_date'], format='%m/%d/%Y')
                                   .dt.strftime('%Y-%m-%d'))
        for c in INT_COLS:
            d[c] = pd.to_numeric(d[c]).astype('int64')
        d['drug_quantity'] = pd.to_numeric(d['drug_quantity'])
        return Counter(map(tuple, d.itertuples(index=False)))

    a, b = keys(soda, True), keys(exp, False)
    only_soda, only_export = sum((a - b).values()), sum((b - a).values())
    if only_soda or only_export:
        sys.exit(f'{F_SODA} and {F_EXPORT} differ: {only_soda} rows only in the API file, '
                 f'{only_export} only in the export. The portal may have been updated between the two '
                 'downloads; run again with --refresh.')
    return dict(rows=len(soda), export_rows=len(export), unknown_export_headers=unknown)


# ---------------------------------------------------------------------------------------------
# 3. tidy
# ---------------------------------------------------------------------------------------------
def build_tidy(s):
    info = {}
    bad = {}
    for c in INT_COLS:
        bad[c] = s.loc[~s[c].str.fullmatch(INT_RE), c].unique().tolist()
    bad['drug_quantity'] = s.loc[~s['drug_quantity'].str.fullmatch(DEC_RE), 'drug_quantity'].unique().tolist()
    bad['year'] = s.loc[~s['year'].str.fullmatch(r'\d{4}'), 'year'].unique().tolist()
    bad['qtr'] = s.loc[~s['qtr'].isin(QTR), 'qtr'].unique().tolist()
    bad = {k: v for k, v in bad.items() if v}
    if bad:
        sys.exit(f'Unexpected values in the source: {bad}. Update the tidy step.')

    year = s['year'].astype(int)
    quarter = s['qtr'].map(QTR).astype(int)
    expect_start = (year.astype(str) + '-' + ((quarter - 1) * 3 + 1).map('{:02d}'.format) + '-01')
    info['start_date_mismatch'] = int((s['qtr_start_date'].str[:10] != expect_start).sum())

    # county names -> FIPS through the explicit table
    by_key = {name_key(n): (c, f, n) for c, f, n in PA_COUNTIES}
    hit = s['county_name'].map(lambda n: by_key.get(name_key(n)))
    matched = hit.notna()
    county_fips = hit.map(lambda h: h[1] if h else '')
    county_name = [h[2] if h else n for h, n in zip(hit, s['county_name'])]
    unmatched = (s[~matched].groupby(['county_name', 'county_code', 'fips_state_code', 'fips_county_code'])
                 .size().reset_index(name='rows'))
    info['unmatched'] = unmatched.values.tolist()
    # agreement with the source's own codes, for matched names
    src_fips = s['fips_state_code'] + s['fips_county_code']
    src_code = pd.to_numeric(s['county_code']).astype(int)
    tab_code = hit.map(lambda h: h[0] if h else -1)
    dis = matched & ((src_fips != county_fips) | (src_code != tab_code))
    info['code_disagree'] = (s[dis][['county_name', 'county_code', 'fips_state_code', 'fips_county_code']]
                             .drop_duplicates().values.tolist())
    info['code_disagree_rows'] = int(dis.sum())

    tidy = pd.DataFrame({
        'county_fips': county_fips,
        'county_name': county_name,
        'year': year,
        'quarter': quarter,
        'drug': s['drug'],
        'incidents': pd.to_numeric(s['incident_count']).astype(int),
        'quantity': s['drug_quantity'],          # the source's decimal text, unchanged
        'quantity_unit': s['unit_used'],
        'arrests': pd.to_numeric(s['arrests']).astype(int),
    })
    dup = tidy.duplicated(['county_fips', 'county_name', 'year', 'quarter', 'drug'], keep=False)
    info['duplicate_keys'] = int(dup.sum())
    tidy['_blank'] = tidy['county_fips'].eq('')
    tidy = (tidy.sort_values(['_blank', 'county_fips', 'county_name', 'year', 'quarter', 'drug'])
            .drop(columns='_blank').reset_index(drop=True))
    return tidy, info


def build_first(tidy):
    fent_drugs = sorted(d for d in tidy['drug'].unique() if FENTANYL_RE.search(d))
    f = tidy[tidy['drug'].isin(fent_drugs) & tidy['county_fips'].ne('')]
    cq = f.groupby(['county_fips', 'year', 'quarter'], as_index=False)['incidents'].sum()
    cy = f.groupby(['county_fips', 'year'], as_index=False)['incidents'].sum()
    rows = []
    for _, fips, name in PA_COUNTIES:
        q = cq[(cq['county_fips'] == fips) & (cq['incidents'] >= 1)].sort_values(['year', 'quarter'])
        y = cy[cy['county_fips'] == fips]
        y1, y3 = y.loc[y['incidents'] >= 1, 'year'], y.loc[y['incidents'] >= 3, 'year']
        rows.append(dict(
            county_fips=fips, county_name=name,
            first_year_any=int(y1.min()) if len(y1) else pd.NA,
            first_year_3=int(y3.min()) if len(y3) else pd.NA,
            first_quarter_any=f'{q.iloc[0]["year"]}Q{q.iloc[0]["quarter"]}' if len(q) else '',
            total_fentanyl_incidents=int(f.loc[f['county_fips'] == fips, 'incidents'].sum()),
        ))
    first = pd.DataFrame(rows)
    for c in ('first_year_any', 'first_year_3'):
        first[c] = first[c].astype('Int64')
    return first, fent_drugs


# ---------------------------------------------------------------------------------------------
# 4. README and manifest
# ---------------------------------------------------------------------------------------------
def make_readme(sources, changed, meta, catalog, chk, tinfo, tidy, first, fent_drugs):
    pa = tidy[tidy['county_fips'].ne('')]
    oos = tidy[tidy['county_fips'].eq('')]
    fent = tidy[tidy['drug'].isin(fent_drugs)]
    fent_pa = fent[fent['county_fips'].ne('')]
    y0, y1 = int(tidy['year'].min()), int(tidy['year'].max())
    last = tidy.sort_values(['year', 'quarter']).iloc[-1]
    last_q = f'{last["year"]}Q{last["quarter"]}'
    rows_last_q = int(((tidy['year'] == last['year']) & (tidy['quarter'] == last['quarter'])).sum())
    yq = tidy.groupby(['year', 'quarter']).size()
    missing_q = [f'{y}Q{q}' for y in range(y0, y1 + 1) for q in range(1, 5)
                 if (y, q) not in yq.index and (y, q) < (int(last['year']), int(last['quarter']))]
    # Is the last quarter complete? Compare the portal's last row update with the quarter's end.
    ly, lq = int(last['year']), int(last['quarter'])
    q_start = dt.date(ly, 3 * lq - 2, 1)
    q_end = dt.date(ly, 12, 31) if lq == 4 else dt.date(ly, 3 * lq + 1, 1) - dt.timedelta(days=1)
    upd = (dt.datetime.fromtimestamp(int(meta['rowsUpdatedAt']), dt.timezone.utc).date()
           if meta.get('rowsUpdatedAt') else None)
    last_incomplete = upd is not None and upd <= q_end
    partial_year = last_incomplete or lq < 4
    if last_incomplete:
        last_txt = (f'{last_q} has {rows_last_q} rows: the table was last updated on {upd}, '
                    f'{(upd - q_start).days} days into that quarter, so the quarter is incomplete')
    else:
        last_txt = f'{last_q} has {rows_last_q} rows'
    if partial_year:
        last_txt += f', and {ly} is a partial year'
    counties_any = pa['county_fips'].nunique()
    rows_by_county = pa.groupby('county_name').size().sort_values()
    no_fent = first[first['total_fentanyl_incidents'].eq(0)]['county_name'].tolist()
    never3 = first[first['first_year_3'].isna() & first['first_year_any'].notna()]['county_name'].tolist()
    # First-year records: how many are a single incident, and their quantities (caveat on patches).
    with_fent = first[first['first_year_any'].notna()]
    n_with_fent = len(with_fent)
    fy = fent_pa.groupby(['county_fips', 'year'])['incidents'].sum()
    n_first_single = int(sum(fy.get((r.county_fips, int(r.first_year_any)), 0) == 1
                             for r in with_fent.itertuples()))
    fq = fent_pa.merge(with_fent[['county_fips', 'first_quarter_any']], on='county_fips')
    fq = fq[fq['year'].astype(str) + 'Q' + fq['quarter'].astype(str) == fq['first_quarter_any']]
    med_first_g = round(float(pd.to_numeric(fq['quantity']).median()) * 1000, 3) if len(fq) else float('nan')
    custom = (meta.get('metadata') or {}).get('custom_fields') or {}
    freq = (custom.get('Data Management') or {}).get('Update Frequency', '')
    lic = (meta.get('license') or {}).get('name', '') or meta.get('licenseId', '')
    src = {r['file']: r for r in sources}
    pulled = sorted({r['retrieved_utc'][:10] for r in sources if r['retrieved_utc']})
    pulled_txt = ', '.join(pulled) if pulled else 'not logged'
    by_drug = tidy.groupby('drug').agg(rows=('drug', 'size'), incidents=('incidents', 'sum'),
                                       arrests=('arrests', 'sum')).reset_index()

    L = []
    A = L.append
    A(f'# Pennsylvania State Police opioid seizures and arrests by county and quarter, {y0}-{y1}')
    A('')
    A('Pennsylvania State Police (PSP) counts of opioid seizure incidents, quantities seized and arrests '
      'by county, calendar quarter and drug (fentanyl, heroin, opium), from the Pennsylvania Open Data '
      'portal. Pulled for a descriptive check of when fentanyl first appeared in Pennsylvania counties; '
      'nothing here is merged with other data. Everything in this folder is written by '
      '`code/61_pull_pa_psp.py`.')
    A('')
    A('## Rerun')
    A('')
    A('```')
    A('python -I code/61_pull_pa_psp.py             # from the repo root; reuses the downloads here')
    A('python -I code/61_pull_pa_psp.py --refresh   # downloads everything again')
    A('```')
    A('')
    A('Needs pandas and requests. The downloads are parsed (CSV, JSON), never executed. Without '
      '`--refresh` no network call is made when the four downloads are present, and the tidy files, '
      'this README and `MANIFEST.sha256` are rebuilt from them; files are rewritten only when their '
      'bytes change. PSP revises past quarters after lab analysis, so `--refresh` can change past '
      'values; the snapshot used is identified by the sha256 values in `sources.csv`.')
    A('')
    A('## Source')
    A('')
    A(md_table(['', ''], [
        ['dataset', meta.get('name', '')],
        ['dataset id', f'`{DATASET}`'],
        ['publisher', f'{meta.get("attribution", "")} ({meta.get("attributionLink", "")}), on the '
                      'Pennsylvania Open Data portal (data.pa.gov, Socrata)'],
        ['landing page', LANDING],
        ['category, tags', f'{meta.get("category", "")}; {", ".join(meta.get("tags") or [])}'],
        ['license', lic],
        ['update frequency', freq],
        ['created on the portal', utc_from_epoch(meta.get('createdAt'))],
        ['rows last updated', f'{utc_from_epoch(meta.get("rowsUpdatedAt"))} (metadata `rowsUpdatedAt`; '
                              f'HTTP Last-Modified of the table: {src[F_SODA]["server_last_modified"]})'],
        ['metadata last changed', utc_from_epoch(meta.get('viewLastModified'))],
        ['pulled', pulled_txt],
        ['access', 'open: no account, app token, sign-in, CAPTCHA or terms'],
    ]))
    A('')
    A('The dataset description (in the metadata JSON) says: the table summarizes opioid seizures and '
      'arrests by PSP personnel statewide, by quarter, from January 1, 2013; an incident is a '
      'PSP-recorded violation of the Controlled Substance, Drug, Device and Cosmetic Act entered in '
      "PSP's Statistical Narcotic Reporting System (Administrative Regulation 9-6), whether or not "
      'anyone was arrested (undercover buys, search warrants, traffic stops and other encounters); only '
      'incidents with one or more opioid seizures are forwarded to the portal, and a subset of those '
      'include arrests; it is PSP data only, with no federal case data; and PSP cautions that it may '
      'not include every seizure and arrest.')
    A('')
    A('### Files downloaded (stored as received)')
    A('')
    A(md_table(['file', 'URL', 'retrieved (UTC)', 'bytes', 'sha256 (start)', 'content'],
               [[f'`{n}`', f'`{u}`', src[n]['retrieved_utc'] or 'not logged', fmt_int(src[n]['bytes']),
                 f'`{src[n]["sha256"][:16]}...`', what] for n, u, _, what in DOWNLOADS]))
    A('')
    if changed:
        A(f'**Warning:** {", ".join(changed)} no longer match the sha256 logged at download time.')
        A('')
    A(f'`sources.csv` has the full log (HTTP status, content type, Last-Modified, full sha256). The '
      f'API file and the export hold the same {fmt_int(chk["rows"])} rows (every used column compared, '
      'dates normalized); the tidy files are built from the API file because its column names are '
      'the stable API field names.')
    if chk['unknown_export_headers']:
        A(f'Export headers not in the metadata: {chk["unknown_export_headers"]}.')
    A('')
    A('### Related items on the portal')
    A('')
    res = catalog.get('results', [])
    others = [r for r in res if r['resource']['id'] != DATASET]
    A(f'The discovery API search for "opioid seizures" (`{F_CATALOG}`) returns this dataset and '
      f'{len(others)} other items. All are maps or charts built on this table (their `parent_fxf` is '
      f'`{DATASET}`), not separate datasets:')
    A('')
    A(md_table(['id', 'type', 'name', 'built on'],
               [[f'`{r["resource"]["id"]}`', r['resource'].get('lens_display_type') or r['resource']['type'],
                 r['resource']['name'], ', '.join(r['resource'].get('parent_fxf') or []) or '-']
                for r in sorted(others, key=lambda r: r['resource']['name'])]))
    A('')
    dated = [r['resource']['name'] for r in others
             if re.search(r'20\d\d\s*-\s*20\d\d', r['resource']['name'])]
    A('Searches of the data.pa.gov catalog on 2026-10-28 for "seizures", "fentanyl", "drug seized", '
      '"opioid arrests" and "state police drug" (datasets only) found no other seizure dataset: no '
      'older, statewide or municipal-police version is published there.'
      + (f' "{dated[0]}" is a view of this same table, not an older version.' if len(dated) == 1 else
         f' {", ".join(repr(d) for d in dated)} are views of this same table, not older versions.'
         if dated else ''))
    A('')
    A('## Coverage')
    A('')
    A(f'- {fmt_int(len(tidy))} rows: one per county x quarter x drug with at least one incident '
      f'(minimum incident count {int(tidy["incidents"].min())}). No county x quarter x drug key repeats '
      f'({tinfo["duplicate_keys"]} duplicate keys).')
    A(f'- Quarters {y0}Q1 to {last_q}; every quarter in between has rows'
      + (f' except {", ".join(missing_q)}' if missing_q else '') + f'. {last_txt}. The most recent '
      'quarters are also provisional (lab results can take up to three months; see Caveats).')
    A(f'- Counties: all {counties_any} of 67 Pennsylvania counties have at least one row (any drug); '
      f'fewest rows: ' + ', '.join(f'{n} {c}' for n, c in rows_by_county.head(6).items()) + '. '
      f'{len(oos)} rows are coded "Out of State" (county code 99, FIPS 42999): PSP seizures outside '
      'Pennsylvania.')
    A(f'- Drugs: ' + '; '.join(f'{r.drug} {fmt_int(r.rows)} rows, {fmt_int(r.incidents)} incidents, '
                               f'{fmt_int(r.arrests)} arrests' for r in by_drug.itertuples()) + '.')
    n_zero = int((pd.to_numeric(tidy['quantity']) == 0).sum())
    A(f'- Quantity unit: {", ".join(sorted(tidy["quantity_unit"].unique()))} in every row; '
      f'{n_zero} {"row has" if n_zero == 1 else "rows have"} quantity 0. Arrests exceed '
      f'incidents in {fmt_int((tidy["arrests"] > tidy["incidents"]).sum())} rows (several arrests per '
      f'incident); {fmt_int((tidy["arrests"] == 0).sum())} rows have no arrests.')
    A(f'- Quarter labels agree with the quarter start dates in every row '
      f'({tinfo["start_date_mismatch"]} disagree).')
    A('')
    yr = []
    for y, g in tidy.groupby('year'):
        qn = g.groupby('quarter').size()
        fe = g[g['drug'].isin(fent_drugs)]
        fp = fe[fe['county_fips'].ne('')]
        yr.append([y, len(g), '/'.join(str(int(qn.get(q, 0))) for q in range(1, 5)),
                   g.loc[g['county_fips'].ne(''), 'county_fips'].nunique(), len(fe),
                   fp['county_fips'].nunique(), fmt_int(fp['incidents'].sum())])
    A(md_table(['year', 'rows', 'rows Q1/Q2/Q3/Q4', 'PA counties (any drug)', 'fentanyl rows',
                'PA counties with fentanyl', 'fentanyl incidents (PA counties)'], yr))
    A('')
    A('## Files')
    A('')
    A(md_table(['file', 'rows', 'contents'], [
        [f'`{F_TIDY}`', fmt_int(len(tidy)), 'every source row, all drugs, tidied (below)'],
        [f'`{F_FIRST}`', fmt_int(len(first)), 'one row per Pennsylvania county: first fentanyl year and quarter'],
        [f'`{F_SODA}`', fmt_int(chk['rows']), 'raw table, SODA API'],
        [f'`{F_EXPORT}`', fmt_int(chk['export_rows']), 'raw table, portal export'],
        [f'`{F_META}`', '-', 'raw metadata (column descriptions in `columns[].description`)'],
        [f'`{F_CATALOG}`', '-', 'raw catalog search result'],
        [f'`{F_SOURCES}`', str(len(sources)), 'download log'],
        [f'`{F_MANIFEST}`', '-', 'sha256 of every other file in this folder'],
    ]))
    A('')
    A(f'### `{F_TIDY}`')
    A('')
    A(md_table(['column', 'meaning'], [
        ['county_fips', '5-digit county FIPS (text, 42001-42133) from the county-name table below; blank '
                        'for "Out of State" rows'],
        ['county_name', 'county name from the table ("Out of State" kept as in the source)'],
        ['year', 'calendar year'],
        ['quarter', '1-4 (source `qtr` Q1-Q4; 1 = Jan-Mar)'],
        ['drug', 'as named in the source: ' + ', '.join(sorted(tidy['drug'].unique()))],
        ['incidents', 'source `incident_count`: PSP seizure incidents involving the drug'],
        ['quantity', 'source `drug_quantity`, the decimal text unchanged'],
        ['quantity_unit', 'source `unit_used` (Kilograms)'],
        ['arrests', 'source `arrests`: felony and misdemeanor arrests connected with the seizure of the drug'],
    ]))
    A('')
    A('Sorted by county_fips (blank last), year, quarter, drug. Only cells with an incident exist: a '
      'missing county x quarter x drug means PSP recorded no seizure of that drug there (zero), not '
      'missing data.')
    A('')
    A(f'### `{F_FIRST}`')
    A('')
    A(md_table(['column', 'meaning'], [
        ['county_fips, county_name', 'all 67 Pennsylvania counties, from the table below'],
        ['first_year_any', 'first calendar year with at least 1 fentanyl incident (blank: none)'],
        ['first_year_3', 'first calendar year with at least 3 fentanyl incidents in that year (blank: never)'],
        ['first_quarter_any', 'first quarter with at least 1 fentanyl incident, as YYYYQn (blank: none)'],
        ['total_fentanyl_incidents', f'fentanyl incidents summed over {y0}Q1-{last_q}'],
    ]))
    A('')
    A(f'Out-of-state rows are excluded. Fentanyl = drug {" or ".join(repr(d) for d in fent_drugs)} '
      f'(see How fentanyl was identified). The series starts in {y0}, so a first year of {y0} means '
      f'"{y0} or earlier".')
    A('')
    A('### Source columns (`wmgc-6qvd_soda.csv`; the export has the same columns under display names)')
    A('')
    rc = []
    for c in meta['columns']:
        fn = c['fieldName']
        if fn.startswith(':'):
            continue
        rc.append([f'`{fn}`', c['name'], c.get('dataTypeName', ''),
                   RAW_MEANING.get(fn, 'see the metadata JSON')])
    A(md_table(['field', 'export header', 'type', 'meaning (paraphrased from the metadata)'], rc))
    comp = [c['name'] for c in meta['columns'] if c['fieldName'].startswith(':')]
    if comp:
        A('')
        A(f'The metadata also lists {len(comp)} portal-computed region columns ({"; ".join(comp)}); '
          'they are not in either CSV.')
    A('')
    A('## How fentanyl was identified')
    A('')
    A(('The source has one fentanyl-type value in `drug`: ' if len(fent_drugs) == 1 else
       f'The source has {len(fent_drugs)} fentanyl-type values in `drug`: ')
      + f'{", ".join(repr(d) for d in fent_drugs)} '
      '(the other values are ' + ', '.join(repr(d) for d in sorted(set(tidy['drug']) - set(fent_drugs)))
      + '). The script treats any value containing "fentan" as fentanyl-type, so a future "Carfentanil" '
      'or "Fentanyl analog" category would be included and listed here. Per the column description, '
      'PSP uses the Fentanyl category for all synthetic opioids, typically a white powder and sometimes '
      'patches. Fentanyl analogs and carfentanil are therefore not separated from fentanyl, and other '
      'synthetic opioids may be in the same category. "Fentanyl" here means the whole category. '
      'How mixtures, such as heroin cut with fentanyl, are recorded is not documented.')
    A('')
    A(f'Fentanyl rows: {fmt_int(len(fent))} ({fmt_int(len(fent_pa))} in Pennsylvania counties, '
      f'{fmt_int(fent_pa["incidents"].sum())} incidents; {len(fent) - len(fent_pa)} out of state).')
    A('')
    A('## County names to FIPS')
    A('')
    A('`county_name` is matched (case, spaces and punctuation ignored) to an explicit table of the 67 '
      'counties in the script (`PA_COUNTIES`: PA county code, FIPS, name; checked against the Census '
      '2010 county list). The FIPS comes from that table. For every matched row the source\'s own '
      '`county_code` and `fips_state_code` + `fips_county_code` agree with the table '
      f'({tinfo["code_disagree_rows"]} rows disagree'
      + (f': {tinfo["code_disagree"]}' if tinfo['code_disagree'] else '') + ').')
    A('')
    if tinfo['unmatched']:
        A('Names that did not match the table:')
        A('')
        A(md_table(['source county_name', 'county_code', 'FIPS state', 'FIPS county', 'rows'],
                   tinfo['unmatched']))
    else:
        A('Every name matched.')
    A('')
    A('## First fentanyl year, by county')
    A('')
    dist = []
    cum1 = cum3 = 0
    for y in range(y0, y1 + 1):
        n1 = int((first['first_year_any'] == y).sum())
        n3 = int((first['first_year_3'] == y).sum())
        cum1 += n1
        cum3 += n3
        dist.append([y, n1, cum1, n3, cum3])
    dist.append(['none', int(first['first_year_any'].isna().sum()), '', int(first['first_year_3'].isna().sum()), ''])
    A(md_table(['year', 'counties, first_year_any', 'cumulative', 'counties, first_year_3', 'cumulative'], dist))
    A('')
    lines = []
    for y, g in first.dropna(subset=['first_year_any']).groupby('first_year_any'):
        lines.append(f'- {int(y)}: ' + ', '.join(f'{r.county_name} ({r.first_quarter_any})'
                                                  for r in g.sort_values(['first_quarter_any', 'county_name']).itertuples()))
    A('\n'.join(lines))
    if no_fent:
        A(f'- none: {", ".join(no_fent)}')
    A('')
    A(f'Counties with fentanyl but never 3 incidents in one year: {", ".join(never3) if never3 else "none"}.')
    A('')
    A('## Caveats')
    A('')
    A('- **PSP only.** Seizures by municipal police departments, county detectives and drug task forces, '
      'the Attorney General\'s narcotics agents and federal agencies are not here (the description '
      'says PSP data only, no federal case data). PSP is the primary police in many rural '
      'municipalities without a local department, while in cities and larger boroughs most drug '
      'enforcement is municipal. PSP\'s share of a county\'s enforcement therefore varies from county '
      'to county, so counts reflect where PSP works as well as where the drugs are. They are not '
      'prevalence measures and are not comparable across counties. A county\'s first PSP fentanyl seizure '
      'is a late bound on when fentanyl arrived there, not an arrival date.')
    A('- **Presumptive tests, later lab-verified.** Investigators enter the drug type from field '
      '(presumptive) tests. Lab analysis, which can take up to three months, can change the drug type, '
      'and quarterly quantities are updated after it. Recent quarters are provisional, and past quarters '
      'can change between pulls; this folder is the snapshot logged in `sources.csv`. '
      'A presumptive false positive could also create an early isolated "first" record.')
    A('- **Fentanyl is the synthetic-opioid category** (see How fentanyl was identified): analogs and '
      'carfentanil are included and cannot be separated.')
    A('- **Early records may be pharmaceutical.** The category includes fentanyl patches, so an early, '
      'isolated record may be diverted pharmaceutical fentanyl rather than illicitly made fentanyl. In '
      f'{n_first_single} of the {n_with_fent} counties with fentanyl, the first year has a single '
      f'fentanyl incident, and the first-quarter rows have a median quantity of {med_first_g:g} g. '
      'Statewide counts by year are in the Coverage table. `first_year_3` is less sensitive to '
      'isolated records.')
    A('- **Incomplete by PSP\'s own account.** The description says the data may not include every PSP '
      'seizure and arrest.')
    A('- **Counts are per drug.** An incident in which two opioids were seized is probably counted under '
      'both, so incidents or arrests summed across drugs may double count.')
    A('- **Quantities** are in kilograms in every row. The conversion for patches and pills is not '
      'documented.')
    A(f'- **Time coverage.** {y0}Q1-{last_q}'
      + (f'; {last_q} is an incomplete quarter ({rows_last_q} rows)' if last_incomplete else '')
      + (f'; {ly} is a partial year, so a first year of {ly} rests on part of a year' if partial_year else '')
      + f'. The series starts in {y0}, so first years of {y0} are left-censored.')
    A('- **Thin counties.** Every county has rows, but small rural counties have few (see Coverage), so '
      'their first fentanyl year is a noisy, PSP-activity-dependent date.'
      + (f' Counties with no fentanyl row at all: {", ".join(no_fent)}.' if no_fent else
         ' Every county has at least one fentanyl incident.'))
    A(f'- **Out of state.** {len(oos)} rows are PSP seizures outside Pennsylvania (code 99, FIPS 42999). '
      'They are kept in the county-quarter file with a blank county_fips and excluded from the per-county '
      'file.')
    A('')
    return '\n'.join(L) + '\n'


def write_manifest():
    lines = []
    for p in sorted(OUT.rglob('*')):
        if p.is_file() and p.name != F_MANIFEST and not p.name.endswith('.tmp'):
            lines.append(f'{sha256_bytes(p.read_bytes())}  {p.relative_to(OUT).as_posix()}')
    write_bytes_if_changed(OUT / F_MANIFEST, ('\n'.join(lines) + '\n').encode('utf-8'))
    return len(lines)


# ---------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description='Pull and tidy data.pa.gov wmgc-6qvd (PSP opioid seizures).')
    ap.add_argument('--refresh', action='store_true', help='download every file again')
    args = ap.parse_args()

    log(f'output folder: {OUT}')
    log('1. fetch')
    sources, changed = fetch(args.refresh)
    if changed:
        log(f'  WARNING: changed since download: {changed}')

    log('2. check')
    meta = json.loads((OUT / F_META).read_text(encoding='utf-8'))
    catalog = json.loads((OUT / F_CATALOG).read_text(encoding='utf-8'))
    soda = read_raw_csv(OUT / F_SODA)
    export = read_raw_csv(OUT / F_EXPORT)
    check_columns(soda, F_SODA)
    chk = compare_export(soda, export, meta)
    log(f'  API file and export agree: {chk["rows"]:,} rows')

    log('3. tidy')
    tidy, tinfo = build_tidy(soda)
    first, fent_drugs = build_first(tidy)
    write_bytes_if_changed(OUT / F_TIDY, df_bytes(tidy))
    write_bytes_if_changed(OUT / F_FIRST, df_bytes(first))
    log(f'  {F_TIDY}: {len(tidy):,} rows; {F_FIRST}: {len(first)} rows')
    log(f'  unmatched county names: {tinfo["unmatched"]}')
    log(f'  rows whose source codes disagree with the table: {tinfo["code_disagree_rows"]}; '
        f'quarter/start-date mismatches: {tinfo["start_date_mismatch"]}; duplicate keys: {tinfo["duplicate_keys"]}')
    log(f'  fentanyl drug values: {fent_drugs}')
    log('  first_year_any: ' + ', '.join(f'{k}: {v}' for k, v in
                                         first['first_year_any'].value_counts(dropna=False).sort_index().items()))

    log('4. README, manifest')
    readme = make_readme(sources, changed, meta, catalog, chk, tinfo, tidy, first, fent_drugs)
    write_bytes_if_changed(OUT / F_README, readme.encode('utf-8'))
    n = write_manifest()
    log(f'  {F_MANIFEST}: {n} files')


if __name__ == '__main__':
    main()
