"""Pull county-to-county flows of PEOPLE (movers and commuters), to set against goods-flow connectivity.

  1. IRS SOI county-to-county migration, every year pair posted from 2011-2012 on
       -> data/raw/irs_migration/   raw inflow/outflow CSVs, each year's users guide, irs_county_flows.csv
  2. ACS 5-year county-to-county commuting flows, 2009-2013, 2011-2015, 2016-2020
       -> data/raw/acs_commuting/   raw Table 1 workbooks, acs_commuting_flows.csv
  (LEHD LODES is published only as block-level OD files; there is no county-to-county file to pull.)

Re-runnable: raw files already on disk are not downloaded again (delete one to re-fetch it).
The tidy CSVs, README.md, downloads.tsv and MANIFEST.sha256 are rebuilt from the raw files on every run.
Downloads are untrusted data; run with the isolated interpreter:  python -I code/52_pull_people_flows.py
Needs pandas, openpyxl, requests; pypdf (optional) reads thresholds from the IRS users guides.
"""
import csv
import datetime as dt
import hashlib
import io
import re
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / 'data' / 'raw'
IRS_DIR = RAW / 'irs_migration'
ACS_DIR = RAW / 'acs_commuting'
SCRIPT = 'code/52_pull_people_flows.py'

UA = ('Mozilla/5.0 (Windows NT 10.0; Win64; x64) '
      'county-research-data-pull/1.0 (academic research; public county flow tables)')
PAUSE = 1.5  # seconds before every request

IRS_HOME = 'https://www.irs.gov/statistics/soi-tax-stats-migration-data'
IRS_PUB = 'https://www.irs.gov/pub/irs-soi/'
IRS_FIRST = 2011        # first year of the 2011+ series (2011-2012)
IRS_KNOWN_LAST = 2022   # last pair posted when this script was written: 2022-2023
IRS_EXTRA_DOCS = {'soi-a-inmig-id1509.pdf':
                  'SOI Bulletin (Summer 2015), "SOI Migration Data: A New Approach" - why the 2011+ series differs '
                  'from earlier years (linked from the landing page)'}

ACS_GUIDE = 'https://www.census.gov/topics/employment/commuting/guidance/flows.html'
ACS = [
    dict(period='2009-2013', end=2013,
         page='https://www.census.gov/data/tables/time-series/demo/commuting/commuting-flows.html',
         url='https://www2.census.gov/programs-surveys/commuting/tables/time-series/commuting-flows/table1.xlsx',
         local='xlsx/acs_2009_2013_table1.xlsx'),
    dict(period='2011-2015', end=2015,
         page='https://www.census.gov/data/tables/2015/demo/metro-micro/commuting-flows-2015.html',
         url='https://www2.census.gov/programs-surveys/demo/tables/metro-micro/2015/commuting-flows-2015/table1.xlsx',
         local='xlsx/acs_2011_2015_table1.xlsx'),
    dict(period='2016-2020', end=2020,
         page='https://www.census.gov/data/tables/2020/demo/metro-micro/commuting-flows-2020.html',
         url='https://www2.census.gov/programs-surveys/demo/tables/metro-micro/2020/commuting-flows-2020/table1.xlsx',
         local='xlsx/acs_2016_2020_table1.xlsx'),
]

# county-code changes that show up inside 2009-2023 (explanations for the README tables)
FIPS_NOTES = {
    '02158': 'Kusilvak Census Area, AK: new code for 02270 Wade Hampton (2015)',
    '02270': 'Wade Hampton Census Area, AK: renamed Kusilvak and recoded 02158 (2015)',
    '02261': 'Valdez-Cordova Census Area, AK: split into 02063 Chugach and 02066 Copper River (2019)',
    '02063': 'Chugach Census Area, AK: created from 02261 (2019)',
    '02066': 'Copper River Census Area, AK: created from 02261 (2019)',
    '46102': 'Oglala Lakota County, SD: new code for 46113 Shannon (2015)',
    '46113': 'Shannon County, SD: renamed Oglala Lakota and recoded 46102 (2015)',
    '51515': 'Bedford city, VA: merged into 51019 Bedford County (2013)',
    '15005': 'Kalawao County, HI (about 80 residents): appears only when it has a row',
}
for _c in ['09001', '09003', '09005', '09007', '09009', '09011', '09013', '09015']:
    FIPS_NOTES[_c] = 'Connecticut county: replaced by the nine planning regions 09110-09190 as county equivalents'
for _c in ['09110', '09120', '09130', '09140', '09150', '09160', '09170', '09180', '09190']:
    FIPS_NOTES[_c] = 'Connecticut planning region (county equivalent replacing the eight counties)'

SESSION = requests.Session()
SESSION.headers['User-Agent'] = UA
MAGIC = {'.pdf': b'%PDF', '.xlsx': b'PK\x03\x04'}


# ------------------------------------------------------------------------------------------- download
class NotFound(Exception):
    pass


def get(url, tries=4):
    """GET with a pause before every request and retries on transient errors; NotFound on 404/410."""
    err = None
    for attempt in range(1, tries + 1):
        time.sleep(PAUSE)
        try:
            r = SESSION.get(url, timeout=300)
        except requests.RequestException as e:
            err = e
        else:
            if r.status_code == 200:
                return r
            if r.status_code in (404, 410):
                raise NotFound(f'{r.status_code} {url}')
            err = RuntimeError(f'HTTP {r.status_code} {url}')
            if r.status_code not in (403, 408, 429, 500, 502, 503, 504):
                break
        print(f'  retry {attempt}/{tries} after: {err}', flush=True)
        time.sleep(5 * attempt)
    raise RuntimeError(f'giving up on {url}: {err}')


def probe(url):
    """HTTP status of a HEAD request (None if the server could not be reached)."""
    time.sleep(PAUSE)
    try:
        return SESSION.head(url, timeout=60, allow_redirects=True).status_code
    except requests.RequestException:
        return None


def looks_right(name, content):
    ext = Path(name).suffix.lower()
    if ext in MAGIC:
        return content[:len(MAGIC[ext])] == MAGIC[ext]
    if ext == '.csv':  # IRS flow CSVs start with their header, never with HTML
        return content[:12].lower().startswith((b'y1_statefips', b'y2_statefips'))
    return True


class Log:
    """downloads.tsv: one row per raw file (local path, URL, bytes, server Last-Modified, when fetched)."""
    COLS = ['file', 'url', 'bytes', 'http_last_modified', 'retrieved_utc']

    def __init__(self, folder):
        self.path = folder / 'downloads.tsv'
        self.rows = {}
        if self.path.exists():
            with open(self.path, newline='', encoding='utf-8') as f:
                for row in csv.DictReader(f, delimiter='\t'):
                    self.rows[row['file']] = row

    def save(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with open(self.path, 'w', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, self.COLS, delimiter='\t', lineterminator='\n')
            w.writeheader()
            for k in sorted(self.rows):
                w.writerow(self.rows[k])

    def pulled(self):
        days = sorted({r['retrieved_utc'][:10] for r in self.rows.values() if r.get('retrieved_utc')})
        return days[0] if len(days) == 1 else (f'{days[0]} to {days[-1]}' if days else 'unknown')


def download(url, folder, rel, log):
    """Fetch url to folder/rel unless already there. Returns True if the file is present afterwards."""
    dest = folder / rel
    if dest.exists() and dest.stat().st_size > 0:
        if rel not in log.rows:
            mtime = dt.datetime.fromtimestamp(dest.stat().st_mtime, dt.timezone.utc)
            log.rows[rel] = dict(file=rel, url=url, bytes=dest.stat().st_size, http_last_modified='',
                                 retrieved_utc=mtime.strftime('%Y-%m-%dT%H:%M:%SZ') + ' (file mtime)')
        return True
    try:
        r = get(url)
    except NotFound as e:
        print(f'  missing: {e}', flush=True)
        return False
    if not looks_right(rel, r.content):
        raise RuntimeError(f'{url} did not return the expected file type (got {r.content[:60]!r})')
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + '.part')
    tmp.write_bytes(r.content)
    tmp.replace(dest)
    log.rows[rel] = dict(file=rel, url=url, bytes=len(r.content),
                         http_last_modified=r.headers.get('Last-Modified', ''),
                         retrieved_utc=dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
    log.save()
    print(f'  got {rel} ({len(r.content) / 1e6:.1f} MB)', flush=True)
    return True


# ------------------------------------------------------------------------------------------- helpers
def write_csv(df, path):
    tmp = path.with_name(path.name + '.part')
    df.to_csv(tmp, index=False, lineterminator='\n')
    tmp.replace(path)


def write_manifest(folder):
    lines = []
    for p in sorted(folder.rglob('*')):
        if p.is_file() and p.name != 'MANIFEST.sha256' and not p.name.endswith('.part'):
            lines.append(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(folder).as_posix()}')
    (folder / 'MANIFEST.sha256').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
    return len(lines)


def folder_mb(folder):
    return sum(p.stat().st_size for p in folder.rglob('*') if p.is_file()) / 1e6


def md_table(header, rows):
    out = ['| ' + ' | '.join(header) + ' |', '|' + '|'.join('---' for _ in header) + '|']
    out += ['| ' + ' | '.join(str(v) for v in r) + ' |' for r in rows]
    return '\n'.join(out)


def runs(stats, key, label='pair'):
    """'v1 (a to b); v2 (c to d)' for consecutive stretches of the same value of stats[i][key]."""
    out = []
    for s_ in stats:
        if out and out[-1][0] == s_[key]:
            out[-1][2] = s_[label]
        else:
            out.append([s_[key], s_[label], s_[label]])
    return '; '.join(f'{v} ({a}{"" if a == b else " to " + b})' for v, a, b in out)


def code_changes(universe, labels, names):
    """Rows (code, explanation, first, last, n present) for codes not present in every period."""
    out = []
    for c in sorted(set().union(*universe.values())):
        have = [k for k in labels if c in universe[k]]
        if len(have) != len(labels):
            out.append((c, FIPS_NOTES.get(c, names.get(c, '')), have[0], have[-1], f'{len(have)} of {len(labels)}'))
    return out


# ------------------------------------------------------------------------------------------- IRS
IN_COLS = ['y2_statefips', 'y2_countyfips', 'y1_statefips', 'y1_countyfips', 'y1_state', 'y1_countyname',
           'n1', 'n2', 'agi']
OUT_COLS = ['y1_statefips', 'y1_countyfips', 'y2_statefips', 'y2_countyfips', 'y2_state', 'y2_countyname',
            'n1', 'n2', 'agi']
KEY = ['y1_statefips', 'y1_countyfips', 'y2_statefips', 'y2_countyfips']
CLASSES = ['county', 'non-migrants', 'total', 'other flows', 'foreign', 'state header']


def irs_pairs():
    """Start years of the posted year pairs from 2011-2012 on (landing page; fixed list if offline)."""
    try:
        html = get(IRS_HOME).text
        found = {int(a) for a, b in re.findall(r'soi-tax-stats-migration-data-(\d{4})-(\d{4})', html)
                 if int(b) == int(a) + 1 and int(a) >= IRS_FIRST}
    except Exception as e:  # offline: fall back to what was posted when the script was written
        print(f'  IRS landing page unavailable ({e}); using 2011-{IRS_KNOWN_LAST + 1}', flush=True)
        found = set()
    return sorted(found | set(range(IRS_FIRST, IRS_KNOWN_LAST + 1)))


def yy(y):
    return f'{y % 100:02d}{(y + 1) % 100:02d}'


def irs_files(y):
    s = yy(y)
    return [(f'csv/countyinflow{s}.csv', IRS_PUB + f'countyinflow{s}.csv'),
            (f'csv/countyoutflow{s}.csv', IRS_PUB + f'countyoutflow{s}.csv'),
            (f'docs/{s}inpublicmigdoc.pdf', IRS_PUB + f'{s}inpublicmigdoc.pdf')]


def pull_irs():
    print('IRS SOI county-to-county migration ->', IRS_DIR, flush=True)
    log = Log(IRS_DIR)
    missing, years = [], []
    for y in irs_pairs():
        ok = []
        for rel, url in irs_files(y):
            ok.append(download(url, IRS_DIR, rel, log))
            if not ok[-1]:
                missing.append(url)
        if ok[0] and ok[1]:
            years.append(y)
    for name in IRS_EXTRA_DOCS:
        if not download(IRS_PUB + name, IRS_DIR, 'docs/' + name, log):
            missing.append(IRS_PUB + name)
    log.save()
    nxt = IRS_PUB + f'countyinflow{yy(max(years) + 1)}.csv' if years else None
    return years, missing, log, (nxt, probe(nxt) if nxt else None)


def read_irs(path, cols):
    raw = path.read_bytes()
    try:
        txt = raw.decode('utf-8')
    except UnicodeDecodeError:
        txt = raw.decode('latin-1')  # the files are single-byte (e.g. the n-tilde in Dona Ana County)
    x = pd.read_csv(io.StringIO(txt), dtype=str, keep_default_na=False)
    x.columns = [c.strip().lower() for c in x.columns]
    if list(x.columns) != cols:
        raise ValueError(f'{path.name}: unexpected columns {list(x.columns)}')
    for c in cols:
        x[c] = x[c].str.strip()
    unpadded = bool((x[cols[0]].str.len() < 2).any())  # 2020-2021 and 2021-2022 drop the leading zeros
    for c in cols[:4]:
        x[c] = x[c].str.zfill(2 if c.endswith('statefips') else 3)
    for c in ('n1', 'n2', 'agi'):
        x[c] = x[c].astype('int64')
    return x, unpadded


def irs_classify(x, home, other):
    """Label each row: county (a county-to-county flow) or one of the summary-row types."""
    s = x[f'{other}_statefips'].astype(int)
    c = x[f'{other}_countyfips']
    cls = pd.Series('', index=x.index, dtype=object)
    cls[(s >= 1) & (s <= 56)] = 'county'
    same = (x[f'{other}_statefips'] == x[f'{home}_statefips']) & (x[f'{other}_countyfips'] == x[f'{home}_countyfips'])
    cls[same] = 'non-migrants'
    cls[s.isin([96, 97, 98])] = 'total'
    cls[(s == 57) & c.isin(['001', '003', '005', '007'])] = 'foreign'
    cls[s.isin([58, 59]) | ((s == 57) & (c == '009'))] = 'other flows'
    cls[x[f'{home}_countyfips'] == '000'] = 'state header'
    if (cls == '').any():
        raise ValueError(f'unclassified rows:\n{x[cls == ""].head()}')
    return cls


def county_rows(x, cls):
    cc = x[cls == 'county']
    ndup = int(cc.duplicated().sum())
    cc = cc.drop_duplicates()
    if cc.duplicated(KEY).any():
        raise ValueError('conflicting duplicate county pairs')
    return cc, ndup


def guide_facts(pdf):
    """(county disclosure threshold, meaning of N2) read from a users guide; '?' if not readable."""
    try:
        import pypdf
        t = ' '.join(' '.join((p.extract_text() or '') for p in pypdf.PdfReader(pdf).pages).split())
    except Exception:
        return '?', '?'
    m = re.search(r'[Cc]ounty-to-[Cc]ounty migration flows,? a cell must have at least (\d+) returns', t)
    n2 = re.search(r'N2 Number of (\w+)', t)
    return (m.group(1) if m else '?'), (n2.group(1) if n2 else '?')


def build_irs(years, log, nxt):
    tidy, stats, kinds, universe, names = [], [], {}, {}, {}
    for y in years:
        s, end = yy(y), y + 1
        x, unpadded = read_irs(IRS_DIR / f'csv/countyinflow{s}.csv', IN_COLS)
        cls = irs_classify(x, home='y2', other='y1')
        for k, v in cls.value_counts().items():
            kinds.setdefault(k, {})[end] = int(v)
        cc, ndup = county_rows(x, cls)
        t = pd.DataFrame({'origin_fips': cc.y1_statefips + cc.y1_countyfips,
                          'dest_fips': cc.y2_statefips + cc.y2_countyfips,
                          'end_year': end,
                          'n1': cc.n1.astype('Int64'), 'n2': cc.n2.astype('Int64'), 'agi': cc.agi.astype('Int64')})
        t.loc[(t.n1 == -1).values, ['n1', 'n2', 'agi']] = pd.NA  # -1 = suppressed; never seen in county rows
        t.loc[(t.n2 == -1).fillna(False).values, 'n2'] = pd.NA
        tidy.append(t)
        # county universe (counties with a row of their own in the inflow file, plus origins) and names
        home = x[x.y2_countyfips != '000']
        universe[end] = set(home.y2_statefips + home.y2_countyfips) | set(t.origin_fips)
        nm = x[cls == 'non-migrants']
        for f_, n in zip(nm.y2_statefips + nm.y2_countyfips, nm.y1_countyname):
            names.setdefault(f_, n.replace(' Non-migrants', ''))
        # inflow vs outflow agreement
        o, _ = read_irs(IRS_DIR / f'csv/countyoutflow{s}.csv', OUT_COLS)
        occ, odup = county_rows(o, irs_classify(o, home='y1', other='y2'))
        j = cc.merge(occ, on=KEY, how='outer', suffixes=('_in', '_out'), indicator=True)
        both = j[j._merge == 'both']
        diff = both[(both.n1_in != both.n1_out) | (both.n2_in != both.n2_out) | (both.agi_in != both.agi_out)]
        tot_us = int(x[(cls == 'total') & (x.y1_statefips == '97') & (x.y1_countyfips == '000') & (x.n1 >= 0)].n1.sum())
        threshold, n2_is = guide_facts(IRS_DIR / f'docs/{s}inpublicmigdoc.pdf')
        stats.append(dict(
            pair=f'{y}-{y + 1}', end=end, rows=len(t), dests=t.dest_fips.nunique(), origs=t.origin_fips.nunique(),
            universe=len(universe[end]), min_n1=int(t.n1.min()), n1=int(t.n1.sum()), tot_us=tot_us,
            share=t.n1.sum() / tot_us, na=int(t[['n1', 'n2', 'agi']].isna().sum().sum()),
            ndup=ndup, odup=odup, in_only=int((j._merge == 'left_only').sum()),
            out_only=int((j._merge == 'right_only').sum()), diff=len(diff),
            diff_n1=int((diff.n1_in != diff.n1_out).sum()),
            max_dn1=int((diff.n1_in - diff.n1_out).abs().max()) if len(diff) else 0,
            unpadded=unpadded, threshold=threshold, n2_is=n2_is))
        print(f'  {y}-{y + 1}: {len(t):,} county-to-county rows', flush=True)
    df = pd.concat(tidy, ignore_index=True).sort_values(['end_year', 'origin_fips', 'dest_fips'], ignore_index=True)
    out = IRS_DIR / 'irs_county_flows.csv'
    write_csv(df, out)
    changes = code_changes(universe, [s_['end'] for s_ in stats], names)
    ct_first = next((s_['pair'] for s_ in stats if '09110' in universe[s_['end']]), None)
    write_irs_readme(df, stats, kinds, changes, ct_first, log, nxt)
    n = write_manifest(IRS_DIR)
    print(f'  wrote {out.name}: {len(df):,} rows; README.md; MANIFEST.sha256 ({n} files)', flush=True)
    return df, stats


def write_irs_readme(df, stats, kinds, changes, ct_first, log, nxt):
    first, last = stats[0], stats[-1]
    nxt_pair = f'{last["end"]}-{last["end"] + 1}'
    nxt_url, nxt_status = nxt
    if nxt_status == 404:
        nxt_text = f'{nxt_pair} was not posted at pull time (`{nxt_url}` returned 404).'
    elif nxt_status is None:
        nxt_text = f'Whether {nxt_pair} is posted could not be checked (no connection).'
    else:
        nxt_text = f'`{nxt_url}` answered HTTP {nxt_status}; check the landing page for {nxt_pair}.'
    url_rows = [(s_['pair'], *[u for _, u in irs_files(s_['end'] - 1)]) for s_ in stats]
    cov = [(s_['pair'], s_['end'], s_['threshold'], s_['n2_is'], f'{s_["rows"]:,}', f'{s_["origs"]:,}',
            f'{s_["dests"]:,}', f'{s_["universe"]:,}', s_['min_n1'], f'{s_["n1"]:,}', f'{s_["tot_us"]:,}',
            f'{s_["share"]:.0%}') for s_ in stats]
    kind_rows = [(s_['end'], *[f'{kinds.get(k, {}).get(s_["end"], 0):,}' for k in CLASSES]) for s_ in stats]
    qa = [(s_['pair'], s_['ndup'], s_['odup'], s_['in_only'], s_['out_only'], s_['diff'], s_['diff_n1'],
           s_['max_dn1'], 'no' if s_['unpadded'] else 'yes') for s_ in stats]
    by_thr = {}
    for s_ in stats:
        by_thr.setdefault(s_['threshold'], []).append(s_['rows'])
    thr_rows = '; '.join(f'{min(v):,}-{max(v):,} pairs a year with the {k}-return threshold' for k, v in by_thr.items())
    dup_years = ', '.join(f'{s_["pair"]} ({s_["ndup"]:,} in the inflow and {s_["odup"]:,} in the outflow file)'
                          for s_ in stats if s_['ndup'] or s_['odup']) or 'none'
    unpadded = ', '.join(s_['pair'] for s_ in stats if s_['unpadded']) or 'No file'
    totals = ', '.join(f'{s_["end"]}: {s_["tot_us"] / 1e6:.1f}M' for s_ in stats)
    na = sum(s_['na'] for s_ in stats)
    na_text = ('no row in it is suppressed (-1), so there are no missing values' if na == 0 else
               f'{na:,} suppressed (-1) values are left empty')
    ct_text = (f'Connecticut switches to its nine planning regions in the {ct_first} file, so CT flows before and '
               f'after are not comparable without a crosswalk. ' if ct_first else '')
    text = f"""# IRS SOI county-to-county migration, {first['pair']} to {last['pair']}

Built by `{SCRIPT}` (re-run with `python -I {SCRIPT}`; raw files already on disk are kept, everything
else in this folder is rebuilt from them). Pulled {log.pulled()} (UTC); per-file URL, size, server Last-Modified
and retrieval time are in `downloads.tsv`. Folder size about {folder_mb(IRS_DIR):.0f} MB.

## Source

Internal Revenue Service, Statistics of Income (SOI) Division, *U.S. Population Migration Data*
(year-to-year address changes on individual income tax returns).

- Landing page: {IRS_HOME}
- Year pages: {IRS_HOME}-YYYY-YYYY (one per pair, {first['pair']} to {last['pair']})
- Every pair from 2011-2012 on that was posted at pull time is here. {nxt_text} Pairs before 2011-2012
  belong to an older, non-comparable series (see caveats) and were not pulled.

{md_table(['pair', 'county inflow CSV', 'county outflow CSV', 'users guide'], url_rows)}

Also `docs/soi-a-inmig-id1509.pdf` ({IRS_PUB}soi-a-inmig-id1509.pdf): {IRS_EXTRA_DOCS['soi-a-inmig-id1509.pdf']}.

## Files

| path | contents |
|---|---|
| `csv/countyinflowYYZZ.csv` | raw county inflow file, as published (one row per destination county x origin) |
| `csv/countyoutflowYYZZ.csv` | raw county outflow file, as published (one row per origin county x destination) |
| `docs/YYZZinpublicmigdoc.pdf` | that pair's *Migration Data Users Guide* (record layouts, codes, disclosure rules) |
| `docs/soi-a-inmig-id1509.pdf` | methodology article for the 2011+ series |
| `irs_county_flows.csv` | tidy county-to-county flows built from the inflow files (below) |
| `downloads.tsv` | provenance of every raw file |
| `MANIFEST.sha256` | `sha256  relative/path` for every file in this folder except itself |

## Tidy file: `irs_county_flows.csv` ({len(df):,} rows)

One row per (origin county, destination county, year pair) with a published flow; origin != destination.
Sorted by end_year, origin_fips, dest_fips. Nothing imputed; {na_text}.

| column | meaning |
|---|---|
| `origin_fips` | 5-digit county FIPS (string, zero-padded) where the filer lived at the year-1 filing (`y1_statefips`+`y1_countyfips`) |
| `dest_fips` | 5-digit county FIPS at the year-2 filing (`y2_statefips`+`y2_countyfips`) |
| `end_year` | second filing year of the pair (2011-2012 -> 2012) |
| `n1` | number of returns that moved (about households) |
| `n2` | number of exemptions or, from 2019-2020 on, of individuals (about people; see `n2 =` below) |
| `agi` | total adjusted gross income of those returns, thousands of current dollars, from the year-2 return (can be negative) |

Timing: pair Y1-Y2 compares the address on returns filed and processed in calendar year Y1 (tax year Y1-1)
with the address on the same filers' returns filed in Y2 (tax year Y2-1). A flow with `end_year` 2012 is a
move between roughly the spring-2011 and spring-2012 filing addresses. Addresses are mailing addresses,
geocoded with a Census ZIP+4-to-county crosswalk; within a pair both years use the year-2 crosswalk.

Coverage by pair. `threshold` and `n2 =` are read from that pair's users guide; `counties in file` = counties
with a row of their own in the inflow file; `US movers` = sum over counties of the "Total Migration-US" row
(all returns that changed county within the US); `shown` = share of those returns that sit in a published
county-to-county pair (the rest are in "Other flows"):

{md_table(['pair', 'end_year', 'threshold (returns)', 'n2 =', 'tidy rows', 'origins', 'destinations', 'counties in file', 'min n1', 'n1 in tidy', 'US movers (n1)', 'shown'], cov)}

## Rows of the raw inflow files left out of the tidy file

Inflow layout: `y2_statefips, y2_countyfips` (destination), `y1_statefips, y1_countyfips, y1_state,
y1_countyname` (origin), `n1, n2, agi`. The outflow files swap y1/y2 (`y1_*` = the file's own county,
`y2_*` = destination). Besides county-to-county rows each county block holds summary rows, coded as follows
(codes from section E.6 of the users guides):

| y1_statefips | y1_countyfips | row | class below |
|---|---|---|---|
| 96 | 000 | [county] Total Migration-US and Foreign | total |
| 97 | 000 | [county] Total Migration-US | total |
| 97 | 001 | [county] Total Migration-Same State | total |
| 97 | 003 | [county] Total Migration-Different State | total |
| 98 | 000 | [county] Total Migration-Foreign | total |
| = y2 state | = y2 county | [county] Non-migrants (same county both years) | non-migrants |
| 57 | 001 / 003 / 005 / 007 | Foreign - Overseas / Puerto Rico / APO-FPO ZIPs / US Virgin Islands | foreign |
| 58 | 000 | Other flows - Same State | other flows |
| 59 | 000 | Other flows - Different State | other flows |
| 59 | 001 / 003 / 005 / 007 | Other flows - Northeast / Midwest / South / West | other flows |
| 57 | 009 | Foreign - Other flows | other flows |
| any | any (with y2_countyfips 000) | state-total header rows for the destination state (files through 2017-2018) | state header |

"Other flows" rows pool all of a county's flows that are below the disclosure threshold, so they are not
county-to-county. In the CSVs `-1` in n1/n2/agi means suppressed ("d" in the Excel versions); it occurs only
in summary rows. Raw row counts by class and `end_year` (class `county` = the tidy rows before dropping
exact duplicates):

{md_table(['end_year', *CLASSES], kind_rows)}

## Caveats

1. **Small flows are not shown, and the threshold changed.** A county-to-county cell is published only if it
   has at least `threshold` returns: {runs(stats, 'threshold')}. Smaller flows are pooled into the
   "Other flows" rows, so the tidy file has {thr_rows}. A missing pair means "below threshold", not zero.
   From 2013-2014 SOI also drops returns that dominate a cell (threshold confidential), so a few shown flows
   have fewer returns than the threshold (`min n1`). From 2018-2019 the state header rows were removed and
   sub-threshold Other-flows cells are deleted rather than merged with another county's.
2. **Series breaks.** 2011-2012 started a new series (all returns processed January-December, and matching on
   primary, secondary and dependent TINs), not comparable with earlier years. SOI calls 2022-2023 the start of
   another new series: it changed the matching method (about 5 percent more returns included) and applied the
   disclosure rules more consistently.
   `n2` counts {runs(stats, 'n2_is')} (personal exemptions were suspended from tax year 2018).
3. **Year-to-year level swings.** Total US movers (sum of the "Total Migration-US" rows, millions of returns,
   by end_year): {totals}. These swings are in IRS's own totals; the users guides warn that changes in how the
   IRS processes returns (identity-theft screening) affect comparisons across years.
4. **Who is covered.** Only filers whose returns match across the two years. Missing: people who do not file
   (many low-income and older people), anyone who filed in only one of the two years (unless listed as a
   dependent in year 1), and people claimed as dependents in year 2. Addresses are mailing addresses, which may
   not be the residence. The county files cover the 50 states and DC; Puerto Rico and other territories appear
   only inside the "foreign" rows.
5. **County codes follow each year's geography.** Codes that are not present in every pair (`first`/`last` =
   end_year; present = has a row of its own in the inflow file or appears as an origin):

{md_table(['code', 'note', 'first', 'last', 'present'], changes)}

   {ct_text}All other codes are stable over the window.
6. **Data fixes made in the tidy file.** {unpadded} store FIPS codes without leading zeros (e.g. `1,1` for
   01001); the tidy file pads them. Exact duplicate county rows (dropped, one copy kept): {dup_years}.
7. **Inflow vs outflow.** Built from the inflow files. The outflow files give the same set of pairs every
   year; values agree except for the cells counted below (mostly AGI, from dominance suppression applied
   separately to each file).

{md_table(['pair', 'dup rows (in)', 'dup rows (out)', 'pairs only in inflow', 'pairs only in outflow', 'pairs with any value differing', 'of which n1 differs', 'max abs n1 diff', 'FIPS zero-padded'], qa)}

## Terms

Published by the IRS on irs.gov with no registration, license or terms attached to the files. As works of
the U.S. federal government they are not subject to U.S. copyright (17 U.S.C. 105). Cite as: Internal Revenue
Service, Statistics of Income Division, U.S. Population Migration Data, county-to-county inflow and outflow
files, {first['pair']} to {last['pair']}, {IRS_HOME} (accessed {log.pulled()}).
"""
    (IRS_DIR / 'README.md').write_text(text, encoding='utf-8', newline='\n')


# ------------------------------------------------------------------------------------------- ACS
def pull_acs():
    print('ACS county-to-county commuting flows ->', ACS_DIR, flush=True)
    log = Log(ACS_DIR)
    missing = [p['url'] for p in ACS if not download(p['url'], ACS_DIR, p['local'], log)]
    log.save()
    return missing, log


def _code(v, width):
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return None
    if isinstance(v, (int, float)):
        v = str(int(v))
    return str(v).strip().zfill(width)


def read_acs(path):
    """Table 1 workbook -> (US/PR flows, rows with a workplace outside the US, header/footer notes)."""
    raw = pd.read_excel(path, header=None, dtype=object, engine='openpyxl')
    col0 = raw[0].astype(str).str.strip()
    hdr = col0.index[col0 == 'State FIPS Code'][0]
    h = [str(v).strip() for v in raw.iloc[hdr]]
    pos = {name: [i for i, v in enumerate(h) if v == name] for name in ('State FIPS Code', 'County FIPS Code', 'State Name')}
    rs, ws = pos['State FIPS Code'][:2]
    rc, wc = pos['County FIPS Code'][:2]
    wn = pos['State Name'][1]
    wi, mi = h.index('Workers in Commuting Flow'), h.index('Margin of Error')
    body = raw.iloc[hdr + 1:]
    is_row = (body[rs].map(lambda v: _code(v, 2)).astype(str).str.fullmatch(r'\d{2}')
              & body[rc].map(lambda v: _code(v, 3)).astype(str).str.fullmatch(r'\d{3}'))
    notes = [str(v).strip() for v in list(raw.iloc[:hdr, 0].dropna()) + list(body[~is_row][0].dropna())]
    d = body[is_row]
    out = pd.DataFrame({'res_state': d[rs].map(lambda v: _code(v, 2)), 'res_cty': d[rc].map(lambda v: _code(v, 3)),
                        'work_state': d[ws].map(lambda v: _code(v, 3)), 'work_cty': d[wc].map(lambda v: _code(v, 3)),
                        'work_name': d[wn].astype(str).str.strip(),
                        'workers': pd.to_numeric(d[wi], errors='raise').astype('int64'),
                        'moe': pd.to_numeric(d[mi], errors='coerce').astype('Int64')})
    foreign = out[out.work_cty.isna()]
    us = out[out.work_cty.notna()]
    if not us.work_state.str.fullmatch(r'0\d\d').all():
        raise ValueError(f'{path.name}: unexpected workplace state codes {sorted(us.work_state.unique())[:10]}')
    flows = pd.DataFrame({'res_fips': us.res_state + us.res_cty, 'work_fips': us.work_state.str[1:] + us.work_cty,
                          'workers': us.workers, 'moe': us.moe})
    if flows.duplicated(['res_fips', 'work_fips']).any():
        raise ValueError(f'{path.name}: duplicate county pairs')
    return flows, foreign, notes


def build_acs(log):
    tidy, stats, universe, notes_by = [], [], {}, {}
    for p in ACS:
        path = ACS_DIR / p['local']
        if not path.exists():
            continue
        flows, foreign, notes = read_acs(path)
        flows.insert(2, 'period_end_year', p['end'])
        tidy.append(flows)
        universe[p['period']] = set(flows.res_fips) | set(flows.work_fips)
        notes_by[p['period']] = notes
        fsum = foreign.groupby('work_name').agg(rows=('workers', 'size'), workers=('workers', 'sum'))
        cross = flows.res_fips != flows.work_fips
        stats.append(dict(
            period=p['period'], end=p['end'], rows=len(flows), res=flows.res_fips.nunique(),
            work=flows.work_fips.nunique(), within=int((~cross).sum()),
            pr=int((flows.res_fips.str.startswith('72') | flows.work_fips.str.startswith('72')).sum()),
            workers=int(flows.workers.sum()), cross=int(flows.workers[cross].sum()),
            moe_ge=float((flows.moe >= flows.workers).mean()), moe_na=int(flows.moe.isna().sum()),
            small=float((flows.workers < 10).mean()),
            f_rows=len(foreign), f_workers=int(foreign.workers.sum()),
            f_detail='; '.join(f'{k}: {int(r["rows"]):,} rows, {int(r["workers"]):,} workers' for k, r in fsum.iterrows())))
        print(f'  {p["period"]}: {len(flows):,} county-to-county rows', flush=True)
    df = pd.concat(tidy, ignore_index=True).sort_values(['period_end_year', 'res_fips', 'work_fips'], ignore_index=True)
    out = ACS_DIR / 'acs_commuting_flows.csv'
    write_csv(df, out)
    changes = code_changes(universe, [s_['period'] for s_ in stats], {})
    write_acs_readme(df, stats, changes, notes_by, log)
    n = write_manifest(ACS_DIR)
    print(f'  wrote {out.name}: {len(df):,} rows; README.md; MANIFEST.sha256 ({n} files)', flush=True)
    return df, stats


def write_acs_readme(df, stats, changes, notes_by, log):
    src = [(p['period'], p['page'], p['url'], f'`{p["local"]}`') for p in ACS]
    cov = [(s_['period'], s_['end'], f'{s_["rows"]:,}', f'{s_["res"]:,}', f'{s_["work"]:,}', f'{s_["within"]:,}',
            f'{s_["pr"]:,}', f'{s_["workers"]:,}', f'{s_["cross"]:,}', f'{s_["small"]:.0%}', f'{s_["moe_ge"]:.0%}')
           for s_ in stats]
    dropped = '\n'.join(f'- {s_["period"]}: {s_["f_rows"]:,} rows, {s_["f_workers"]:,} workers ({s_["f_detail"]})'
                        for s_ in stats)
    universe_lines = '\n'.join(f'   - {k}: "{next((n for n in v if n.startswith("Universe")), "n/a")}"'
                               for k, v in notes_by.items())
    ct = next((n for n in notes_by.get('2016-2020', []) if 'Connecticut' in n), '').strip()
    ct_text = (f'The 2016-2020 table (posted 2023) codes Connecticut by its nine planning regions (table note: "{ct}"),\n'
               '   whereas the standard 2016-2020 ACS products use the eight CT counties. CT flows in 2016-2020 are not\n'
               '   comparable with earlier periods (or with 2020-vintage county data) without a crosswalk. ' if ct else '')
    moe_na = sum(s_['moe_na'] for s_ in stats)
    na_text = 'no missing values' if moe_na == 0 else f'{moe_na:,} non-numeric margins of error are left empty'
    periods = ', '.join(s_['period'] for s_ in stats)
    text = f"""# ACS county-to-county commuting flows, 5-year {periods}

Built by `{SCRIPT}` (re-run with `python -I {SCRIPT}`; raw files already on disk are kept, everything
else in this folder is rebuilt from them). Pulled {log.pulled()} (UTC); per-file URL, size, server Last-Modified
and retrieval time are in `downloads.tsv`. Folder size about {folder_mb(ACS_DIR):.0f} MB.

## Source

U.S. Census Bureau, American Community Survey (ACS) 5-year commuting flow tables. The Bureau makes these
every five years from 5-year ACS samples to support OMB's metropolitan-area delineations; they are not a
standard annual ACS product. Index of all flow products: {ACS_GUIDE}

{md_table(['period', 'table page', 'file pulled (Table 1)', 'saved as'], src)}

Only Table 1 of each period is kept: residence county to workplace county, sorted by residence. Table 2 holds
the same flows sorted by workplace (2009-2013: by travel mode instead); Tables 3-4 are minor-civil-division
flows. Not pulled: 2006-2010 (ends before the study window;
https://www.census.gov/data/tables/2010/demo/metro-micro/commuting-employment-2010.html) and the 1990/2000
census flows. The index page listed no later period (2021-2025) at pull time.

## Files

| path | contents |
|---|---|
| `xlsx/acs_YYYY_YYYY_table1.xlsx` | raw Table 1 workbook for that period, as published (renamed: every period's file is called `table1.xlsx`) |
| `acs_commuting_flows.csv` | tidy county-to-county flows (below) |
| `downloads.tsv` | provenance of every raw file |
| `MANIFEST.sha256` | `sha256  relative/path` for every file in this folder except itself |

## Tidy file: `acs_commuting_flows.csv` ({len(df):,} rows)

One row per (residence county, workplace county, period) published in Table 1. Sorted by period_end_year,
res_fips, work_fips. Nothing imputed; {na_text}.

| column | meaning |
|---|---|
| `res_fips` | 5-digit FIPS (string) of the county of residence |
| `work_fips` | 5-digit FIPS of the county of work (the table's 3-digit workplace state code, e.g. `001`, minus its leading zero, plus the county code) |
| `period_end_year` | last year of the 5-year ACS period (2013 = 2009-2013, 2015 = 2011-2015, 2020 = 2016-2020) |
| `workers` | estimated workers 16 and over living in `res_fips` whose main workplace last week was in `work_fips`; an average over the 5-year period, not an annual count |
| `moe` | published margin of error of `workers` (90 percent confidence: estimate +/- moe) |

The file keeps within-county flows (`res_fips == work_fips`) and Puerto Rico municipios (FIPS 72xxx); drop
them if not wanted. Left out: rows whose workplace is outside the United States (no county code; the table
codes Canada as state 301 and Mexico as 303):

{dropped}

{md_table(['period', 'end year', 'tidy rows', 'res counties', 'work counties', 'within-county rows', 'rows touching PR', 'workers', 'workers crossing a county line', 'rows with workers < 10', 'rows with moe >= workers'], cov)}

## Caveats

1. **Sampling error.** These are survey estimates and most pairs are small: {min(s_['moe_ge'] for s_ in stats):.0%}-{max(s_['moe_ge'] for s_ in stats):.0%} of rows
   have `moe >= workers` (a coefficient of variation of 61 percent or more). Treat small flows as noisy; use `moe`
   (SE = moe / 1.645) for weighting or screening, e.g. keep flows with workers > moe.
2. **Pairs are censored by the sample, not by a threshold.** A pair is listed only if the ACS sample had at
   least one such commuter, so an absent pair is "none in the sample", not a measured zero. The number of
   rows depends on sample size and is not comparable as a "connectivity count" across periods.
3. **Overlapping periods.** 2009-2013 and 2011-2015 share 2011-2013; 2011-2015 and 2016-2020 do not overlap.
   2016-2020 includes 2020, when ACS collection was disrupted by COVID-19.
4. **Universe wording** (from each table's header):
{universe_lines}
5. **County codes follow each period's geography.** Codes not present in every period (present = appears
   as residence or workplace):

{md_table(['code', 'note', 'first', 'last', 'present'], changes)}

   {ct_text}All other codes are stable across the three periods.
6. **What a flow is.** Residence = ACS housing-unit address; workplace = where the person worked most last week
   (main job). A flow counts workers, not trips, and says nothing about how often they commute.

## Terms

Published by the Census Bureau on census.gov with no registration, license or terms attached to the files.
As works of the U.S. federal government they are not subject to U.S. copyright (17 U.S.C. 105). The tables
passed the Bureau's disclosure review (the 2016-2020 table cites CBDRB-FY23-0183). Cite as: U.S. Census
Bureau, American Community Survey 5-Year Commuting Flows, Table 1, {periods}, {ACS_GUIDE} (accessed {log.pulled()}).
"""
    (ACS_DIR / 'README.md').write_text(text, encoding='utf-8', newline='\n')


# ------------------------------------------------------------------------------------------- main
def main():
    years, miss_irs, irs_log, nxt = pull_irs()
    miss_acs, acs_log = pull_acs()
    if years:
        build_irs(years, irs_log, nxt)
    build_acs(acs_log)
    missing = miss_irs + miss_acs
    if missing:
        print('NOT FOUND:', *missing, sep='\n  ')


if __name__ == '__main__':
    main()
