"""Pull county-level Census covariates and tidy them to county-year files.

  data/raw/census_saipe/   SAIPE poverty rate, poverty count, median household income, 2005-latest
  data/raw/census_sahie/   SAHIE uninsured, ages under 65, both sexes, all races, all incomes, 2008-latest
  data/raw/census_popest/  Population estimates, county characteristics (cc-est...-alldata):
                           Vintage 2019 for 2010-2019, the newest 2020s vintage for 2020 on
  data/raw/census_acs/     ACS 5-year, 2009-latest: education 25+ (B15003; B15002 before 2012),
                           foreign born (B05002), owner-occupied housing (B25003)

Each folder gets source/ (files exactly as received), a tidy CSV keyed by 5-digit `fips` (string)
and `year`, pull_log.csv (URL without key, UTC time, bytes), README.md and MANIFEST.sha256.

Re-runnable: source files already present are not downloaded again; the tidy CSVs, READMEs and
manifests are rebuilt from source/ on every run. API years are scanned up to the current calendar
year, so a re-run after a new release adds the new year.

The Census API key comes from $CENSUS_API_KEY or ~/.config/api_keys.env (a CENSUS_API_KEY=... line).
It is sent only as a request parameter; it is never printed, logged or written to disk.
Downloaded files are untrusted data, so run this with an isolated interpreter:

    python -I code/51_pull_census.py [--only saipe,sahie,acs,popest] [--popest-vintage 2025]
"""
import argparse
import datetime as dt
import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
STUDY_FILE = ROOT / 'out' / 'county_base.csv'
API = 'https://api.census.gov/data/'
POPEST = 'https://www2.census.gov/programs-surveys/popest/'
THIS_YEAR = dt.date.today().year
PAUSE = 1.0   # seconds between requests
TRIES = 5     # attempts per request (transient errors only)
TOS = 'https://www.census.gov/data/developers/about/terms-of-service.html'
API_NOTICE = ('"This product uses the Census Bureau Data API but is not endorsed or certified '
              'by the Census Bureau."')
CT_OLD = {'09001', '09003', '09005', '09007', '09009', '09011', '09013', '09015'}
CT_NEW = {f'09{c}' for c in range(110, 200, 10)}

KEY = ''
SESSION = requests.Session()
SESSION.headers['User-Agent'] = 'county-research data pull (51_pull_census.py)'


# ---------------------------------------------------------------- key, HTTP, files

def need_key():
    """Read the Census API key once (environment first, then ~/.config/api_keys.env)."""
    global KEY
    if KEY:
        return
    k = os.environ.get('CENSUS_API_KEY', '').strip()
    f = Path.home() / '.config' / 'api_keys.env'
    if not k and f.exists():
        for line in f.read_text(encoding='utf-8-sig').splitlines():
            name, sep, val = line.strip().partition('=')
            if sep and name.strip() == 'CENSUS_API_KEY':
                k = val.strip().strip('"\'')
    if not k:
        sys.exit('No CENSUS_API_KEY in the environment or in ~/.config/api_keys.env')
    KEY = k


def scrub(text):
    text = str(text)
    return text.replace(KEY, '<key>') if KEY else text


def show_url(url, params=None):
    """URL as logged: parameters spelled out, the key never included."""
    if not params:
        return url
    return url + '?' + '&'.join(f'{k}={v}' for k, v in params.items() if k != 'key')


class NoData(Exception):
    """Nothing at this address: HTTP 204 or 404, or an empty table."""


def get(url, params=None, key=False, stream=False):
    p = dict(params or {})
    if key:
        need_key()
        p['key'] = KEY
    headers = {'Accept-Encoding': 'identity'} if stream else None
    why = ''
    for attempt in range(1, TRIES + 1):
        try:
            r = SESSION.get(url, params=p, headers=headers, timeout=(30, 600), stream=stream)
        except Exception as e:  # message may contain the URL with the key: scrub it
            why = scrub(f'{type(e).__name__}: {e}')
        else:
            if r.status_code == 200:
                return r
            code = r.status_code
            body = '' if stream else ' '.join(scrub(r.text[:300]).split())
            r.close()
            if code in (204, 404):
                raise NoData(code)
            why = f'HTTP {code} {body}'
            if code < 500 and code != 429:
                break
        time.sleep(5 * attempt)
    raise RuntimeError(f'{show_url(url, params)}: {why}')


def have(path):
    return path.exists() and path.stat().st_size > 0


class PullLog:
    """pull_log.csv: one row per downloaded file (path, URL without key, UTC time, bytes)."""

    def __init__(self, folder):
        self.folder = folder
        self.path = folder / 'pull_log.csv'
        self.rows = {}
        if self.path.exists():
            for rec in pd.read_csv(self.path, dtype=str, keep_default_na=False).to_dict('records'):
                self.rows[rec['file']] = rec
        folder.mkdir(parents=True, exist_ok=True)
        for p in folder.rglob('*.part'):  # leftovers of an interrupted run
            p.unlink()

    def add(self, dest, url, nbytes):
        rel = dest.relative_to(self.folder).as_posix()
        now = dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
        self.rows[rel] = {'file': rel, 'url': url, 'pulled_utc': now, 'bytes': str(nbytes)}

    def write(self):
        rows = [r for f, r in sorted(self.rows.items()) if (self.folder / f).exists()]
        pd.DataFrame(rows, columns=['file', 'url', 'pulled_utc', 'bytes']).to_csv(
            self.path, index=False, lineterminator='\n')

    def dates(self):
        d = sorted({r['pulled_utc'][:10] for r in self.rows.values()})
        return 'unknown' if not d else d[0] if len(d) == 1 else f'{d[0]} to {d[-1]}'


def fetch_file(dest, url, log):
    """Plain download to dest unless already present. Raises NoData if the server has no such file."""
    if have(dest):
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + '.part')
    why = ''
    for attempt in range(1, TRIES + 1):
        r = get(url, stream=True)
        size = int(r.headers.get('Content-Length') or 0)
        n = 0
        try:
            with open(tmp, 'wb') as f:
                for chunk in r.iter_content(1 << 20):
                    f.write(chunk)
                    n += len(chunk)
        except Exception as e:
            why = scrub(f'{type(e).__name__}: {e}')
        else:
            if n and (not size or n == size):
                tmp.replace(dest)
                log.add(dest, url, n)
                print(f'  got {dest.relative_to(log.folder).as_posix()} ({n / 1e6:.1f} MB)')
                time.sleep(PAUSE)
                return True
            why = f'received {n} of {size} bytes'
        finally:
            r.close()
        if tmp.exists():
            tmp.unlink()
        time.sleep(5 * attempt)
    raise RuntimeError(f'{url}: {why}')


def fetch_api(dest, url, params, log):
    """Census API table saved to dest exactly as received. Returns its rows, or None if no data."""
    if have(dest):
        return json.loads(dest.read_bytes())
    try:
        r = get(url, params, key=True)
    except NoData:
        return None
    body = r.content
    if not body.strip():
        return None
    try:
        rows = json.loads(body)
    except ValueError:
        raise RuntimeError(f'{show_url(url, params)}: not JSON: {scrub(body[:200])}') from None
    if not isinstance(rows, list) or len(rows) < 2:
        return None
    if KEY.encode() in body:
        raise RuntimeError(f'{show_url(url, params)}: response contains the key; not saved')
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + '.part')
    tmp.write_bytes(body)
    tmp.replace(dest)
    log.add(dest, show_url(url, params), len(body))
    print(f'  got {dest.relative_to(log.folder).as_posix()} ({len(rows) - 1} rows)')
    time.sleep(PAUSE)
    return rows


def write_text(path, text):
    path.write_text(text, encoding='utf-8', newline='\n')


def write_csv(df, path):
    df.to_csv(path, index=False, lineterminator='\n')


def write_manifest(folder):
    lines = []
    files = [p for p in folder.rglob('*') if p.is_file() and p.name != 'MANIFEST.sha256'
             and not p.name.endswith('.part')]
    for p in sorted(files, key=lambda p: p.relative_to(folder).as_posix()):
        h = hashlib.sha256()
        with open(p, 'rb') as f:
            for chunk in iter(lambda: f.read(1 << 20), b''):
                h.update(chunk)
        lines.append(f'{h.hexdigest()}  {p.relative_to(folder).as_posix()}')
    write_text(folder / 'MANIFEST.sha256', '\n'.join(lines) + '\n')


def folder_mb(folder):
    return sum(p.stat().st_size for p in folder.rglob('*') if p.is_file()) / 1e6


# ---------------------------------------------------------------- tidy helpers and README parts

def num(s, integer=False):
    x = pd.to_numeric(s, errors='coerce')
    if integer and (x.dropna() % 1 == 0).all():
        return x.astype('Int64')
    return x


def ratio(n, d):
    return (n / d.where(d > 0)).round(6)


def study_fips():
    if not STUDY_FILE.exists():
        print('note: out/county_base.csv not found; study coverage not computed')
        return set()
    s = pd.read_csv(STUDY_FILE, usecols=['fips'], dtype={'fips': str})['fips']
    return set(s.str.strip().str.zfill(5))


def md_table(head, rows):
    out = ['| ' + ' | '.join(map(str, head)) + ' |', '|' + '|'.join('---' for _ in head) + '|']
    return '\n'.join(out + ['| ' + ' | '.join(map(str, r)) + ' |' for r in rows])


def spans(years):
    ys, out, start = sorted({int(y) for y in years}), [], None
    for i, y in enumerate(ys):
        start = y if start is None else start
        if i == len(ys) - 1 or ys[i + 1] != y + 1:
            out.append(str(y) if start == y else f'{start}-{y}')
            start = None
    return ', '.join(out)


def fmt_list(x, k=10):
    x = sorted(x)
    if not x:
        return 'none'
    return ', '.join(x) if len(x) <= k else ', '.join(x[:k]) + f', ... ({len(x)} in all)'


def null_note(t, cols, k=6):
    """Which counties and years are blank, per column."""
    parts = []
    for c in cols:
        na = t[t[c].isna()]
        if len(na):
            by = [f'{f} in {spans(g)}' for f, g in na.groupby('fips')['year']]
            more = f'; ... {len(by)} counties in all' if len(by) > k else ''
            parts.append(f'{c} {len(na)} ({"; ".join(by[:k])}{more})')
    return 'Blank values: ' + (', '.join(parts) if parts else 'none') + '.'


def coverage(df, need, study):
    """Per year, the study counties without a row that has every `need` column."""
    ok = df[need].notna().all(axis=1)
    have_ = df[ok].groupby('year')['fips'].agg(set)
    return {int(y): sorted(study - have_.get(y, set())) for y in sorted(df['year'].unique())}


def coverage_md(df, need, study):
    if not study:
        return 'Study county list (out/county_base.csv) not found; coverage not computed.', ''
    cov = coverage(df, need, study)
    n = df.groupby('year')['fips'].nunique()
    rows = [[y, f'{n[y]:,}', f'{len(study) - len(m):,}', fmt_list(m)] for y, m in cov.items()]
    gaps = {}
    for y, m in cov.items():
        for f in m:
            gaps.setdefault(f, []).append(y)
    if gaps:
        groups = {}
        for f, ys in gaps.items():
            groups.setdefault(spans(ys), []).append(f)
        short = '; '.join(f'{fmt_list(fs)} in {ys}' for ys, fs in sorted(groups.items()))
        summary = f'{len(gaps)} study counties lack data in some year: {short}.'
    else:
        summary = f'All {len(study):,} study counties have data in every year.'
    head = ['year', 'counties in file', f'study counties with data (of {len(study):,})',
            'study counties without data']
    return md_table(head, rows) + '\n\n' + summary, summary


def geo_changes(df):
    """Counties present in some years of the file but not all."""
    years = set(df['year'].unique())
    rows = []
    for f, g in df.groupby('fips'):
        if set(g['year']) != years:
            rows.append([f, g.sort_values('year')['name'].iloc[-1], spans(g['year'])])
    if not rows:
        return 'The county set is the same in every year.'
    return ('Counties present in only some years (boundary, name and code changes):\n\n'
            + md_table(['fips', 'name', 'years present'], rows))


def ct_note(df):
    old = spans(df.loc[df['fips'].isin(CT_OLD), 'year'])
    new = spans(df.loc[df['fips'].isin(CT_NEW), 'year'])
    parts = []
    if old:
        parts.append(f'as its 8 historical counties (09001-09015) in {old}')
    if new:
        parts.append(f'as the 9 planning regions (09110-09190) in {new}')
    txt = 'Connecticut appears ' + ' and '.join(parts) + '.'
    if new:
        txt += (' The planning regions became Connecticut\'s county equivalents in 2022 and do not nest'
                ' in the old counties, so the study\'s 8 Connecticut counties have no rows in the'
                ' planning-region years; harmonizing needs a crosswalk (for example, tract or block'
                ' population weights).')
    return txt


def terms(citation, api=True):
    if api:
        use = (f"The Census Data API is free and is called here with the project's API key. Use of\n"
               f"the API is governed by its Terms of Service ({TOS}),\nwhich ask that products using it "
               f"display: {API_NOTICE}\nThe terms also bar using the data to identify any person or "
               f"establishment that responded to a\nCensus Bureau survey.")
    else:
        use = 'The files are public downloads from www2.census.gov; no sign-in or terms acceptance is needed.'
    return f"""## Terms

Public data from the U.S. Census Bureau, a work of the U.S. Government (not subject to U.S.
copyright, 17 U.S.C. 105). {use}

Suggested citation: {citation}
"""


# ---------------------------------------------------------------- SAIPE

SAIPE_GET = ['NAME', 'STABREV', 'SAEPOVRTALL_PT', 'SAEPOVRTALL_MOE', 'SAEPOVALL_PT',
             'SAEPOVALL_MOE', 'SAEPOVU_ALL', 'SAEMHI_PT', 'SAEMHI_MOE']


def saipe(study):
    folder = RAW / 'census_saipe'
    log = PullLog(folder)
    url = API + 'timeseries/poverty/saipe'
    print('SAIPE')
    fetch_file(folder / 'source' / 'variables.json', url + '/variables.json', log)
    frames, none = [], []
    for y in range(2005, THIS_YEAR + 1):
        params = {'get': ','.join(SAIPE_GET), 'for': 'county:*', 'time': str(y)}
        rows = fetch_api(folder / 'source' / f'saipe_{y}.json', url, params, log)
        if rows is None:
            none.append(y)
            continue
        frames.append(pd.DataFrame(rows[1:], columns=rows[0]))
    raw = pd.concat(frames, ignore_index=True)
    t = pd.DataFrame({'fips': raw['state'] + raw['county'], 'year': raw['time'].astype(int),
                      'state_abbr': raw['STABREV'], 'name': raw['NAME']})
    for v in SAIPE_GET[2:]:
        t[v] = num(raw[v], integer='RT' not in v)
    t = t.sort_values(['fips', 'year']).reset_index(drop=True)
    assert not t.duplicated(['fips', 'year']).any(), 'duplicate fips-year in SAIPE'
    write_csv(t, folder / 'saipe_county_year.csv')
    log.write()

    yrs = sorted(t['year'].unique())
    cov, cov_short = coverage_md(t, ['SAEPOVRTALL_PT', 'SAEMHI_PT'], study)
    get_list = ','.join(SAIPE_GET)
    write_text(folder / 'README.md', f"""# SAIPE county poverty and median household income, {yrs[0]}-{yrs[-1]}

U.S. Census Bureau, Small Area Income and Poverty Estimates (SAIPE), from the Census Data API
dataset `timeseries/poverty/saipe`. Pulled {log.dates()} (UTC) by `code/51_pull_census.py`; the
URL, time and size of every downloaded file are in `pull_log.csv`.

## Request

One request per year, {yrs[0]} through the latest year the API serves:

    https://api.census.gov/data/timeseries/poverty/saipe?get={get_list}&for=county:*&time=YYYY&key=<CENSUS_API_KEY>

Years {spans(none) if none else 'none'} returned no data (HTTP 204) when last checked, so
{yrs[-1]} is the latest release. The API also serves 1989-2004; those years were not pulled
(SAIPE estimates use American Community Survey inputs from 2005 on). The key is read at run time
from `CENSUS_API_KEY` (environment or `~/.config/api_keys.env`) and is stored nowhere here; logged
URLs omit it. Variable metadata as served: `source/variables.json`
(`https://api.census.gov/data/timeseries/poverty/saipe/variables.json`).

## Files

- `saipe_county_year.csv`: tidy county-year file, described below.
- `source/saipe_YYYY.json`: API responses as received (JSON array of rows; first row is the header).
- `source/variables.json`: API variable definitions.
- `pull_log.csv`: file, URL without key, UTC pull time, bytes.
- `MANIFEST.sha256`: SHA-256 of every other file here (`sha256sum -c MANIFEST.sha256`).

## saipe_county_year.csv

{len(t):,} rows, one per county and year; `fips` + `year` is unique. Read `fips` as text.
Blank cells are values the API returned as null; nothing is imputed.

| column | source | meaning | units |
|---|---|---|---|
| fips | `state` + `county` | 5-digit county FIPS code, string with leading zero | |
| year | `time` | estimate year | |
| state_abbr | `STABREV` | state postal abbreviation | |
| name | `NAME` | county name | |
| SAEPOVRTALL_PT | same | people in poverty, all ages, as a share of the poverty universe | percent (0-100) |
| SAEPOVRTALL_MOE | same | 90% margin of error of the rate | percentage points |
| SAEPOVALL_PT | same | people in poverty, all ages | persons |
| SAEPOVALL_MOE | same | 90% margin of error | persons |
| SAEPOVU_ALL | same | poverty universe, all ages | persons |
| SAEMHI_PT | same | median household income | current dollars of that year (not inflation-adjusted) |
| SAEMHI_MOE | same | 90% margin of error | dollars |

{null_note(t, SAIPE_GET[2:])}

## Coverage

{len(yrs)} years ({spans(yrs)}); counties per year and coverage of the study's counties
(`out/county_base.csv`, `fips` zero-padded to 5 digits):

{cov}

{ct_note(t)}

{geo_changes(t)}

## Caveats

- SAIPE values are model-based estimates that combine ACS survey estimates with administrative
  records and population estimates. They carry sampling and model error; use the margins of error
  (90% level) when comparing counties or years.
- Median household income is in nominal dollars; deflate before comparing across years.
- Each year uses that year's county geography (see Coverage).

{terms(f'U.S. Census Bureau, Small Area Income and Poverty Estimates (SAIPE), county estimates {yrs[0]}-{yrs[-1]}, Census Data API dataset timeseries/poverty/saipe, accessed {log.dates()}.')}""")
    write_manifest(folder)
    print(f'  {len(t):,} rows, {yrs[0]}-{yrs[-1]}; {cov_short} [{folder_mb(folder):.1f} MB]')


# ---------------------------------------------------------------- SAHIE

SAHIE_GET = ['NAME', 'STABREV', 'AGE_DESC', 'SEX_DESC', 'RACE_DESC', 'IPR_DESC',
             'PCTUI_PT', 'PCTUI_MOE', 'NUI_PT', 'NUI_MOE', 'NIPR_PT', 'NIPR_MOE']
SAHIE_CATS = {'AGECAT': ('0', 'AGE_DESC', 'Under 65 years'), 'SEXCAT': ('0', 'SEX_DESC', 'Both Sexes'),
              'RACECAT': ('0', 'RACE_DESC', 'All Races'), 'IPRCAT': ('0', 'IPR_DESC', 'All Incomes')}


def sahie(study):
    folder = RAW / 'census_sahie'
    log = PullLog(folder)
    url = API + 'timeseries/healthins/sahie'
    print('SAHIE')
    fetch_file(folder / 'source' / 'variables.json', url + '/variables.json', log)
    meta = json.loads((folder / 'source' / 'variables.json').read_bytes())['variables']
    for var, (code, _, label) in SAHIE_CATS.items():  # category codes as documented by the API
        served = meta[var]['values']['item'].get(code)
        if served != label:
            raise RuntimeError(f'SAHIE {var}={code} is "{served}" in the API metadata, expected "{label}"')
    frames, none = [], []
    for y in range(2008, THIS_YEAR + 1):
        params = {'get': ','.join(SAHIE_GET), 'for': 'county:*',
                  **{var: code for var, (code, _, _) in SAHIE_CATS.items()}, 'time': str(y)}
        rows = fetch_api(folder / 'source' / f'sahie_{y}.json', url, params, log)
        if rows is None:
            none.append(y)
            continue
        frames.append(pd.DataFrame(rows[1:], columns=rows[0]))
    raw = pd.concat(frames, ignore_index=True)
    for var, (code, desc, label) in SAHIE_CATS.items():  # and as returned on every row
        bad = raw[(raw[var] != code) | (raw[desc].str.lower() != label.lower())]
        if len(bad):
            raise RuntimeError(f'SAHIE rows with {var} != {code} or {desc} != {label}: {len(bad)}')
    t = pd.DataFrame({'fips': raw['state'] + raw['county'], 'year': raw['time'].astype(int),
                      'state_abbr': raw['STABREV'], 'name': raw['NAME']})
    for v in SAHIE_GET[6:]:
        t[v] = num(raw[v], integer=not v.startswith('PCT'))
    t = t.sort_values(['fips', 'year']).reset_index(drop=True)
    assert not t.duplicated(['fips', 'year']).any(), 'duplicate fips-year in SAHIE'
    write_csv(t, folder / 'sahie_county_year.csv')
    log.write()

    yrs = sorted(t['year'].unique())
    cov, cov_short = coverage_md(t, ['PCTUI_PT'], study)
    gap = (100 * t['NUI_PT'].astype(float) / t['NIPR_PT'].astype(float) - t['PCTUI_PT']).abs()
    big = t[gap > 0.1]
    chk = (f'100 x NUI_PT / NIPR_PT reproduces PCTUI_PT to within 0.1 percentage point in '
           f'{int((gap <= 0.1).sum()):,} of {int(gap.notna().sum()):,} rows')
    if len(big):
        chk += (f'; the other {len(big)} rows are counties with at most {int(big["NIPR_PT"].max()):,} people'
                f' under 65, where NUI_PT rounded to whole persons moves the ratio (largest gap'
                f' {gap.max():.2f} points, {big.loc[gap[big.index].idxmax(), "name"]})')
    nipr0 = bool((t['NIPR_MOE'].dropna() == 0).all())
    get_list = ','.join(SAHIE_GET)
    write_text(folder / 'README.md', f"""# SAHIE county uninsured rates, ages under 65, {yrs[0]}-{yrs[-1]}

U.S. Census Bureau, Small Area Health Insurance Estimates (SAHIE), from the Census Data API
dataset `timeseries/healthins/sahie`. Pulled {log.dates()} (UTC) by `code/51_pull_census.py`; the
URL, time and size of every downloaded file are in `pull_log.csv`.

## Request

One request per year, {yrs[0]} through the latest year the API serves:

    https://api.census.gov/data/timeseries/healthins/sahie?get={get_list}&for=county:*&AGECAT=0&SEXCAT=0&RACECAT=0&IPRCAT=0&time=YYYY&key=<CENSUS_API_KEY>

Category codes, checked against the API's variable metadata (`source/variables.json`) and the
`*_DESC` labels returned on every row: AGECAT=0 "Under 65 years", SEXCAT=0 "Both Sexes",
RACECAT=0 "All Races", IPRCAT=0 "All Incomes". Years {spans(none) if none else 'none'} returned no
data (HTTP 204) when last checked, so {yrs[-1]} is the latest release. The API also serves 2006-2007;
those years were not pulled (SAHIE moved to American Community Survey inputs in 2008, and the
earlier years are not comparable). The key is read at run time from `CENSUS_API_KEY` (environment
or `~/.config/api_keys.env`) and is stored nowhere here; logged URLs omit it.

## Files

- `sahie_county_year.csv`: tidy county-year file, described below.
- `source/sahie_YYYY.json`: API responses as received (JSON array of rows; first row is the header).
- `source/variables.json`: API variable definitions and category codes.
- `pull_log.csv`: file, URL without key, UTC pull time, bytes.
- `MANIFEST.sha256`: SHA-256 of every other file here (`sha256sum -c MANIFEST.sha256`).

## sahie_county_year.csv

{len(t):,} rows, one per county and year; `fips` + `year` is unique. Read `fips` as text. All
values refer to the population under 65, both sexes, all races, all incomes. Blank cells are values
the API returned as null; nothing is imputed.

| column | source | meaning | units |
|---|---|---|---|
| fips | `state` + `county` | 5-digit county FIPS code, string with leading zero | |
| year | `time` | estimate year | |
| state_abbr | `STABREV` | state postal abbreviation | |
| name | `NAME` | county name | |
| PCTUI_PT | same | uninsured share of the population under 65 | percent (0-100) |
| PCTUI_MOE | same | 90% margin of error of the rate | percentage points |
| NUI_PT | same | number uninsured, under 65 | persons |
| NUI_MOE | same | 90% margin of error | persons |
| NIPR_PT | same | population under 65 (the rate's denominator) | persons |
| NIPR_MOE | same | 90% margin of error | persons |

{null_note(t, SAHIE_GET[6:])} Check: {chk}.{' NIPR_MOE is 0 in every row that has it (the population under 65 is treated as known).' if nipr0 else ''}

## Coverage

{len(yrs)} years ({spans(yrs)}); counties per year and coverage of the study's counties
(`out/county_base.csv`, `fips` zero-padded to 5 digits):

{cov}

{ct_note(t)}

{geo_changes(t)}

## Caveats

- SAHIE values are model-based estimates that combine ACS survey estimates with administrative
  records. Use the margins of error (90% level) when comparing counties or years.
- County estimates exist only for all races combined; race-specific SAHIE is state-level only.
- The API metadata labels of NIPR_LB90 and NIPR_UB90 are swapped (lower bound described as upper);
  those variables are not used here.
- Each year uses that year's county geography (see Coverage).

{terms(f'U.S. Census Bureau, Small Area Health Insurance Estimates (SAHIE), county estimates {yrs[0]}-{yrs[-1]}, Census Data API dataset timeseries/healthins/sahie, accessed {log.dates()}.')}""")
    write_manifest(folder)
    print(f'  {len(t):,} rows, {yrs[0]}-{yrs[-1]}; {cov_short} [{folder_mb(folder):.1f} MB]')


# ---------------------------------------------------------------- ACS 5-year

ACS_TABLES = {  # table: (first vintage, last vintage or None)
    'B25003': (2009, None),  # tenure
    'B05002': (2009, None),  # place of birth by nativity and citizenship
    'B15003': (2012, None),  # educational attainment, 25+ (detailed)
    'B15002': (2009, 2012),  # sex by educational attainment, 25+; 2012 only to check against B15003
}
B15003_HS = range(2, 19)  # no schooling ... regular high school diploma, GED or alternative
B15003_BA = range(22, 26)  # bachelor's, master's, professional school, doctorate
B15002_HS = [*range(3, 12), *range(20, 29)]  # male and female: no schooling ... high school graduate
B15002_BA = [*range(15, 19), *range(32, 36)]  # male and female: bachelor's ... doctorate
GRADES = ['no schooling completed', 'nursery school', 'kindergarten'] + \
    [f'{g} grade' for g in ['1st', '2nd', '3rd', '4th', '5th', '6th', '7th', '8th', '9th', '10th', '11th']] + \
    ['12th grade, no diploma', 'regular high school diploma', 'ged or alternative credential']
DEGREES = ["bachelor's degree", "master's degree", 'professional school degree', 'doctorate degree']
B15002_HS_LEAF = ['no schooling completed', 'nursery to 4th grade', '5th and 6th grade',
                  '7th and 8th grade', '9th grade', '10th grade', '11th grade',
                  '12th grade, no diploma', 'high school graduate']


def expected_labels():
    """Label path (after 'Estimate!!Total') that each summed variable must carry."""
    e = {'B15003_001E': [], 'B15002_001E': [], 'B05002_001E': [], 'B25003_001E': [],
         'B05002_013E': ['foreign born'], 'B25003_002E': ['owner occupied']}
    e.update({f'B15003_{i:03d}E': [g] for i, g in zip(B15003_HS, GRADES)})
    e.update({f'B15003_{i:03d}E': [g] for i, g in zip(B15003_BA, DEGREES)})
    for sex, hs0, ba0 in [('male', 3, 15), ('female', 20, 32)]:
        e.update({f'B15002_{hs0 + j:03d}E': [sex, g] for j, g in enumerate(B15002_HS_LEAF)})
        e.update({f'B15002_{ba0 + j:03d}E': [sex, g] for j, g in enumerate(DEGREES)})
    return e


def check_labels(v, table, variables):
    for code, want in expected_labels().items():
        if not code.startswith(table):
            continue
        parts = [p.strip().rstrip(':').lower().replace('-', ' ')
                 for p in variables[code]['label'].split('!!')]
        got = parts[2:]
        ok = parts[:2] == ['estimate', 'total'] and len(got) == len(want) and all(
            g == w or (w == 'high school graduate' and g.startswith(w)) for g, w in zip(got, want))
        if not ok:
            raise RuntimeError(f'ACS {v} {code} label "{variables[code]["label"]}" is not {want}')


def acs_col(df, code):
    x = pd.to_numeric(df[code], errors='coerce')
    return x.where(x >= 0)  # negative values are ACS annotation codes, not estimates


def acs(study):
    folder = RAW / 'census_acs'
    log = PullLog(folder)
    print('ACS 5-year')
    out, none, overlap = [], [], None
    for v in range(2009, THIS_YEAR + 1):
        base = f'{API}{v}/acs/acs5'
        got = {}
        for table, (first, last) in ACS_TABLES.items():
            if v < first or (last and v > last):
                continue
            meta = folder / 'source' / str(v) / f'{table}_variables.json'
            try:
                fetch_file(meta, f'{base}/groups/{table}.json', log)
            except NoData:
                break
            check_labels(v, table, json.loads(meta.read_bytes())['variables'])
            rows = fetch_api(folder / 'source' / str(v) / f'{table}.json', base,
                             {'get': f'group({table})', 'for': 'county:*'}, log)
            if rows is None:
                raise RuntimeError(f'ACS {v} {table}: metadata exists but no data')
            d = pd.DataFrame(rows[1:], columns=rows[0])
            got[table] = d.assign(fips=d['state'] + d['county']).set_index('fips')
        if not got:
            none.append(v)
            continue
        if len(got) < sum(1 for f, l in ACS_TABLES.values() if f <= v and (not l or v <= l)):
            raise RuntimeError(f'ACS {v}: only {sorted(got)} available')
        ten, nat = got['B25003'], got['B05002']
        t = pd.DataFrame({'year': v, 'acs_period': f'{v - 4}-{v}', 'name': ten['NAME']})
        if 'B15003' in got:
            e = got['B15003']
            t['edu_table'] = 'B15003'
            t['pop25'] = acs_col(e, 'B15003_001E')
            t['n_hs_or_less'] = sum(acs_col(e, f'B15003_{i:03d}E') for i in B15003_HS)
            t['n_ba_plus'] = sum(acs_col(e, f'B15003_{i:03d}E') for i in B15003_BA)
        if 'B15002' in got:
            e = got['B15002']
            alt = pd.DataFrame({'pop25': acs_col(e, 'B15002_001E'),
                                'n_hs_or_less': sum(acs_col(e, f'B15002_{i:03d}E') for i in B15002_HS),
                                'n_ba_plus': sum(acs_col(e, f'B15002_{i:03d}E') for i in B15002_BA)})
            if 'B15003' in got:  # overlap vintage: compare the two tables, keep B15003
                a = alt.reindex(t.index)
                overlap = (v, len(a), *(float((ratio(a[c], a['pop25']) - ratio(t[c], t['pop25'])).abs().max())
                                        for c in ['n_hs_or_less', 'n_ba_plus']),
                           float((a['pop25'] - t['pop25']).abs().max()))
            else:
                t['edu_table'] = 'B15002'
                t = t.join(alt)
        t['share_hs_or_less'] = ratio(t['n_hs_or_less'], t['pop25'])
        t['share_ba_plus'] = ratio(t['n_ba_plus'], t['pop25'])
        t['pop_total'] = acs_col(nat, 'B05002_001E')
        t['n_foreign_born'] = acs_col(nat, 'B05002_013E')
        t['share_foreign_born'] = ratio(t['n_foreign_born'], t['pop_total'])
        t['occupied_units'] = acs_col(ten, 'B25003_001E')
        t['n_owner_occupied'] = acs_col(ten, 'B25003_002E')
        t['share_owner_occupied'] = ratio(t['n_owner_occupied'], t['occupied_units'])
        out.append(t.reset_index())
    t = pd.concat(out, ignore_index=True)
    for c in ['pop25', 'n_hs_or_less', 'n_ba_plus', 'pop_total', 'n_foreign_born',
              'occupied_units', 'n_owner_occupied']:
        t[c] = num(t[c], integer=True)
    t = t.sort_values(['fips', 'year']).reset_index(drop=True)
    assert not t.duplicated(['fips', 'year']).any(), 'duplicate fips-year in ACS'
    write_csv(t, folder / 'acs5_county_year.csv')
    log.write()

    yrs = sorted(t['year'].unique())
    need = ['share_hs_or_less', 'share_ba_plus', 'share_foreign_born', 'share_owner_occupied']
    cov, cov_short = coverage_md(t, need, study)
    pr = t['fips'].str.startswith('72')
    ovl = ('not computed (B15002 and B15003 do not overlap in the pulled vintages)' if overlap is None
           else f'in the {overlap[0]} vintage ({overlap[1]:,} counties) the two tables give shares that differ'
                f' by at most {overlap[2]:.6f} (high school or less) and {overlap[3]:.6f} (bachelor\'s or'
                f' higher), and populations 25+ that differ by at most {overlap[4]:,.0f} persons')
    write_text(folder / 'README.md', f"""# ACS 5-year county education, nativity and tenure, {yrs[0]}-{yrs[-1]} vintages

U.S. Census Bureau, American Community Survey 5-year detailed tables, from the Census Data API
datasets `YYYY/acs/acs5`. Pulled {log.dates()} (UTC) by `code/51_pull_census.py`; the URL, time and
size of every downloaded file are in `pull_log.csv`.

## Requests

For each vintage YYYY from 2009 through the latest the API serves, and each table T:

    https://api.census.gov/data/YYYY/acs/acs5?get=group(T)&for=county:*&key=<CENSUS_API_KEY>
    https://api.census.gov/data/YYYY/acs/acs5/groups/T.json        (variable labels; no key)

| table | universe | vintages pulled |
|---|---|---|
| B15003 Educational attainment for the population 25 years and over | population 25+ | 2012-{yrs[-1]} |
| B15002 Sex by educational attainment for the population 25 years and over | population 25+ | 2009-2012 |
| B05002 Place of birth by nativity and citizenship status | total population | 2009-{yrs[-1]} |
| B25003 Tenure | occupied housing units | 2009-{yrs[-1]} |

B15003 is not served for vintages before 2012 (HTTP 404), so 2009-2011 use B15002; B15002 for
2012 is pulled only to check the two tables against each other. Vintages {spans(none) if none else 'none'}
returned no data (HTTP 404) when last checked. The labels of every variable used were checked
against `groups/T.json` for each vintage. The key is read at run time from `CENSUS_API_KEY`
(environment or `~/.config/api_keys.env`) and is stored nowhere here; logged URLs omit it.

## Files

- `acs5_county_year.csv`: tidy county-year file, described below.
- `source/YYYY/T.json`: API responses as received (JSON array; first row is the header). Each
  table comes whole: estimates (`..E`), margins of error (`..M`) and annotation columns (`..EA`,
  `..MA`), plus `GEO_ID`, `NAME`, `state`, `county`.
- `source/YYYY/T_variables.json`: the API's variable labels for that table and vintage.
- `pull_log.csv`: file, URL without key, UTC pull time, bytes.
- `MANIFEST.sha256`: SHA-256 of every other file here (`sha256sum -c MANIFEST.sha256`).

## acs5_county_year.csv

{len(t):,} rows, one per county and vintage; `fips` + `year` is unique. Read `fips` as text.
`year` is the end year of the 5-year period (`year` 2009 = ACS 2005-2009). Shares are proportions
(0-1), rounded to 6 decimals. Blank cells: the API returned no usable estimate (negative ACS
annotation values such as -666666666 are treated as missing) or a zero denominator; nothing is
imputed. Margins of error are not carried into the shares; they are in `source/`.

| column | meaning | definition |
|---|---|---|
| fips | 5-digit county FIPS code (string) | `state` + `county` |
| year | end year of the 5-year period | API vintage |
| acs_period | the five survey years | `year-4`-`year` |
| name | county name | `NAME` |
| edu_table | table used for the education columns | B15003 from 2012, B15002 before |
| pop25 | population 25 years and over | B15003_001E (B15002_001E) |
| n_hs_or_less | 25+ with a high school diploma or equivalent or less schooling | B15003_002E to _018E (B15002_003E to _011E plus _020E to _028E) |
| n_ba_plus | 25+ with a bachelor's degree or higher | B15003_022E to _025E (B15002_015E to _018E plus _032E to _035E) |
| share_hs_or_less | n_hs_or_less / pop25 | proportion |
| share_ba_plus | n_ba_plus / pop25 | proportion |
| pop_total | total population (universe of B05002) | B05002_001E |
| n_foreign_born | foreign-born population | B05002_013E |
| share_foreign_born | n_foreign_born / pop_total | proportion |
| occupied_units | occupied housing units | B25003_001E |
| n_owner_occupied | owner-occupied housing units | B25003_002E |
| share_owner_occupied | n_owner_occupied / occupied_units | proportion |

Some college and associate's degrees fall in neither education group, so the two education
shares do not sum to 1. B15002 and B15003 are tabulations of the same survey responses: {ovl}.
{null_note(t, ['pop25', 'n_hs_or_less', 'n_ba_plus', *need[:2], 'pop_total', 'n_foreign_born', need[2], 'occupied_units', 'n_owner_occupied', need[3]])}

## Coverage

{len(yrs)} vintages ({spans(yrs)}). Puerto Rico's municipios (state 72) are included
({int(pr.sum()):,} rows); drop `fips` starting with 72 for the 50 states and DC. Counties per
vintage and coverage of the study's counties (`out/county_base.csv`, `fips` zero-padded to 5 digits;
a county counts as covered when all four shares are present):

{cov}

{ct_note(t)}

{geo_changes(t)}

## Caveats

- 5-year estimates pool five years of survey responses; consecutive vintages share four of their
  five years, so year-to-year changes are heavily smoothed and not independent. Match a vintage
  to the period it covers (for example, its middle year) or use non-overlapping vintages.
- Each vintage uses the county geography of its end year (see Coverage).
- The 2020 vintage (2016-2020) includes 2020 responses, collected under pandemic disruptions.
- Margins of error are not propagated to the shares; each count's margin of error is in `source/`.

{terms(f'U.S. Census Bureau, American Community Survey 5-year estimates, {yrs[0]}-{yrs[-1]} vintages, tables B15003, B15002, B05002 and B25003, Census Data API datasets YYYY/acs/acs5, accessed {log.dates()}.')}""")
    write_manifest(folder)
    print(f'  {len(t):,} rows, {yrs[0]}-{yrs[-1]}; {cov_short} [{folder_mb(folder):.1f} MB]')


# ---------------------------------------------------------------- Population estimates

POP_COLS = ['SUMLEV', 'STATE', 'COUNTY', 'STNAME', 'CTYNAME', 'YEAR', 'AGEGRP', 'TOT_POP',
            'TOT_MALE', 'H_MALE', 'H_FEMALE', 'NHWA_MALE', 'NHWA_FEMALE', 'NHBA_MALE',
            'NHBA_FEMALE', 'NHIA_MALE', 'NHIA_FEMALE', 'NHAA_MALE', 'NHAA_FEMALE']
AGE_GROUPS = {'share_age15_24': [4, 5], 'share_age25_34': [6, 7], 'share_age35_54': [8, 9, 10, 11],
              'share_age55_64': [12, 13], 'share_age65plus': [14, 15, 16, 17, 18]}
RACE_GROUPS = {'share_hispanic': 'H', 'share_nh_white': 'NHWA', 'share_nh_black': 'NHBA',
               'share_nh_aian': 'NHIA', 'share_nh_asian': 'NHAA'}


def listed_name(dir_url, name, local_dir):
    """Actual file name (the server's capitalization varies by vintage): local copy first, then listing."""
    if local_dir.exists():
        for p in local_dir.iterdir():
            if p.name.lower() == name.lower():
                return p.name
    r = get(dir_url)
    time.sleep(PAUSE)
    for h in re.findall(r'href="([^"?/][^"/]*)"', r.text):
        if h.lower() == name.lower():
            return h
    raise NoData(f'{name} not listed at {dir_url}')


def year_key(pdf, vintage):
    """YEAR codes from the file-layout PDF; checked against the pattern every vintage follows."""
    if vintage < 2020:
        rule = {c: 2007 + c for c in range(3, 13)}
        dropped = {1: f'4/1/{vintage - 9} Census population', 2: f'4/1/{vintage - 9} population estimates base'}
    else:
        rule = {c: 2018 + c for c in range(2, vintage - 2018 + 1)}
        dropped = {1: '4/1/2020 population estimates base'}
    try:
        from pypdf import PdfReader
        text = ' '.join(' '.join((p.extract_text() or '') for p in PdfReader(str(pdf)).pages).split())
    except Exception as e:  # pypdf missing or unreadable PDF: fall back to the rule
        print(f'  note: could not read {pdf.name} ({type(e).__name__}); using the documented rule')
        return rule, dropped, 'the documented rule (layout PDF not parsed)'
    est = {int(c): int(y) for c, y in re.findall(r'(?<!\d)(\d{1,2}) ?= ?7/1/(\d{4}) population estimate', text)}
    base = {int(c): f'4/1/{y} {what}' for c, y, what in re.findall(
        r'(?<!\d)(\d{1,2}) ?= ?4/1/(\d{4}) (Census population|population estimates base)', text)}
    if est != rule or set(base) != set(dropped):
        raise RuntimeError(f'{pdf.name}: YEAR key {est} / {base} differs from the expected {rule} / {dropped}')
    return est, base, f'`docs/{pdf.name}` (parsed and checked)'


def read_popest(path):
    kw = dict(usecols=POP_COLS, dtype={c: str for c in POP_COLS[:5]})
    try:
        return pd.read_csv(path, encoding='utf-8', **kw), 'UTF-8'
    except UnicodeDecodeError:
        return pd.read_csv(path, encoding='latin-1', **kw), 'Latin-1'


def popest(study, vintage):
    folder = RAW / 'census_popest'
    log = PullLog(folder)
    print('Population estimates (county characteristics)')
    frames, notes, keys = [], [], []
    for vin, span in [(2019, '2010-2019'), (vintage, f'2020-{vintage}')]:
        data_dir = f'{POPEST}datasets/{span}/counties/asrh/'
        doc_dir = f'{POPEST}technical-documentation/file-layouts/{span}/'
        data_name = listed_name(data_dir, f'cc-est{vin}-alldata.csv', folder / 'source')
        doc_name = listed_name(doc_dir, f'cc-est{vin}-alldata.pdf', folder / 'docs')
        fetch_file(folder / 'docs' / doc_name, doc_dir + doc_name, log)
        fetch_file(folder / 'source' / data_name, data_dir + data_name, log)
        est, dropped, how = year_key(folder / 'docs' / doc_name, vin)
        df, enc = read_popest(folder / 'source' / data_name)
        df = df[df['SUMLEV'] == '050']
        unknown = set(df['YEAR'].unique()) - set(est) - set(dropped)
        if unknown:
            raise RuntimeError(f'{data_name}: YEAR codes {sorted(unknown)} not in the layout key')
        df = df[df['YEAR'].isin(est)].assign(fips=lambda d: d['STATE'] + d['COUNTY'],
                                             year=lambda d: d['YEAR'].map(est).astype(int))
        ages = df.pivot(index=['fips', 'year'], columns='AGEGRP', values='TOT_POP')
        tot = df[df['AGEGRP'] == 0].set_index(['fips', 'year'])
        pop = tot['TOT_POP']
        t = pd.DataFrame({'vintage': vin, 'name': tot['CTYNAME'], 'state_name': tot['STNAME'],
                          'pop_total': pop})
        for col, groups in AGE_GROUPS.items():
            t[col] = ratio(ages[groups].sum(axis=1), pop)
        t['share_male'] = ratio(tot['TOT_MALE'], pop)
        for col, pre in RACE_GROUPS.items():
            t[col] = ratio(tot[f'{pre}_MALE'] + tot[f'{pre}_FEMALE'], pop)
        age_sum_ok = bool((ages[list(range(1, 19))].sum(axis=1) == ages[0]).all())
        frames.append(t.reset_index())
        keys.append((vin, data_name, doc_name, est, dropped, how, enc, age_sum_ok, data_dir))
    t = pd.concat(frames, ignore_index=True)
    t = t[['fips', 'year', 'vintage', 'name', 'state_name', 'pop_total', *AGE_GROUPS,
           'share_male', *RACE_GROUPS]].sort_values(['fips', 'year']).reset_index(drop=True)
    assert not t.duplicated(['fips', 'year']).any(), 'duplicate fips-year in population estimates'
    write_csv(t, folder / 'popest_county_year.csv')
    log.write()

    try:  # is there a newer 2020s vintage than the one used?
        r = get(POPEST + 'datasets/')
        for y in sorted({int(y) for y in re.findall(r'href="2020-(\d{4})/"', r.text)}):
            if y > vintage:
                try:
                    listed_name(f'{POPEST}datasets/2020-{y}/counties/asrh/', f'cc-est{y}-alldata.csv', Path('-'))
                    notes.append(f'Vintage {y} county characteristics are now listed; re-run with '
                                 f'`--popest-vintage {y}` to switch (2020-{vintage} rows would be replaced).')
                except NoData:
                    pass
    except Exception as e:
        notes.append(f'Could not check for a newer vintage ({type(e).__name__}).')

    yrs = sorted(t['year'].unique())
    cov, cov_short = coverage_md(t, ['pop_total'], study)
    year_md = []
    for vin, data_name, doc_name, est, dropped, how, enc, age_ok, data_dir in keys:
        rows = [[c, d, 'dropped'] for c, d in sorted(dropped.items())]
        rows += [[c, f'7/1/{y} population estimate', y] for c, y in sorted(est.items())]
        year_md.append(f"""### Vintage {vin}: `source/{data_name}`

URL: {data_dir}{data_name} ; layout: `docs/{doc_name}`. Read as {enc}. YEAR key from {how}:

{md_table(['YEAR', 'meaning', 'tidy `year`'], rows)}

Check: the 18 age groups sum to the total in every county-year: {'yes' if age_ok else 'NO'}.
""")
    newer = ('\n'.join(f'- {n}' for n in notes) + '\n') if notes else ''
    write_text(folder / 'README.md', f"""# Population estimates by age, sex, race and Hispanic origin, counties, {yrs[0]}-{yrs[-1]}

U.S. Census Bureau, Population Estimates Program, annual county resident population estimates by
age, sex, race and Hispanic origin ("county characteristics", `cc-est...-alldata`), downloaded
from https://www2.census.gov/programs-surveys/popest/ with the file-layout documents. Pulled
{log.dates()} (UTC) by `code/51_pull_census.py`; URLs, times and sizes are in `pull_log.csv`.

| years | vintage | file |
|---|---|---|
| 2010-2019 | Vintage 2019 (released June 2020) | `datasets/2010-2019/counties/asrh/{keys[0][1]}` |
| 2020-{vintage} | Vintage {vintage} | `datasets/2020-{vintage}/counties/asrh/{keys[1][1]}` |

{newer}
## Files

- `popest_county_year.csv`: tidy county-year file, described below.
- `source/`: the two all-states CSV files as received (one row per county, YEAR code and AGEGRP).
- `docs/`: the Census file-layout PDFs for each file (columns, YEAR and AGEGRP keys, notes).
- `pull_log.csv`: file, URL, UTC pull time, bytes.
- `MANIFEST.sha256`: SHA-256 of every other file here (`sha256sum -c MANIFEST.sha256`).

## YEAR codes

Only July 1 estimates are kept; the April 1 census and estimates-base rows are dropped.

{chr(10).join(year_md)}
## popest_county_year.csv

{len(t):,} rows, one per county and year; `fips` + `year` is unique. Read `fips` as text. Shares
are proportions (0-1) of the county's total resident population on July 1 (`AGEGRP` 0), rounded to
6 decimals. Nothing is imputed.

| column | meaning | source columns |
|---|---|---|
| fips | 5-digit county FIPS code (string) | `STATE` + `COUNTY` |
| year | July 1 estimate year | `YEAR` (key above) |
| vintage | estimates vintage the row comes from | 2019 or {vintage} |
| name, state_name | county and state names | `CTYNAME`, `STNAME` |
| pop_total | resident population | `TOT_POP`, AGEGRP 0 |
| share_age15_24 | ages 15-24 | `TOT_POP`, AGEGRP 4-5 |
| share_age25_34 | ages 25-34 | AGEGRP 6-7 |
| share_age35_54 | ages 35-54 | AGEGRP 8-11 |
| share_age55_64 | ages 55-64 | AGEGRP 12-13 |
| share_age65plus | ages 65 and over | AGEGRP 14-18 |
| share_male | male | `TOT_MALE` |
| share_hispanic | Hispanic or Latino, any race | `H_MALE` + `H_FEMALE` |
| share_nh_white | not Hispanic, White alone | `NHWA_MALE` + `NHWA_FEMALE` |
| share_nh_black | not Hispanic, Black or African American alone | `NHBA_MALE` + `NHBA_FEMALE` |
| share_nh_aian | not Hispanic, American Indian and Alaska Native alone | `NHIA_MALE` + `NHIA_FEMALE` |
| share_nh_asian | not Hispanic, Asian alone | `NHAA_MALE` + `NHAA_FEMALE` |

The race shares are "alone" categories. Not Hispanic Native Hawaiian and Other Pacific Islander
alone and not Hispanic Two or More Races are not reported, so the five group shares sum to less
than 1. Race follows the 1997 OMB standards, with "Some Other Race" census responses reassigned
by the Census Bureau (modified race).

## Coverage

{len(yrs)} years ({spans(yrs)}); counties per year and coverage of the study's counties
(`out/county_base.csv`, `fips` zero-padded to 5 digits):

{cov}

{ct_note(t)} Vintage {vintage} carries the planning regions for every year it covers,
including 2020 and 2021, and has no rows for the 8 historical counties.

{geo_changes(t)}

## Caveats

- Two vintages are spliced at 2019/2020. Vintage 2019 is built from the 2010 Census; Vintage
  {vintage} from the 2020 Census-based estimates base. The series can jump between 2019 and 2020 for
  reasons unrelated to real change (the gap between the 2010-based estimates and the 2020 Census).
  The Census Bureau's 2010-2020 intercensal county characteristics, which close that gap, are at
  `datasets/2010-2020/intercensal/county/asrh/cc-est2020int-alldata.csv` (169 MB, not pulled).
- Estimates for later years of a vintage are revised in the next vintage; a re-run with a newer
  `--popest-vintage` replaces the 2020s rows.
- Each vintage uses its own county geography (see Coverage); Bedford city, Virginia, is part of
  Bedford County (51019) in every year.

{terms(f'U.S. Census Bureau, Population Estimates Program, Annual County Resident Population Estimates by Age, Sex, Race, and Hispanic Origin: April 1, 2010 to July 1, 2019 (CC-EST2019-ALLDATA) and April 1, 2020 to July 1, {vintage} (CC-EST{vintage}-ALLDATA), accessed {log.dates()}.', api=False)}""")
    write_manifest(folder)
    print(f'  {len(t):,} rows, {yrs[0]}-{yrs[-1]}; {cov_short} [{folder_mb(folder):.1f} MB]')
    for n in notes:
        print('  note:', n)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description='Pull SAIPE, SAHIE, population estimates and ACS county data.')
    ap.add_argument('--only', default='saipe,sahie,acs,popest',
                    help='comma-separated subset of saipe,sahie,acs,popest')
    ap.add_argument('--popest-vintage', type=int, default=2025,
                    help='population-estimates vintage for 2020 on (default 2025, the newest as of Oct 2026)')
    a = ap.parse_args()
    study = study_fips()
    jobs = {'saipe': saipe, 'sahie': sahie, 'acs': acs, 'popest': lambda s: popest(s, a.popest_vintage)}
    for name in [s.strip() for s in a.only.split(',') if s.strip()]:
        jobs[name](study)


if __name__ == '__main__':
    try:
        main()
    except Exception:
        import traceback
        sys.stderr.write(scrub(traceback.format_exc()))
        sys.exit(1)
