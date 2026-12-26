"""Pull county-level prescription-opioid and health-system sources (competing explanations).

  arcos -> data/raw/arcos/  Washington Post ARCOS release: oxycodone + hydrocodone dosage
           units shipped to pharmacies and practitioners, county x year 2006-2014, plus the Post's
           county population. Summary files from GitHub wpinvestigative/arcos-api (pinned commit).
           Tidy: arcos_county_year.csv
  ahrf  -> data/raw/hrsa_ahrf/     HRSA Area Health Resources Files, county CSV: latest release
           (2024-2025) plus the 2022-2023 release, which fills 2020-2021.
           Tidy: ahrf_county_year.csv (long) + ahrf_variable_labels.csv
  oeps  -> data/raw/oeps/          Opioid Environment Policy Scan (GitHub healthyregions/oeps,
           pinned commit): every county and state table, the variable registry, theme metadata.
           Tidy: oeps_county_long.csv, oeps_county_variables.csv, oeps_state_policy_long.csv

Re-runnable: a file already on disk is not downloaded again. Tidy files, README.md and
MANIFEST.sha256 are rebuilt on every run. Each folder's PULL_LOG.tsv records when every file
was actually retrieved, so README "date pulled" survives re-runs.

Usage (from the repo root):  python -I code/54_pull_health.py [arcos] [ahrf] [oeps]   (default: all)

Downloads are untrusted data. This script only parses them (CSV, XLSX and named zip members);
it never executes them. -I keeps the working directory and code/ off sys.path.

Not downloaded: the Notre Dame ARCOS portal (arcos.nd.edu; API arcos-api.lucyapps.net) asks users to
agree to data-use restrictions before a query, so its counts have to be requested there.
"""
import csv
import datetime as dt
import hashlib
import io
import json
import re
import sys
import time
import zipfile
from pathlib import Path

import pandas as pd
import requests

sys.stdout.reconfigure(encoding='utf-8', errors='replace')

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
COUNTY_BASE = ROOT / 'out' / 'county_base.csv'

UA = 'county-research data pull (python-requests; polite, sequential)'
SESSION = requests.Session()
SESSION.headers['User-Agent'] = UA
PAUSE = 0.6          # seconds between requests
TRANSIENT = {408, 425, 429, 500, 502, 503, 504}


# ----------------------------------------------------------------------------- helpers
def now_utc():
    return dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


class PullLog:
    """Append-only record of every file this script actually downloaded into a folder."""
    COLS = ['retrieved_utc', 'path', 'bytes', 'sha256', 'url']

    def __init__(self, folder):
        self.path = folder / 'PULL_LOG.tsv'
        self.rows = {}
        if self.path.exists():
            with open(self.path, newline='', encoding='utf-8') as f:
                for r in csv.DictReader(f, delimiter='\t'):
                    self.rows[r['path']] = r

    def add(self, folder, dest, url):
        rel = dest.relative_to(folder).as_posix()
        self.rows[rel] = dict(retrieved_utc=now_utc(), path=rel, bytes=str(dest.stat().st_size),
                              sha256=sha256(dest), url=url)
        self.save()

    def save(self):
        with open(self.path, 'w', newline='', encoding='utf-8') as f:
            w = csv.DictWriter(f, fieldnames=self.COLS, delimiter='\t', lineterminator='\n')
            w.writeheader()
            for k in sorted(self.rows):
                w.writerow(self.rows[k])

    def dates(self):
        d = sorted({r['retrieved_utc'][:10] for r in self.rows.values()})
        return d[0] if len(d) == 1 else (f'{d[0]} to {d[-1]}' if d else 'n/a')


def fetch(url, dest, folder, log, min_bytes=1, tries=4):
    """Download url to dest unless dest already exists. Sequential, retried on transient errors."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        if dest.relative_to(folder).as_posix() not in log.rows:
            print(f'  WARNING: {dest.name} is on disk but not in PULL_LOG.tsv (not fetched by this script)')
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + '.part')
    why = ''
    for k in range(1, tries + 1):
        try:
            with SESSION.get(url, stream=True, timeout=(30, 600)) as r:
                if r.status_code in TRANSIENT:
                    raise requests.ConnectionError(f'HTTP {r.status_code}')
                if r.status_code != 200:
                    raise RuntimeError(f'HTTP {r.status_code} for {url}')     # not transient: stop
                with open(tmp, 'wb') as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
            n = tmp.stat().st_size
            if n < min_bytes:
                raise requests.ConnectionError(f'only {n} bytes (expected >= {min_bytes})')
            tmp.replace(dest)
            log.add(folder, dest, url)
            print(f'  got {dest.relative_to(folder).as_posix()} ({n:,} bytes)')
            time.sleep(PAUSE)
            return True
        except (requests.ConnectionError, requests.Timeout, requests.exceptions.ChunkedEncodingError) as e:
            why = str(e)
            if tmp.exists():
                tmp.unlink()
            if k < tries:
                time.sleep(min(60, 5 * 2 ** (k - 1)))
    raise RuntimeError(f'download failed after {tries} tries: {url} ({why})')


def write_manifest(folder):
    lines = []
    for p in sorted(folder.rglob('*'), key=lambda q: q.relative_to(folder).as_posix()):
        if p.is_file() and p.name != 'MANIFEST.sha256' and not p.name.endswith('.part'):
            lines.append(f'{sha256(p)}  {p.relative_to(folder).as_posix()}')
    (folder / 'MANIFEST.sha256').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
    return len(lines)


def folder_size(folder):
    return sum(p.stat().st_size for p in folder.rglob('*') if p.is_file())


def fips5(s):
    """Normalise a county FIPS to a 5-character string ('1001', '1001.0', 1001 -> '01001')."""
    s = pd.Series(s, dtype='string').str.strip().str.replace(r'\.0+$', '', regex=True)
    ok = s.str.fullmatch(r'\d{1,5}').fillna(False).astype(bool)
    return s.where(ok).str.zfill(5)


def study_fips():
    df = pd.read_csv(COUNTY_BASE, usecols=['fips'], dtype={'fips': str})
    return set(fips5(df['fips']).dropna())


def write_csv(df, path):
    df.to_csv(path, index=False, lineterminator='\n')


def md_table(df):
    cols = [str(c) for c in df.columns]
    out = ['| ' + ' | '.join(cols) + ' |', '|' + '|'.join('---' for _ in cols) + '|']
    for row in df.itertuples(index=False):
        out.append('| ' + ' | '.join('' if pd.isna(v) else str(v) for v in row) + ' |')
    return '\n'.join(out)


def safe_extract(zf, member, dest):
    """Extract one named zip member to an explicit destination (no path taken from the archive)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        with zf.open(member) as src, open(dest, 'wb') as out:
            out.write(src.read())


# ============================================================================= ARCOS (WaPo)
WAPO_SHA = '3a8bc220c3821b8a8ec123d14b96f1223b61ad79'      # wpinvestigative/arcos-api, 2023-06-15
WAPO_RAW = f'https://raw.githubusercontent.com/wpinvestigative/arcos-api/{WAPO_SHA}/'
WAPO_FILES = {                                            # repo path -> local path under source/
    'data/county_annual14.csv': 'county_annual14.csv',
    'data/pop_counties_20062014.csv': 'pop_counties_20062014.csv',
    'data/20062012/county_annual.csv': '20062012/county_annual.csv',
    'data/not_pharms.csv': 'not_pharms.csv',
    'data/county_fips.csv': 'county_fips.csv',
    'data/data_dictionary.csv': 'data_dictionary.csv',
    'data/drug_names.csv': 'drug_names.csv',
    'data/README.md': 'data_README.md',
    'README.md': 'README.md',
    'LICENSE': 'LICENSE',
}


def pull_arcos():
    folder = RAW / 'arcos'
    folder.mkdir(parents=True, exist_ok=True)
    log = PullLog(folder)
    print('[arcos] Washington Post ARCOS summary files')
    for repo_path, local in WAPO_FILES.items():
        fetch(WAPO_RAW + repo_path, folder / 'source' / local, folder, log, min_bytes=50)

    src = folder / 'source'
    ca = pd.read_csv(src / 'county_annual14.csv', dtype=str)
    pop = pd.read_csv(src / 'pop_counties_20062014.csv', dtype=str)
    old = pd.read_csv(src / '20062012' / 'county_annual.csv', dtype=str)
    for d in (ca, old):
        d['fips'] = fips5(d['countyfips'])
        d['year'] = pd.to_numeric(d['year'], errors='raise').astype(int)
        d['pills'] = pd.to_numeric(d['DOSAGE_UNIT'], errors='coerce')
        d['n_tx'] = pd.to_numeric(d['count'], errors='coerce')
    pop['fips'] = fips5(pop['countyfips'])
    pop['year'] = pd.to_numeric(pop['year'], errors='raise').astype(int)
    pop['population'] = pd.to_numeric(pop['population'], errors='coerce')

    nofips = ca[ca['fips'].isna()]
    dups = ca[ca['fips'].notna()].duplicated(['fips', 'year'], keep=False)
    pdup = pop[pop['fips'].notna()].duplicated(['fips', 'year'], keep=False)
    if dups.any() or pdup.any():
        raise RuntimeError(f'duplicate fips-year rows: annual {dups.sum()}, population {pdup.sum()}')

    tidy = (ca[ca['fips'].notna()]
            .merge(pop[['fips', 'year', 'population']], on=['fips', 'year'], how='left')
            .rename(columns={'BUYER_STATE': 'state', 'BUYER_COUNTY': 'county_name',
                             'pills': 'pills_oxy_hydro', 'n_tx': 'transactions_oxy_hydro',
                             'population': 'population_wapo'}))
    tidy = tidy[['fips', 'year', 'state', 'county_name', 'pills_oxy_hydro',
                 'transactions_oxy_hydro', 'population_wapo']].sort_values(['fips', 'year'])
    for c in ('transactions_oxy_hydro', 'population_wapo'):      # pills can be fractional (125 rows)
        tidy[c] = tidy[c].astype('Int64')
    write_csv(tidy, folder / 'arcos_county_year.csv')

    # ---- checks
    st = study_fips()
    years = sorted(tidy['year'].unique())
    nat = ca.groupby('year').agg(pills=('pills', 'sum'), transactions=('n_tx', 'sum'),
                                 counties=('fips', 'nunique')).reset_index()
    tot0612 = ca.loc[ca.year.between(2006, 2012), 'pills'].sum()
    tot0614 = ca['pills'].sum()
    # earlier (2006-2012) vintage vs the 2006-2014 vintage, same county-years
    if old[old.fips.notna()].duplicated(['fips', 'year']).any():
        raise RuntimeError('duplicate fips-year rows in the 2006-2012 vintage')
    m = old[old.fips.notna()].merge(ca[ca.fips.notna()], on=['fips', 'year'], suffixes=('_old', '_new'))
    m['rel'] = (m['pills_new'] - m['pills_old']) / m['pills_old'].where(m['pills_old'] > 0)
    same = (m['pills_old'] == m['pills_new']).mean()
    n_gt10 = int((m['rel'].abs() > 0.10).sum())
    old0612 = old['pills'].sum()
    big = (m.assign(diff=m['pills_new'] - m['pills_old'])
           .groupby(['fips', 'BUYER_COUNTY_new', 'BUYER_STATE_new'])
           .agg(old=('pills_old', 'sum'), new=('pills_new', 'sum'), diff=('diff', 'sum')).reset_index())
    big['change_pct'] = (100 * big['diff'] / big['old']).round(1)
    big['diff_millions'] = (big['diff'] / 1e6).round(1)
    big = (big.sort_values('diff').head(6)
           .rename(columns={'BUYER_COUNTY_new': 'county', 'BUYER_STATE_new': 'state'})
           [['fips', 'county', 'state', 'diff_millions', 'change_pct']])

    # pills per person per year, 2006-2012 (the Post's 2019 headline metric), both vintages
    def per_capita(d):
        d = d[d.fips.notna() & d.year.between(2006, 2012)].merge(pop[['fips', 'year', 'population']],
                                                                  on=['fips', 'year'])
        g = d.groupby(['fips', 'BUYER_COUNTY', 'BUYER_STATE']).agg(
            pills=('pills', 'sum'), pop=('population', 'mean'), n=('year', 'size')).reset_index()
        g = g[g.n == 7]
        g['ppy'] = (g['pills'] / 7 / g['pop']).round(1)
        return g.set_index('fips')
    pc_new, pc_old = per_capita(ca), per_capita(old)
    top = (pc_new.sort_values('ppy', ascending=False).head(8).reset_index()
           .rename(columns={'BUYER_COUNTY': 'county', 'BUYER_STATE': 'state', 'ppy': 'this_release'}))
    top['vintage_2006_2012'] = top['fips'].map(pc_old['ppy'])
    top = top[['fips', 'county', 'state', 'this_release', 'vintage_2006_2012']]
    # study coverage
    have = tidy.groupby('fips')['year'].nunique()
    full = set(have[have == len(years)].index)
    cov_any = len(st & set(have.index))
    cov_full = len(st & full)
    missing_study = sorted(st - set(have.index))
    pop_missing = tidy['population_wapo'].isna().sum()

    stats = dict(rows=len(tidy), counties=tidy.fips.nunique(), years=f'{years[0]}-{years[-1]}',
                 nofips_rows=len(nofips), nofips_pills=int(nofips['pills'].sum()),
                 tot0612=tot0612, tot0614=tot0614, old0612=old0612, same=same, n_gt10=n_gt10, big=big,
                 n_overlap=len(m),
                 cov_any=cov_any, cov_full=cov_full, n_study=len(st), missing_study=missing_study,
                 pop_missing=int(pop_missing), nat=nat, top=top)
    print(f"[arcos] tidy rows {stats['rows']:,}; counties {stats['counties']:,}; {stats['years']}; "
          f"study coverage {cov_any}/{len(st)} (all years: {cov_full})")
    print(f"[arcos] national pills 2006-2012 = {tot0612/1e9:.2f} bn; 2006-2014 = {tot0614/1e9:.2f} bn")
    (folder / 'README.md').write_text(readme_arcos(stats, log), encoding='utf-8', newline='\n')
    n = write_manifest(folder)
    print(f'[arcos] manifest {n} files; folder {folder_size(folder)/1e6:.1f} MB')
    return stats


def readme_arcos(s, log):
    nat = s['nat'].copy()
    nat['pills'] = (nat['pills'] / 1e9).round(3).astype(str) + ' bn'
    nat['transactions'] = nat['transactions'].map('{:,.0f}'.format)
    top = s['top']
    miss = ', '.join(s['missing_study']) if s['missing_study'] else 'none'
    return README_ARCOS.format(
        sha=WAPO_SHA, raw=WAPO_RAW, pulled=log.dates(), rows=f"{s['rows']:,}", counties=f"{s['counties']:,}",
        years=s['years'], cov_any=s['cov_any'], cov_full=s['cov_full'], n_study=s['n_study'], miss=miss,
        nofips_rows=s['nofips_rows'], nofips_pills=f"{s['nofips_pills']:,}", pop_missing=s['pop_missing'],
        tot0612=f"{s['tot0612']/1e9:.2f}", tot0614=f"{s['tot0614']/1e9:.2f}", old0612=f"{s['old0612']/1e9:.2f}",
        same=f"{100*s['same']:.1f}", n_gt10=s['n_gt10'], big=md_table(s['big']),
        n_overlap=f"{s['n_overlap']:,}", nat=md_table(nat), top=md_table(top),
        files='\n'.join(f'- `source/{v}` <- `{k}`' for k, v in WAPO_FILES.items()))


README_ARCOS = """# ARCOS opioid pill shipments by county and year (Washington Post release)

Pulled by `code/54_pull_health.py` (`python -I code/54_pull_health.py arcos`). Date pulled: {pulled} (UTC; per-file times in `PULL_LOG.tsv`).

## What this is

DEA ARCOS (Automation of Reports and Consolidated Orders System) shipments of **oxycodone and
hydrocodone dosage units (pills)**, summed by the county of the buyer (the DEA registrant that
received the shipment) and year, **2006-2014**, as released by The Washington Post. It is the
Post's county summary that served the old API endpoint `/v1/combined_county_annual` (R:
`arcos::summarized_county_annual`), documented in the Post's `plumber.R` as "total pharmacy and
practitioner pill counts by county and year".

**Not in this release: per-drug splits, MME, years after 2014** (see "Not pulled" below).

## Source and exact URLs

The Post's API host (`arcos-api.ext.nomad-project.co.uk`, later `arcos-api.ext.nile.works`) is
gone, but the summary files behind it are public in the Post's GitHub repo
`wpinvestigative/arcos-api`, pinned here to commit `{sha}` (2023-06-15). Every file is fetched
from `{raw}<repo path>`:

{files}

`source/20062012/county_annual.csv` is the Post's earlier 2006-2012 vintage (the July 2019
release). It is kept for the cross-vintage check below and for anyone who needs to reproduce
the Post's 2019 figures. `source/not_pharms.csv` lists the buyer DEA numbers the Post flagged
`mail_hospital`.

## Tidy file: `arcos_county_year.csv`

One row per county x year ({rows} rows, {counties} counties, {years}).

| column | meaning |
|---|---|
| fips | 5-digit county FIPS (string; from the Post's `countyfips`) |
| year | calendar year of the shipment |
| state, county_name | the Post's `BUYER_STATE`, `BUYER_COUNTY` |
| pills_oxy_hydro | `DOSAGE_UNIT`: oxycodone + hydrocodone dosage units (pills) shipped to pharmacies and practitioners in the county |
| transactions_oxy_hydro | `count`: number of ARCOS transaction records behind that total |
| population_wapo | the Post's county population for that year (`pop_counties_20062014.csv`, ACS table B01003_001; see its `variable` column) |

No imputation: a county-year absent from the Post's file is absent here. {nofips_rows} source rows
with no county FIPS ({nofips_pills} pills) are dropped. population_wapo is missing on {pop_missing} rows.

## Coverage of the study's 3,055 counties

{cov_any} of {n_study} study counties appear; {cov_full} have all nine years. Study counties absent:
{miss}.

Absent study counties are almost all small rural counties and Virginia county/city pairs. They
plausibly had no DEA-registered pharmacy or practitioner receiving these drugs, so absence
probably means no in-county buyer, not suppression. That is not verified, and nothing is filled in.

## Checks

- **Published per-capita figures reproduce.** Pills per person per year, 2006-2012, is the
  7-year sum divided by 7 and by mean population. The Post's July 2019 coverage gave Norton city
  VA 306, Martinsville city VA 242, Mingo County WV 203 and Perry County KY 175. The 2006-2012
  vintage gives those values to rounding. This release (2006-2014 vintage) agrees except where
  flagged buyers were removed; Norton falls to 282.

{top}

- **National totals.** This release sums to {tot0612} billion pills for 2006-2012 and
  {tot0614} billion for 2006-2014. The 2006-2012 vintage sums to **{old0612} billion** for
  2006-2012, the Post's "76 billion" headline. The 2006-2014 total sits just under the Post's
  "about 100 billion".
- **Why the vintages differ.** Of {n_overlap} county-years in both vintages, {same}% are
  identical and {n_gt10} differ by more than 10%. The drops sit in a few counties that host
  mail-order or hospital buyers, consistent with the 2006-2014 summary excluding the DEA numbers
  flagged in `source/not_pharms.csv`. That is inferred from the pattern; the repo does not
  state it. Largest 2006-2012 changes (millions of pills):

{big}

  For local retail exposure, the 2006-2014 vintage is the cleaner series. Mail-order volume is
  shipped on to patients elsewhere.

National totals by year (sum over counties with a FIPS):

{nat}

## Not downloaded

1. **Per-drug (oxycodone vs hydrocodone) and MME county-year totals, and 2015-2019.** The
   University of Notre Dame's ARCOS Data Portal (https://arcos.nd.edu, query builder at
   https://arcos.nd.edu/ -> "Query builder") serves transaction-level ARCOS for 14 drugs,
   2006-2019. Its API is `https://arcos-api.lucyapps.net/ARCOS-data/getARCOSLiveData`. The query
   builder asks the user to agree to its data-use restrictions before it calls the API:
   - statistical reporting and analysis only;
   - publish only aggregates of 10 or more transactions;
   - no attempt to identify any person or establishment.

   This script does not call the API. Its `molecule` has to be passed as
   `[{{"name":"OXYCODONE","ndc_no":[]}}]`. The plain `["OXYCODONE"]` returns HTTP 200 with zero
   rows, a silent failure. The panel ends 2019-12-31.
   The portal's "Download All Data" file,
   `https://arcos-full-dataset.s3.amazonaws.com/arcos-fulldataset-2006-2019.csv.gz`, is
   49.2 GB.
2. **The Post's own per-drug county files** are public but large. They are
   transaction-level R serialized files at
   `https://wp-stat.s3.amazonaws.com/dea-pain-pill-database/drugs/ARCOS-<DRUG>-<ST>-<COUNTY>-<FIPS>-ITEMIZED.RDS`:
   3,025 oxycodone files (2.9 GB) and 3,071 hydrocodone files (3.9 GB).
   Bulk TSVs on the same bucket are larger still:
   - `bulk/arcos_all_washpost.tsv.gz`, 6.9 GB;
   - `bulk/arcos_all.tsv.gz`, 15.8 GB.

   Aggregating either route to county x year x drug would add per-drug pills and MME for
   2006-2014.

## Caveats

- Location is the buyer's (pharmacy or practitioner) county, not where patients live. Counties
  with a regional pharmacy hub or a pill-mill pharmacy can be far above their neighbours.
- Oxycodone and hydrocodone only. Other opioids (e.g. fentanyl, morphine, codeine, methadone,
  buprenorphine) are not in this summary.
- FIPS are the Post's `countyfips` (its crosswalk is `source/county_fips.csv`; e.g. Miami-Dade
  is 12086). Check study counties whose code changed after 2010 before joining.
- Counts are shipments reported by distributors and manufacturers, not dispensed prescriptions.

## Terms

The repository's `LICENSE` is the ODC Open Database License (ODbL 1.0), headed by the Post's
guidelines: "If you publish anything based on this data set, please credit The Washington Post,
link to the original source, and send us an email when you've hit publish." ODbL is share-alike
for derived databases. The Notre Dame restrictions above apply only to the Notre Dame portal,
which was not used.
"""


# ============================================================================= HRSA AHRF
AHRF_BASE = 'https://data.hrsa.gov/DataDownload/'
AHRF_RELEASES = [
    dict(release='2024-2025',
         files={'download/AHRF_2024-2025_CSV.zip': 'AHRF/AHRF_2024-2025_CSV.zip',
                'download/AHRF_USER_TECH_2024-2025.zip': 'AHRF/AHRF_USER_TECH_2024-2025.zip'},
         data=('download/AHRF_2024-2025_CSV.zip', 'NCHWA-2024-2025+AHRF+COUNTY+CSV/AHRF2025.csv'),
         tech=('download/AHRF_USER_TECH_2024-2025.zip',
               'Technical Documentation/AHRF 2024-2025 Technical Documentation.xlsx'),
         xwalk=('download/AHRF_USER_TECH_2024-2025.zip', 'Technical Documentation/AHRFCrosswalk2025.xlsx'),
         docs=('download/AHRF_USER_TECH_2024-2025.zip', 'Technical Documentation/')),
    dict(release='2022-2023',
         files={'download/AHRF_CSV_2022-2023.zip': 'StaticDocuments/AHRF_CSV_2022-2023.zip'},
         data=('download/AHRF_CSV_2022-2023.zip', 'AHRF_CSV_2022-2023/DATA/ahrf2023.csv'),
         tech=('download/AHRF_CSV_2022-2023.zip',
               'AHRF_CSV_2022-2023/DOC/AHRF 2022-2023 Technical DocumentationCSV.xlsx'),
         xwalk=('download/AHRF_CSV_2022-2023.zip', 'AHRF_CSV_2022-2023/DOC/AHRFCrosswalk2023.xlsx'),
         docs=('download/AHRF_CSV_2022-2023.zip', 'AHRF_CSV_2022-2023/DOC/')),
]
# AHRF base names (the CSV column minus its two-digit year suffix) -> concept group
AHRF_VARS = {
    'md_nf_activ': 'physicians', 'md_nf_fed_activ': 'physicians', 'do_nf_activ': 'physicians',
    'do_nf_fed_activ': 'physicians',
    'phys_nf_prim_care_pc_exc_rsdt': 'primary care', 'md_nf_prim_care_pc_excl_rsdnt': 'primary care',
    'do_nf_prim_care_pc_excl_rsdnt': 'primary care',
    'md_nf_psych': 'psychiatry', 'md_nf_psych_all_pc': 'psychiatry', 'md_nf_child_psych': 'psychiatry',
    'do_nf_psych': 'psychiatry',
    'md_nf_emerg_med': 'emergency medicine',
    'np_npi': 'other prescribers', 'pa_npi': 'other prescribers',
    'hosp': 'hospitals', 'stgh': 'hospitals', 'sth_comn': 'hospitals', 'critcl_access_hosp': 'hospitals',
    'sth_psych': 'hospitals',
    'hosp_beds': 'hospital beds', 'stgh_hosp_beds': 'hospital beds', 'sth_comn_hosp_beds': 'hospital beds',
    'stgh_psych_care_beds': 'hospital beds', 'stgh_substnc_use_care_beds': 'hospital beds',
    'stgh_ed': 'emergency department', 'stgh_ed_vists': 'emergency department',
    'ed_vists_per_1k_medcr_ffs': 'emergency department', 'medcr_ffs_ed_vists': 'emergency department',
    'stgh_substnc_use_inpat_care': 'hospital SUD/psych services',
    'stgh_substnc_use_outpt_svc': 'hospital SUD/psych services',
    'sth_med_assistd_opid_tx': 'hospital SUD/psych services',
    'stgh_psych_emerg_svc': 'hospital SUD/psych services',
    'fedly_qualfd_hlth_ctr': 'health centers', 'comn_hlth_ctr_grants_only': 'health centers',
    'rural_hlth_clincs': 'health centers', 'comn_mentl_hlth_ctr': 'health centers',
    'nhsc_fte_prim_care_provdrs': 'health centers', 'nhsc_fte_mentl_hlth_provdr': 'health centers',
    'hpsa_prim_care': 'shortage designation', 'hpsa_mentl_hlth': 'shortage designation',
    'popn_est': 'population', 'cens_popn': 'population',
}


def ahrf_tech_table(zf, member):
    """Parse the Technical Documentation sheet: FIELD | CAT | YEAR OF DATA | VARIABLE NAME |
    CHARACTERISTICS | SOURCE | DATE ON, repeated page by page."""
    import openpyxl
    wb = openpyxl.load_workbook(io.BytesIO(zf.read(member)), read_only=True, data_only=True)
    out = []
    for r in wb.worksheets[0].iter_rows(values_only=True):
        cells = ['' if v is None else str(v).strip() for v in r[:7]]
        if len(cells) == 7 and re.fullmatch(r'[a-z0-9_]+_\d{2}', cells[0]) and re.fullmatch(r'[A-Z]{2,3}', cells[1]):
            out.append(dict(ahrf_column=cells[0], category=cells[1], year_of_data=cells[2], label=cells[3],
                            characteristics=cells[4], source=cells[5], date_on=cells[6]))
    return pd.DataFrame(out).drop_duplicates('ahrf_column')


def ahrf_crosswalk(zf, member):
    x = pd.read_excel(io.BytesIO(zf.read(member)), sheet_name=0, dtype=str).fillna('')
    x.columns = [c.strip() for c in x.columns]
    x = x.apply(lambda c: c.str.strip())
    return x.rename(columns={'FIELD-OLD NAME': 'field_id', 'FIELD-NEW NAME': 'ahrf_column'})[['field_id', 'ahrf_column']]


def pull_ahrf():
    folder = RAW / 'hrsa_ahrf'
    folder.mkdir(parents=True, exist_ok=True)
    log = PullLog(folder)
    print('[ahrf] HRSA Area Health Resources Files')
    for rel in AHRF_RELEASES:
        for local, remote in rel['files'].items():
            fetch(AHRF_BASE + remote, folder / local, folder, log, min_bytes=100_000)

    st = study_fips()
    long_parts, labels = [], []
    rel_stats = {}
    for rel in AHRF_RELEASES:
        tag = rel['release']
        # documentation, extracted by explicit member name
        dzip, prefix = rel['docs']
        with zipfile.ZipFile(folder / dzip) as zf:
            for name in zf.namelist():
                if name.startswith(prefix) and not name.endswith('/'):
                    safe_extract(zf, name, folder / 'docs' / tag / Path(name).name)
        with zipfile.ZipFile(folder / rel['tech'][0]) as zf:
            tech = ahrf_tech_table(zf, rel['tech'][1])
        with zipfile.ZipFile(folder / rel['xwalk'][0]) as zf:
            xw = ahrf_crosswalk(zf, rel['xwalk'][1])
        with zipfile.ZipFile(folder / rel['data'][0]) as zf:
            with zf.open(rel['data'][1]) as f:
                header = pd.read_csv(f, nrows=0).columns.tolist()
            pat = re.compile(r'^(' + '|'.join(map(re.escape, AHRF_VARS)) + r')_(\d{2})$')
            want = [c for c in header if pat.match(c)]
            with zf.open(rel['data'][1]) as f:
                df = pd.read_csv(f, dtype=str, usecols=['fips_st_cnty'] + want, encoding='utf-8',
                                 encoding_errors='replace', keep_default_na=False)
        df['fips'] = fips5(df['fips_st_cnty'])
        bad = df['fips'].isna().sum()
        df = df[df['fips'].notna()]
        if df['fips'].duplicated().any():
            raise RuntimeError(f'AHRF {tag}: duplicate county FIPS')
        found = sorted({pat.match(c).group(1) for c in want})
        absent = sorted(set(AHRF_VARS) - set(found))
        nonnum = {}
        for c in want:
            raw = df[c].str.strip()
            num = pd.to_numeric(raw, errors='coerce')
            odd = raw[(raw != '') & num.isna()]
            if len(odd):
                nonnum[c] = sorted(odd.unique())[:5]
            df[c] = num
        lg = df.melt(id_vars='fips', value_vars=want, var_name='ahrf_column', value_name='value')
        lg['variable'] = lg['ahrf_column'].str.replace(r'_\d{2}$', '', regex=True)
        lab = (pd.DataFrame({'ahrf_column': want})
               .merge(tech, on='ahrf_column', how='left').merge(xw, on='ahrf_column', how='left'))
        lab['variable'] = lab['ahrf_column'].str.replace(r'_\d{2}$', '', regex=True)
        doc_year = pd.to_numeric(lab['year_of_data'].where(lab['year_of_data'].str.fullmatch(r'\d{4}').fillna(False)),
                                 errors='coerce')
        sfx = 2000 + lab['ahrf_column'].str[-2:].astype(int)
        mism = lab[doc_year.notna() & (doc_year != sfx)]
        if len(mism):
            print(f'  {tag}: YEAR OF DATA differs from column suffix for', mism[['ahrf_column', 'year_of_data']].values.tolist())
        lab['year'] = doc_year.fillna(sfx).astype(int)
        lab['release'] = tag
        lab['concept'] = lab['variable'].map(AHRF_VARS)
        lg = lg.merge(lab[['ahrf_column', 'year']], on='ahrf_column', how='left')
        lg['release'] = tag
        nn = lg.groupby('ahrf_column')['value'].agg(lambda v: v.notna().sum())
        nst = lg[lg.fips.isin(st)].groupby('ahrf_column')['value'].agg(lambda v: v.notna().sum())
        lab['n_counties_nonmissing'] = lab['ahrf_column'].map(nn).astype(int)
        lab['n_study_nonmissing'] = lab['ahrf_column'].map(nst).fillna(0).astype(int)
        long_parts.append(lg[['fips', 'year', 'variable', 'value', 'release']])
        labels.append(lab)
        rel_stats[tag] = dict(rows_in_file=len(df) + bad, counties=df['fips'].nunique(), bad_fips=bad,
                              study=len(st & set(df['fips'])), missing_study=sorted(st - set(df['fips'])),
                              found=found, absent=absent, nonnum=nonnum,
                              years=sorted(lab['year'].unique()))
        print(f"[ahrf] {tag}: {len(df):,} counties, {len(want)} columns, {len(found)} of {len(AHRF_VARS)} variables; "
              f"study coverage {rel_stats[tag]['study']}/{len(st)}; absent {absent}; non-numeric {list(nonnum)[:5]}")

    lab = pd.concat(labels, ignore_index=True)
    lg = pd.concat(long_parts, ignore_index=True)
    # A variable-year published in both releases keeps the latest release's value (AHRF_RELEASES order).
    rank = {r['release']: i for i, r in enumerate(AHRF_RELEASES)}
    lg['_rank'] = lg['release'].map(rank)
    lg = lg.sort_values(['fips', 'variable', 'year', '_rank'])
    sup = lg.duplicated(['fips', 'variable', 'year'], keep='first')
    kept_keys = lg.loc[~sup, ['variable', 'year', 'release']].drop_duplicates()
    sup_rows = lg[sup].merge(lg[~sup][['fips', 'variable', 'year', 'value']], on=['fips', 'variable', 'year'],
                             suffixes=('_old', '_kept'))
    same = ((sup_rows['value_old'] == sup_rows['value_kept']) |
            (sup_rows['value_old'].isna() & sup_rows['value_kept'].isna()))
    superseded = (sup_rows.assign(same=same).groupby(['variable', 'year', 'release'])['same']
                  .agg(['size', 'mean']).reset_index()
                  .rename(columns={'release': 'superseded_release', 'size': 'counties', 'mean': 'share_identical'}))
    superseded['share_identical'] = superseded['share_identical'].round(3)
    lg = lg[~sup].drop(columns='_rank').sort_values(['fips', 'variable', 'year'])
    lab = lab.merge(kept_keys.assign(in_tidy=True), on=['variable', 'year', 'release'], how='left')
    lab['in_tidy'] = lab['in_tidy'].fillna(False).astype(bool)
    lab = lab[['variable', 'year', 'release', 'in_tidy', 'ahrf_column', 'field_id', 'concept', 'category', 'label',
               'characteristics', 'source', 'date_on', 'n_counties_nonmissing', 'n_study_nonmissing']]
    lab = lab.sort_values(['concept', 'variable', 'year', 'release'])
    if lg.duplicated(['fips', 'variable', 'year']).any():
        raise RuntimeError('AHRF tidy file is not unique on fips-variable-year')
    write_csv(lg, folder / 'ahrf_county_year.csv')
    write_csv(lab, folder / 'ahrf_variable_labels.csv')
    # study counties with gaps
    sg = lg[lg.fips.isin(st) & lg['value'].isna()].groupby('fips').size().sort_values(ascending=False)
    stats = dict(rows=len(lg), nonmissing=int(lg['value'].notna().sum()), counties=lg.fips.nunique(),
                 n_study=len(st), rel=rel_stats, superseded=superseded, lab=lab, study_gaps=sg,
                 nvaryears=int(lab['in_tidy'].sum()))
    print(f"[ahrf] tidy rows {len(lg):,} ({stats['nonmissing']:,} non-missing); variable-years in tidy "
          f"{stats['nvaryears']}; superseded:\n{superseded.to_string(index=False)}")
    print(f"[ahrf] study counties with any missing value: {sg.to_dict()}")
    (folder / 'README.md').write_text(readme_ahrf(stats, log), encoding='utf-8', newline='\n')
    n = write_manifest(folder)
    print(f'[ahrf] manifest {n} files; folder {folder_size(folder)/1e6:.1f} MB')
    return stats


def readme_ahrf(s, log):
    lab = s['lab'][s['lab']['in_tidy']]
    sg = s['study_gaps']
    if len(sg):
        gaps = ', '.join(f'{f} ({n})' for f, n in sg.items())
        gaps = f"Study counties with missing values (number of variable-years): {gaps}."
        if all(f.startswith('09') for f in sg.index):
            gaps += (" All are Connecticut's eight legacy counties. For those fields AHRF reports only the "
                     "2022 planning regions (09110-09190), which are also in the tidy file.")
    else:
        gaps = 'No study county has a missing value.'
    yrs = (lab.groupby(['concept', 'variable'])
           .apply(lambda g: ', '.join(f"{y} ({r})" for y, r in zip(g['year'], g['release'])), include_groups=False)
           .rename('years (release)').reset_index())
    first = lab.drop_duplicates('variable', keep='last')[['variable', 'label', 'characteristics']]
    srcs = (lab.assign(src=lab['source'].str.replace(r'\s+\d{2}$', '', regex=True))
            .groupby('variable')['src'].agg(lambda x: '; '.join(sorted(set(x)))).rename('source').reset_index())
    tab = yrs.merge(first, on='variable', how='left').merge(srcs, on='variable', how='left')
    cov = lab.groupby(['release', 'year'])['n_study_nonmissing'].agg(['min', 'max']).reset_index()
    rel_lines = []
    for tag, r in s['rel'].items():
        rel_lines.append(f"- **{tag}**: {r['counties']:,} county rows with a FIPS ({r['bad_fips']} without); "
                         f"{r['study']} of {s['n_study']} study counties present "
                         f"(absent: {', '.join(r['missing_study']) or 'none'}); data years {', '.join(map(str, r['years']))}; "
                         f"subset variables not in this release: {', '.join(r['absent']) or 'none'}; "
                         f"non-numeric codes seen: {r['nonnum'] or 'none'}")
    return README_AHRF.format(pulled=log.dates(), rows=f"{s['rows']:,}", nonmissing=f"{s['nonmissing']:,}",
                              counties=f"{s['counties']:,}", releases='\n'.join(rel_lines), gaps=gaps,
                              superseded=md_table(s['superseded']), table=md_table(tab), cov=md_table(cov),
                              nvars=lab['variable'].nunique(), nvaryears=s['nvaryears'])


README_AHRF = """# HRSA Area Health Resources Files (AHRF), county level

Pulled by `code/54_pull_health.py` (`python -I code/54_pull_health.py ahrf`). Date pulled: {pulled} (UTC; per-file times in `PULL_LOG.tsv`).

## Source and exact URLs

HRSA Bureau of Health Workforce, National Center for Health Workforce Analysis. Topic page
https://data.hrsa.gov/topics/health-workforce/ahrf; downloads at
https://data.hrsa.gov/data/download?data=AHRF. No sign-in and no click-through.

| local file | URL |
|---|---|
| `download/AHRF_2024-2025_CSV.zip` (county data, **latest release**, Aug 2025) | https://data.hrsa.gov/DataDownload/AHRF/AHRF_2024-2025_CSV.zip |
| `download/AHRF_USER_TECH_2024-2025.zip` (technical documentation, user guide, crosswalk, what's new) | https://data.hrsa.gov/DataDownload/AHRF/AHRF_USER_TECH_2024-2025.zip |
| `download/AHRF_CSV_2022-2023.zip` (county data + its DOC folder, previous CSV release) | https://data.hrsa.gov/DataDownload/StaticDocuments/AHRF_CSV_2022-2023.zip |

`docs/<release>/` holds the documentation extracted from those zips: Technical Documentation
(field, year of data, source, date on file), User Guide, Crosswalk, What's New, and the
2022-2023 Data Use License Agreement. The data CSVs are read straight from the zips and not
kept extracted.

**Why two releases.** Since the 2022-2023 release, each AHRF variable carries only its two most
recent data years, so the latest release alone has just 2022-2023 for physician and hospital
counts. Adding the 2022-2023 release gives four contiguous years per variable:
- 2020-2023 for AMA physician counts, AHA hospital items and Medicare ED visits;
- 2021-2024 for FQHC/RHC/CMHC counts, NP/PA counts and population estimates;
- 2022-2025 for HPSA codes and health-center grantees.

Census population is 2010 and 2020. Earlier years (back to 2010) are only in pre-2022
releases. Those are fixed-width ASCII with their own layouts, about 25 MB each, at the same
downloads page (e.g. `AHRF/AHRF_2019-2020.ZIP` plus `AHRF/AHRF_USER_TECH_2019-2020.zip`). They
were not pulled.

## Tidy files

`ahrf_county_year.csv`: long, {rows} rows ({nonmissing} non-missing), {counties} counties, {nvars} variables,
{nvaryears} variable-years. Unique on fips x variable x year.

| column | meaning |
|---|---|
| fips | 5-digit county FIPS (string; AHRF `fips_st_cnty`) |
| year | the Technical Documentation's "YEAR OF DATA" for that column |
| variable | AHRF column name without its two-digit year suffix (e.g. `md_nf_activ`) |
| value | numeric value as published. Blank = blank in AHRF. No imputation. |
| release | AHRF release the row comes from (`2024-2025` or `2022-2023`) |

A few variable-years are published in both releases. Wherever the 2024-2025 file has the
county, the tidy file takes its value. The 2022-2023 value is used only for the few counties
absent from the 2024-2025 file, and the `release` column says which. Overlaps, compared over
counties present in both:

{superseded}

In the labels file, `in_tidy` marks the release x column pairs that supply at least one row.

Counts are raw counts, not per-capita. Divide by `popn_est` or another population yourself.

`ahrf_variable_labels.csv` has one row per release x AHRF column, with these columns:
variable, year, release, in_tidy, ahrf_column, field_id (old F-number), concept, category,
label, characteristics, source, date_on, n_counties_nonmissing, n_study_nonmissing.

## Coverage

{releases}

Non-missing values among the study's 3,055 counties, by release and year (min-max across variables):

{cov}

{gaps}

## Variables, years and sources

{table}

## Caveats

- "Year" is the data year. Reference dates differ by source:
  - AMA Physician Masterfile counts are as of 31 December.
  - AHA Annual Survey items are for the hospital's fiscal year.
  - CMS Provider of Services counts (FQHCs, RHCs, CMHCs) are point-in-time.
  - Population estimates are as of 1 July.
  - HPSA codes are as of the month in the label: 1 = whole county, 2 = part of the county.
  See `source` and `date_on` in the labels file and the Technical Documentation.
- Hospital service-line indicators (`stgh_ed`, `stgh_substnc_use_inpat_care`,
  `stgh_substnc_use_outpt_svc`, `sth_med_assistd_opid_tx`, `stgh_psych_emerg_svc`) count the
  short-term general hospitals that told the AHA Annual Survey they offer the service. Each
  release carries one year: 2021 from 2022-2023 and 2023 from 2024-2025. They are subject to
  AHA non-response.
- Physician counts are by practice address and exclude inactive physicians where the label says
  so. MDs and DOs are separate fields. `phys_nf_prim_care_pc_exc_rsdt` is MD + DO.

## Terms (read before sharing)

AHRF is free to download, but it carries use restrictions:
- The 2024-2025 User Guide says reproduction for reuse or resale is not authorized without the
  Bureau's permission.
- Data from the American Dental Association, American Hospital Association and American Medical
  Association are copyrighted and may not be copied or reproduced without the copyright
  owner's consent.
- The 2022-2023 zip includes a Data Use License Agreement (`docs/2022-2023/2022-2023_AHRFDUA.doc`):
  no distribution of the file to third parties, no sale, and attribution.
  Attribution form: "Area Health Resources Files (AHRF) 2024-2025. US Department of Health and
  Human Services, Health Resources and Services Administration, Bureau of Health Workforce,
  Rockville, MD."

The tidy subset includes AMA- and AHA-derived counts, so keep it out of git and public
repositories. `data/` is gitignored. Publish only derived estimates.
"""


# ============================================================================= OEPS
OEPS_SHA = '2f94ef58162c632fcca57cd92db82efbed22bb04'     # healthyregions/oeps main, 2026-10-26
OEPS_RAW = f'https://raw.githubusercontent.com/healthyregions/oeps/{OEPS_SHA}/'
OEPS_TREE = f'https://api.github.com/repos/healthyregions/oeps/git/trees/{OEPS_SHA}?recursive=1'
OEPS_EXTRA = {
    'docs/src/reference/registry/variables.csv': 'dictionary/variables.csv',
    'docs/src/reference/data-dictionaries/C_Dict.xlsx': 'dictionary/C_Dict.xlsx',
    'docs/src/reference/data-dictionaries/S_Dict.xlsx': 'dictionary/S_Dict.xlsx',
    'explorer/meta/csvDownloads.json': 'source/csvDownloads.json',
    'README.md': 'source/README.md',
    'CHANGELOG.md': 'source/CHANGELOG.md',
    'LICENSE': 'source/LICENSE',
}
# themes kept in the long county file (everything else stays in the raw tables)
OEPS_COUNTY_THEMES = ['Access_MOUDs', 'Access_SubstanceUseTreatment', 'Access_OpioidUseTreatment',
                      'Access_FQHCs', 'Access_Hospitals', 'Access_Mental_Health', 'Access_Pharmacies',
                      'Access_HCVTesting', 'Access_HIVTesting', 'Access_SSP', 'Opioid_Outcomes',
                      'Healthcare_Provider_Access']
OEPS_COUNTY_EXTRA_VARS = ['TotPop', 'TotTracts']
OEPS_STATE_THEMES = ['Naloxone_Policy', 'Good_Samaritan_Laws', 'PDMP_Presence', 'Bup_Policy_Proportion',
                     'Medicaid_Policy_Proportion', 'Syringe_Policy', 'Medical_Marijuana_Policy']
# Reference period by (theme, table), read from the theme metadata files in metadata/*.md
# ('*' = any table). Travel times are tract-centroid to tract-centroid, capped at 90 min.
_OSRM = 'drive/bike/walk times from 2019 OSRM tract matrices'
_OSM25 = 'drive times from 2025 OSMnx/SPASTC tract matrices; *2 variants double the drive time (impedance)'
OEPS_REF = {
    ('Access_MOUDs', 'county-2020'): 'SAMHSA Treatment Locator providers extracted Sep 2020 (naltrexone: SAMHSA 2019 '
                                     'list + Vivitrol.com); ' + _OSRM,
    ('Access_MOUDs', 'county-2021'): 'certified OTPs from the SAMHSA OTP Directory (table year 2021; extract date not '
                                     'stated); 2019 OSRM drive times',
    ('Access_MOUDs', 'county-2025'): 'SAMHSA Treatment Locator providers extracted May 2025 (incl. telehealth '
                                     'buprenorphine); ' + _OSM25,
    ('Access_SubstanceUseTreatment', 'county-2020'): 'SAMHSA locator SUT facilities, table year 2020; 2019 OSRM drive times',
    ('Access_SubstanceUseTreatment', 'county-2025'): 'SAMHSA locator SUT facilities, 2025 extract; ' + _OSM25,
    ('Access_FQHCs', 'county-2018'): 'TotTracts = census tracts in county (2010 tracts)',
    ('Access_FQHCs', 'county-2020'): 'HRSA FQHC sites as geocoded for the US COVID Atlas (metadata: "2021 measure"); '
                                     '2019 OSRM drive times',
    ('Access_FQHCs', 'county-2025'): 'HRSA FQHC data downloaded 31 Jan 2025; ' + _OSM25,
    ('Access_Hospitals', 'county-2020'): 'hospitals from CovidCareMap/HCRIS (metadata: "2021 measure"); 2019 OSRM drive times',
    ('Access_Hospitals', 'county-2025'): 'CMS Provider Data hospital list (2025); ' + _OSM25,
    ('Access_Mental_Health', 'county-2020'): 'mental health providers, table year 2020 (metadata documents only the 2025 '
                                             'source); 2019 OSRM drive times',
    ('Access_Mental_Health', 'county-2025'): 'SAMHSA locator mental health providers (2025); ' + _OSM25,
    ('Access_Pharmacies', 'county-2019'): 'InfoGroup/Data Axle 2019 pharmacy locations (NAICS 446110); 2019 OSRM drive times',
    ('Access_Pharmacies', 'county-2025'): 'Overture Maps POI release (2025); ' + _OSM25,
    ('Access_HCVTesting', 'county-2025'): 'SAMHSA locator HCV testing sites (2025); ' + _OSM25,
    ('Access_HIVTesting', 'county-2025'): 'SAMHSA locator HIV testing sites (2025); ' + _OSM25,
    ('Opioid_Outcomes', '*'): 'via HepVu: OdMortRt = drug overdose deaths per 100k (CDC NCHS/NVSS) for the table year; '
                              'OdMortRtAv = 5-year average (metadata: 2015-2019; title: 2016-2020); OpRxRt = CDC/IQVIA '
                              'retail opioid dispensing per 100 persons for the table year',
    ('Healthcare_Provider_Access', '*'): 'Dartmouth Atlas PCSA tract file, data date 2010 (clinically active PCPs '
                                         'and specialists), summed to county',
    ('Demographic_Characteristics', '*'): 'Census/ACS by table year (1980-2000 decennial via NHGIS, interpolated to '
                                          '2018 county geometries; ACS for 2018 and 2023); see metadata',
}


def oeps_tables(tree):
    out = []
    for t in tree['tree']:
        p = t['path']
        if t['type'] == 'blob' and re.fullmatch(r'backend/oeps/data/tables/(county|state)-[a-z0-9-]+\.csv', p):
            out.append(p)
    return sorted(out)


def pull_oeps():
    folder = RAW / 'oeps'
    folder.mkdir(parents=True, exist_ok=True)
    log = PullLog(folder)
    print('[oeps] Opioid Environment Policy Scan')
    fetch(OEPS_TREE, folder / 'source' / f'git_tree_{OEPS_SHA[:12]}.json', folder, log, min_bytes=1000)
    tree = json.loads((folder / 'source' / f'git_tree_{OEPS_SHA[:12]}.json').read_text(encoding='utf-8'))
    if tree.get('truncated'):
        raise RuntimeError('GitHub tree listing truncated')
    tables = oeps_tables(tree)
    meta = sorted(t['path'] for t in tree['tree']
                  if t['type'] == 'blob' and re.fullmatch(r'metadata/[^/]+\.md', t['path']))
    for p in tables:
        fetch(OEPS_RAW + p, folder / 'tables' / Path(p).name, folder, log, min_bytes=100)
    for p in meta:
        fetch(OEPS_RAW + p, folder / 'metadata' / Path(p).name, folder, log, min_bytes=10)
    for p, local in OEPS_EXTRA.items():
        fetch(OEPS_RAW + p, folder / local, folder, log, min_bytes=10)

    st = study_fips()
    var = pd.read_csv(folder / 'dictionary' / 'variables.csv', dtype=str).fillna('')
    var['tables'] = var['table_sources'].str.split(',').apply(lambda xs: [x.strip() for x in xs if x.strip()])
    theme = dict(zip(var['name'], var['metadata']))

    # ---- FIPS artifacts. A code that appears in only one county table is not a county: in
    # county-2025, tract GEOIDs that lost their leading zero were cut to 5 characters
    # (LA County tract 6037xxxxxx -> '60371'), giving 363 rows such as 10010, 60371, 80010, 90010.
    ctabs = [Path(p).stem for p in tables if Path(p).stem.startswith('county-')]
    seen = {}
    for name in ctabs:
        f = pd.read_csv(folder / 'tables' / f'{name}.csv', dtype=str, usecols=['FIPS'], keep_default_na=False)['FIPS']
        seen[name] = set(fips5(f).dropna())
    cnt = {}
    for s in seen.values():
        for x in s:
            cnt[x] = cnt.get(x, 0) + 1
    artifacts = {name: sorted(x for x in s if cnt[x] == 1) for name, s in seen.items()}

    # ---- county long file
    keep = set(var.loc[var['metadata'].isin(OEPS_COUNTY_THEMES), 'name']) | set(OEPS_COUNTY_EXTRA_VARS)
    parts, tstats, flags = [], [], []
    present, nonmiss = {}, {}        # variable -> county tables holding it; (variable, table) -> (n, n_study)
    for name in ctabs:
        year = int(re.search(r'(\d{4})$', name).group(1))
        df = pd.read_csv(folder / 'tables' / f'{name}.csv', dtype=str, keep_default_na=False)
        df['fips'] = fips5(df['FIPS'])
        nbad = df['fips'].isna().sum()
        df = df[df['fips'].notna()]
        dup = int(df['fips'].duplicated().sum())
        art = df['fips'].isin(artifacts[name])
        art_vals = int((df.loc[art].drop(columns=['HEROP_ID', 'FIPS', 'fips'])
                        .apply(lambda c: c.str.strip().replace({'NA': ''}) != '').sum().sum()))
        df = df[~art]
        # variables blank for every county whose raw FIPS lost its leading zero, but filled elsewhere
        short = df['FIPS'].str.strip().str.replace(r'\.0+$', '', regex=True).str.len() < 5
        if short.any():
            for c in df.columns.drop(['HEROP_ID', 'FIPS', 'fips']):
                v = pd.to_numeric(df[c].str.strip(), errors='coerce')
                if v[short].notna().sum() == 0 and v[~short].notna().mean() > 0.5:
                    flags.append(dict(table=name, variable=c, blank_states=','.join(sorted(df.loc[short, 'fips'].str[:2].unique())),
                                      n_counties_blank=int(short.sum())))
        instudy = df['fips'].isin(st)
        for c in df.columns.drop(['HEROP_ID', 'FIPS', 'fips']):
            present.setdefault(c, []).append(name)
            nb = ~df[c].str.strip().isin(['', 'NA', 'NaN', 'nan'])
            nonmiss[(c, name)] = (int(nb.sum()), int((nb & instudy).sum()))
        cols = [c for c in df.columns if c in keep]
        tstats.append(dict(table=name, data_year=year, rows=len(df) + nbad + int(art.sum()), counties=df['fips'].nunique(),
                           study=len(st & set(df['fips'])), artifact_rows_dropped=int(art.sum()),
                           artifact_values=art_vals, dup_fips=dup, n_vars=len(df.columns) - 3, kept_vars=len(cols)))
        if not cols:
            continue
        lg = df.melt(id_vars='fips', value_vars=cols, var_name='variable', value_name='raw')
        lg['raw'] = lg['raw'].str.strip()
        lg['value'] = pd.to_numeric(lg['raw'].replace({'': None, 'NA': None, 'NaN': None, 'nan': None}),
                                    errors='coerce')
        odd = lg[(lg['raw'].notna()) & (~lg['raw'].isin(['', 'NA', 'NaN', 'nan'])) & lg['value'].isna()]
        if len(odd):
            print(f'  {name}: {len(odd)} non-numeric values kept blank, e.g. {odd["raw"].unique()[:3].tolist()}')
        lg['year'] = year
        lg['table'] = name
        parts.append(lg[['fips', 'year', 'variable', 'value', 'table']])
    clong = pd.concat(parts, ignore_index=True).sort_values(['fips', 'variable', 'year', 'table'])
    clong['theme'] = clong['variable'].map(theme)
    write_csv(clong, folder / 'oeps_county_long.csv')

    # ---- county variable table, built from the columns actually in the county tables. The registry's
    # table_sources is incomplete (e.g. BupTmDr/MetTmDr/NaltTmDr sit in county-2025 but list only tract/zcta).
    titles_off = {'AnyNalxFr': 'registry title describes a standing-order law; the name and metadata say any naloxone law',
                  'NalxPrStFr': 'registry title says "Naloxone Law in Effect"; the name says standing/protocol order',
                  'OdMortRtAv': 'title says 2016-2020; metadata says 5-year average 2015-2019'}
    reg = var.drop_duplicates('name').set_index('name')
    fl = pd.DataFrame(flags, columns=['table', 'variable', 'blank_states', 'n_counties_blank'])
    long_vars = set(clong['variable'].unique())
    rows = []
    for vn, tabs in present.items():
        r = reg.loc[vn] if vn in reg.index else None
        th = r['metadata'] if r is not None else ''
        q = [f'{t}: blank for all {n} counties in states {s} (FIPS-format mismatch in OEPS)'
             for t, s, n in fl.loc[fl['variable'] == vn, ['table', 'blank_states', 'n_counties_blank']]
             .itertuples(index=False)]
        if r is None:
            q.append('not in the OEPS variable registry')
        else:
            regtabs = [t for t in r['tables'] if t.startswith('county-')]
            if sorted(set(tabs) - set(regtabs)):
                q.append('registry table_sources omits ' + ', '.join(sorted(set(tabs) - set(regtabs))))
            if sorted(set(regtabs) - set(tabs)):
                q.append('registry lists ' + ', '.join(sorted(set(regtabs) - set(tabs))) + ' but the column is absent')
        if vn in titles_off:
            q.append(titles_off[vn])
        rows.append(dict(
            variable=vn, title=r['title'] if r is not None else '', type=r['type'] if r is not None else '',
            description=r['description'] if r is not None else '', theme=th, county_tables=';'.join(tabs),
            data_years=';'.join(sorted({t.rsplit('-', 1)[-1] for t in tabs})),
            longitudinal=r['longitudinal'] if r is not None else '', in_long_file=vn in long_vars,
            reference_note=oeps_ref_note(th, tabs), quality_flag=' | '.join(q),
            nonmissing_by_table=';'.join(f'{t}:{nonmiss[(vn, t)][0]}' for t in tabs),
            study_nonmissing_by_table=';'.join(f'{t}:{nonmiss[(vn, t)][1]}' for t in tabs)))
    cv = pd.DataFrame(rows).sort_values(['theme', 'variable'])
    write_csv(cv, folder / 'oeps_county_variables.csv')

    # ---- state policy long file (naloxone and other state laws; OEPS has no county naloxone measure)
    skeep = set(var.loc[var['metadata'].isin(OEPS_STATE_THEMES), 'name'])
    sparts = []
    for p in tables:
        name = Path(p).stem
        if not name.startswith('state-'):
            continue
        year = int(re.search(r'(\d{4})$', name).group(1))
        df = pd.read_csv(folder / 'tables' / f'{name}.csv', dtype=str, keep_default_na=False)
        cols = [c for c in df.columns if c in skeep]
        if not cols:
            continue
        df['state_fips'] = df['FIPS'].str.strip().str.replace(r'\.0+$', '', regex=True).str.zfill(2)
        lg = df.melt(id_vars='state_fips', value_vars=cols, var_name='variable', value_name='value')
        lg['value'] = lg['value'].str.strip().replace({'': None, 'NA': None})
        lg['year'] = year
        lg['table'] = name
        sparts.append(lg[['state_fips', 'year', 'variable', 'value', 'table']])
    slong = pd.concat(sparts, ignore_index=True).sort_values(['state_fips', 'variable', 'year'])
    slong['theme'] = slong['variable'].map(theme)
    write_csv(slong, folder / 'oeps_state_policy_long.csv')

    tst = pd.DataFrame(tstats)
    stats = dict(clong=clong, cv=cv, slong=slong, tst=tst, fl=fl, artifacts=artifacts, n_study=len(st),
                 ntables=len(tables), nmeta=len(meta), titles_off=titles_off)
    print(f'[oeps] county long rows {len(clong):,} ({clong.value.notna().sum():,} non-missing), '
          f'{clong.variable.nunique()} variables; county variables listed {len(cv)}; state policy rows {len(slong):,}')
    print(tst.to_string(index=False))
    (folder / 'README.md').write_text(readme_oeps(stats, log), encoding='utf-8', newline='\n')
    n = write_manifest(folder)
    print(f'[oeps] manifest {n} files; folder {folder_size(folder)/1e6:.1f} MB')
    return stats


def oeps_ref_note(theme, tables):
    """Reference period per county table, from OEPS_REF; tables sharing one note are listed together."""
    out = {}
    for t in tables:
        n = OEPS_REF.get((theme, t)) or OEPS_REF.get((theme, '*')) or f'table data year {t.rsplit("-", 1)[-1]}'
        out.setdefault(n, []).append(t)
    return ' | '.join(f"{', '.join(ts)}: {n}" for n, ts in out.items())


def readme_oeps(s, log):
    clong, cv, tst = s['clong'], s['cv'], s['tst']
    acc = cv[cv['in_long_file']][['variable', 'title', 'theme', 'data_years']]
    art = {k: v for k, v in s['artifacts'].items() if v}
    art_txt = '; '.join(f"{k}: {len(v)} codes, e.g. {', '.join(v[:6])}" for k, v in art.items()) or 'none'
    fl = s['fl']
    flt = (fl.groupby(['table', 'blank_states', 'n_counties_blank'])['variable']
           .agg(lambda x: ', '.join(sorted(x))).reset_index()) if len(fl) else fl
    titles = '\n'.join(f'  - `{k}`: {v}' for k, v in s['titles_off'].items())
    return README_OEPS.format(
        sha=OEPS_SHA, raw=OEPS_RAW, pulled=log.dates(), ntables=s['ntables'], nmeta=s['nmeta'],
        rows=f'{len(clong):,}', nonmissing=f'{int(clong.value.notna().sum()):,}', nvars=clong.variable.nunique(),
        srows=f"{len(s['slong']):,}", svars=s['slong'].variable.nunique(), tst=md_table(tst), acc=md_table(acc),
        n_study=s['n_study'], themes=', '.join(OEPS_COUNTY_THEMES), sthemes=', '.join(OEPS_STATE_THEMES),
        art=art_txt, flags=md_table(flt) if len(fl) else 'none', titles=titles)


README_OEPS = """# Opioid Environment Policy Scan (OEPS), county (and state) tables

Pulled by `code/54_pull_health.py` (`python -I code/54_pull_health.py oeps`). Date pulled: {pulled} (UTC; per-file times in `PULL_LOG.tsv`).

## Source and exact URLs

Healthy Regions & Policies Lab, University of Illinois Urbana-Champaign. Repo
https://github.com/healthyregions/oeps, explorer https://oeps.healthyregions.org. The explorer's
download page links to the same GitHub files (`source/csvDownloads.json`).

The repo is pinned to commit `{sha}` (main, 2026-10-26). Every file comes from
`{raw}<repo path>`. The file list comes from
`https://api.github.com/repos/healthyregions/oeps/git/trees/{sha}?recursive=1`, saved as
`source/git_tree_*.json`.

- `tables/`: all {ntables} county-* and state-* tables, from `backend/oeps/data/tables/`.
  The year in the file name is the table's data year.
- `dictionary/variables.csv`: the OEPS variable registry (name, title, type, description,
  table_sources, theme). From `docs/src/reference/registry/variables.csv`.
- `dictionary/C_Dict.xlsx`, `dictionary/S_Dict.xlsx`: legacy v1 county and state dictionaries.
- `metadata/`: all {nmeta} theme metadata files (sources, extraction dates, methods,
  limitations), from `metadata/*.md`.
- `source/`: README, CHANGELOG, LICENSE, csvDownloads.json.

## Tidy files

`oeps_county_long.csv` ({rows} rows, {nonmissing} non-missing, {nvars} variables) covers the
health-access and opioid themes ({themes}) plus TotPop and TotTracts. Columns: fips (5-digit
string), year (the table's data year), variable, value (numeric; blank = missing or capped in
the source), table (source table), theme. Other themes (ACS demographics, segregation,
incarceration, etc.) are in `tables/` untouched.

`oeps_county_variables.csv` lists every county-level OEPS variable with:
- its county tables and data years;
- `reference_note`: the reference period from the theme metadata;
- whether it is in the long file;
- non-missing counts, overall and among study counties, per table.

`oeps_state_policy_long.csv` ({srows} rows, {svars} variables; columns state_fips, year,
variable, value as text, table, theme) covers the state laws ({sthemes}). It is here because
**OEPS has no county-level naloxone measure**. Naloxone appears only as state law variables
(RAND OPTIC-vetted naloxone policy data; state-2017 to state-2022 tables):
- AnyNalxDt / AnyNalxFr: any naloxone law;
- NalxPrStDt / NalxPrStFr: distribution through a standing or protocol order;
- NalxPresDt / NalxPresFr: pharmacist prescriptive authority.

The *Dt variables are effective dates and the *Fr variables are the fraction of the year in
effect.

## County tables and coverage of the study's {n_study} counties

`rows` counts every row in the source table. `artifact_rows_dropped` rows were removed from the
long file because their FIPS is not a county. `artifact_values` counts non-blank cells on those rows.

{tst}

**FIPS artifacts (dropped):** {art}. Each code appears in no other OEPS county table. They come
from tract GEOIDs that lost their leading zero and were cut to five characters, e.g. LA County
tract `6037...` became `60371`-`60379`, and Autauga AL `01001...` became `10010`.

**Variables blanked by the same bug (kept, flagged in `oeps_county_variables.csv`):** these are
blank for every county whose raw FIPS had four digits, i.e. states 01-09. Their values sit on
the dropped artifact rows.

{flags}

Use the `*AvTmDr`, `*CtTmDr` and `*TmDrP` families instead; they are complete in those states.
The registry titles the flagged `*TmDr`/`*TmBk`/`*TmWk` columns "(tract/ZIP)". Their county
meaning is undocumented, and they are close to but not equal to `*AvTmDr`.

## Variables in the long file

{acc}

## Caveats

- **"Distance to nearest buprenorphine provider" exists only at tract and ZCTA level**
  (`BupMinDis`, `MetMinDis`, `NaltMinDis`, `OtpMinDis`, `MoudMinDis`; tract-2020/2025,
  zcta-2020/2025). County tables carry tract-based summaries instead:
  - `*AvTmDr`: mean drive time in minutes from the county's tracts to the nearest provider;
  - `*CtTmDr`: count of tracts within 30 minutes;
  - `*TmDrP`: share of tracts within 30 minutes.

  The `*2` variants (2025) double drive time as an impedance factor. Bike and walk
  versions exist in county-2020. The tract and ZCTA tables hold the distances. They were not
  pulled; for example `tract-2020.csv` is 52.5 MB and `tract-2025.csv` is 66.5 MB, in the same
  `backend/oeps/data/tables/` folder. They can be aggregated to counties if needed.
- Drive times are capped at 90 minutes (180 with impedance). Capped and missing both appear
  blank. Times are centroid to centroid, so a tract containing a provider has time 0.
- The access measures are cross-sections, not a county-year series:
  - provider locations extracted September 2020 (county-2020), the OTP directory (county-2021),
    and May 2025 (county-2025);
  - methods differ between 2020 (OSRM 2019 matrices) and 2025 (OSMnx/SPASTC).
  The only annual county series in these themes is `OdMortRt` (2014-2021). `OpRxRt` covers
  2020 and 2022. TotPop recurs in the decennial and ACS tables.
- Connecticut's 2025 access measures are blank for the 8 legacy counties: CT tracts carry
  planning-region codes. Alaska travel times are flagged as unreliable by OEPS.
- FIPS arrive with and without leading zeros; all are padded to 5 here.
- Registry titles that contradict the variable name or metadata (go by the name and metadata):
{titles}

## Terms

The repo is licensed GPL-3.0. Zenodo lists the data warehouse as "other (open)". Cite as the
OEPS README asks: Cox A, Wimer A, Lambert S, et al. (2024). healthyregions/oeps: Opioid
Environment Policy Scan (OEPS) Data Warehouse (v2.0). Zenodo.
https://doi.org/10.5281/zenodo.5842465 (v1: https://doi.org/10.5281/zenodo.4747876).

Zenodo's API currently shows 5842465 as the v1.0 record, with concept DOI 10.5281/zenodo.4747875.
Cite the commit above as well. Each theme's metadata file names its upstream sources, e.g.
SAMHSA Treatment Locator and OTP Directory, HRSA, ACS, CDC.
"""


# ============================================================================= main
def main(argv):
    which = [a.lower() for a in argv] or ['arcos', 'ahrf', 'oeps']
    bad = set(which) - {'arcos', 'ahrf', 'oeps'}
    if bad:
        sys.exit(f'unknown source(s): {sorted(bad)}; choose from arcos, ahrf, oeps')
    if 'arcos' in which:
        pull_arcos()
    if 'ahrf' in which:
        pull_ahrf()
    if 'oeps' in which:
        pull_oeps()


if __name__ == '__main__':
    main(sys.argv[1:])
