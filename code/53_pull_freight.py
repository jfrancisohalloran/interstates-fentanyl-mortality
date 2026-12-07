"""Pull time-varying freight and mail measures: BTS T-100 international air segments, the FHWA
FAF5 highway network and truck assignments, and FHWA HPMS Interstate traffic.

  1. data/raw/bts_t100/  T-100 International Segment (All Carriers), monthly, 2010-2024, from the
     TranStats download form (plain HTTP POST, no login), the BTS Master Coordinate airport table
     and lookups; tidy t100_us_airport_month.csv and us_airport_coords.csv.
  2. data/raw/faf5/      FAF5 model highway network and highway assignment results (2017 base year,
     2022 baseline scenario) from ops.fhwa.dot.gov, kept zipped, with documentation.
  3. data/raw/hpms/      HPMS Interstate (F_SYSTEM = 1) AADT and single-unit / combination truck
     AADT for 2018, 2019, 2022 and 2024 from the geo.dot.gov ArcGIS REST services, summed server
     side into homogeneous sections that carry county codes; tidy section and county-year files.

Re-runnable: files already on disk are not requested again; tidy files, README.md and
MANIFEST.sha256 are rebuilt from raw/ on every run. Downloads are only parsed as data
(csv/json/zip headers), never executed.

Usage (repo root):  python -I code/53_pull_freight.py [--only t100,faf5,hpms] [RAW_DIR]
"""
import argparse, csv, datetime as dt, hashlib, html, io, json, re, time, zipfile
from pathlib import Path
from urllib.parse import urljoin

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = 'code/53_pull_freight.py'
UA = 'Mozilla/5.0 (compatible; county-research academic data pull; python-requests)'
SES = requests.Session()
SES.headers['User-Agent'] = UA
PAUSE = 1.0  # seconds before every request
STATES = dict(zip(
    '01 02 04 05 06 08 09 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 '
    '34 35 36 37 38 39 40 41 42 44 45 46 47 48 49 50 51 53 54 55 56 72'.split(),
    'AL AK AZ AR CA CO CT DE DC FL GA HI ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH '
    'NJ NM NY NC ND OH OK OR PA RI SC SD TN TX UT VT VA WA WV WI WY PR'.split()))
FIPS = {v: k for k, v in STATES.items()}


# ---------------------------------------------------------------- helpers

def utc_now():
    return dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def http(method, url, tries=5, timeout=300, **kw):
    """One request after a polite pause; retries connection errors, timeouts and 429/5xx."""
    err = None
    for k in range(tries):
        time.sleep(PAUSE if k == 0 else 15 * 2 ** (k - 1))
        try:
            r = SES.request(method, url, timeout=timeout, **kw)
        except (requests.ConnectionError, requests.Timeout) as e:
            err = e
            print(f'    {type(e).__name__}; retrying')
            continue
        if r.status_code in (429, 500, 502, 503, 504):
            err = requests.HTTPError(f'HTTP {r.status_code} from {url}')
            r.close()
            print(f'    HTTP {r.status_code}; retrying')
            continue
        r.raise_for_status()
        return r
    raise err


class Folder:
    """An output folder under data/raw and its pull log (one row per file downloaded)."""
    COLS = ['file', 'url', 'method', 'params', 'bytes', 'retrieved_utc']

    def __init__(self, path):
        self.dir = Path(path)
        self.dir.mkdir(parents=True, exist_ok=True)
        self.logf = self.dir / 'pull_log.csv'

    def __truediv__(self, rel):
        return self.dir / rel

    def log(self, rel, url, method, params, nbytes):
        row = pd.DataFrame([[rel, url, method, params, nbytes, utc_now()]], columns=self.COLS)
        row.to_csv(self.logf, mode='a', header=not self.logf.exists(), index=False)

    def logged(self):
        return pd.read_csv(self.logf) if self.logf.exists() else pd.DataFrame(columns=self.COLS)

    def pulled(self):
        d = self.logged().retrieved_utc.astype(str).str[:10]
        return 'n/a' if d.empty else d.min() if d.min() == d.max() else f'{d.min()} to {d.max()}'


def fetch(F, rel, url, method='GET', data=None, params='', check=None, tries=3):
    """Download url to F/rel unless that file exists. data may be a callable that builds a fresh
    POST body; check(path, content_type) raises if the payload is not what was asked for."""
    path = F / rel
    if path.exists():
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.part')
    for k in range(tries):
        try:
            body = data() if callable(data) else data
            with http(method, url, data=body, stream=True, timeout=900) as r:
                n = 0
                with open(tmp, 'wb') as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
                        n += len(chunk)
                want = r.headers.get('Content-Length')
                if want and not r.headers.get('Content-Encoding') and int(want) != n:
                    raise IOError(f'received {n} of {want} bytes')
                if check:
                    check(tmp, r.headers.get('Content-Type', ''))
            break
        except (requests.RequestException, IOError, ValueError, zipfile.BadZipFile) as e:
            tmp.unlink(missing_ok=True)
            resp = getattr(e, 'response', None)
            if k == tries - 1 or (resp is not None and 400 <= resp.status_code < 500):
                raise
            print(f'    {rel}: {e}; retrying')
            time.sleep(30)
    tmp.replace(path)
    F.log(rel, url, method, params, n)
    print(f'  {rel}: {n / 1e6:.1f} MB')
    return True


def is_zip(path, ctype):
    if not zipfile.is_zipfile(path):
        raise ValueError(f'not a zip file (Content-Type {ctype})')


def is_pdf(path, ctype):
    with open(path, 'rb') as fh:
        if fh.read(5) != b'%PDF-':
            raise ValueError(f'not a PDF (Content-Type {ctype})')


def is_html(path, ctype):
    if 'html' not in ctype.lower():
        raise ValueError(f'not HTML (Content-Type {ctype})')


def is_json(path, ctype):
    d = json.loads(Path(path).read_text(encoding='utf-8'))
    if 'error' in d:
        raise ValueError(f'service error {d["error"]}')


def starts_with(prefix):
    def check(path, ctype):
        with open(path, 'rb') as fh:
            if not fh.read(len(prefix) + 3).lstrip(b'\xef\xbb\xbf').startswith(prefix):
                raise ValueError(f'unexpected content (Content-Type {ctype})')
    return check


def read_zip_csv(path, **kw):
    """The (first) CSV inside a zip, read in memory."""
    with zipfile.ZipFile(path) as z:
        raw = z.read(next(n for n in z.namelist() if n.lower().endswith('.csv')))
    try:
        return pd.read_csv(io.BytesIO(raw), encoding='utf-8', low_memory=False, **kw)
    except UnicodeDecodeError:
        return pd.read_csv(io.BytesIO(raw), encoding='cp1252', low_memory=False, **kw)


def zip_csv_check(cols, year=None):
    def check(path, ctype):
        is_zip(path, ctype)
        df = read_zip_csv(path)
        miss = sorted(set(cols) - set(df.columns))
        if miss or df.empty:
            raise ValueError(f'columns missing {miss} or no rows')
        if year is not None and set(df['YEAR'].unique()) != {year}:
            raise ValueError(f'YEAR is not {year}')
    return check


def manifest(F):
    lines = []
    for p in sorted(p for p in F.dir.rglob('*') if p.is_file() and p.name != 'MANIFEST.sha256'
                    and not p.name.endswith('.part')):
        h = hashlib.sha256()
        with open(p, 'rb') as fh:
            for chunk in iter(lambda: fh.read(1 << 22), b''):
                h.update(chunk)
        lines.append(f'{h.hexdigest()}  {p.relative_to(F.dir).as_posix()}')
    (F / 'MANIFEST.sha256').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')


def write_csv(df, path):
    df.to_csv(path, index=False, lineterminator='\n')


def write_text(path, text):
    Path(path).write_text(text, encoding='utf-8', newline='\n')


def md_table(df):
    cols = [str(c) for c in df.columns]
    out = ['| ' + ' | '.join(cols) + ' |', '|' + '|'.join('---' for _ in cols) + '|']
    for row in df.itertuples(index=False):
        out.append('| ' + ' | '.join('' if pd.isna(v) else str(v) for v in row) + ' |')
    return '\n'.join(out)


def mb(nbytes):
    return f'{nbytes / 1e6:,.1f} MB' if nbytes < 1e9 else f'{nbytes / 1e9:,.2f} GB'


def folder_bytes(F):
    return sum(p.stat().st_size for p in F.dir.rglob('*') if p.is_file())


def as_int(s):
    """Integral float column -> nullable Int64 (left as float if any value has a fraction)."""
    s = pd.to_numeric(s, errors='coerce')
    return s.round().astype('Int64') if ((s.dropna() % 1) == 0).all() else s


# ---------------------------------------------------------------- 1. BTS T-100

TS = 'https://www.transtats.bts.gov/'
T100_FORM = TS + 'DL_SelectFields.aspx?gnoyr_VQ=FJE&QO_fu146_anzr=Nv4%20Pn44vr45'
MCORD_FORM = TS + 'DL_SelectFields.aspx?gnoyr_VQ=FLL&QO_fu146_anzr=N8vn6v10%20f722146%20gnoyr5'
T100_YEARS = range(2010, 2025)
T100_FIELDS = ['YEAR', 'MONTH', 'UNIQUE_CARRIER', 'CARRIER', 'CARRIER_GROUP_NEW', 'CLASS',
               'ORIGIN_AIRPORT_ID', 'ORIGIN', 'ORIGIN_CITY_NAME', 'ORIGIN_COUNTRY', 'ORIGIN_WAC',
               'DEST_AIRPORT_ID', 'DEST', 'DEST_CITY_NAME', 'DEST_COUNTRY', 'DEST_WAC',
               'AIRCRAFT_TYPE', 'AIRCRAFT_CONFIG', 'DEPARTURES_PERFORMED', 'PASSENGERS', 'FREIGHT', 'MAIL']
LOOKUPS = {'L_SERVICE_CLASS': 'Y_fReiVPR_PYNff', 'L_AIRCRAFT_CONFIG': 'Y_NVePeNSg_PbaSVT',
           'L_CARRIER_GROUP_NEW': 'Y_PNeeVRe_Tebhc_aRj', 'L_UNIQUE_CARRIERS': 'Y_haVdhR_PNeeVRef',
           'L_WORLD_AREA_CODES': 'Y_jbeYQ_NeRN_PbQRf', 'L_COUNTRY_CODE': 'Y_Pbhagel_PbQR',
           'L_AIRCRAFT_TYPE': 'Y_NVePeNSg_glcR'}
T100_DOCS = {'docs/t100_intl_segment_fields.html': TS + 'Fields.asp?gnoyr_VQ=FJE',
             'docs/t100_database_profile.html': TS + 'DatabaseInfo.asp?QO_VQ=EEE',
             'docs/t100_intl_segment_download_form.html': T100_FORM,
             'docs/master_coordinate_fields.html': TS + 'Fields.asp?gnoyr_VQ=FLL'}
IMF6 = ['JFK', 'EWR', 'ORD', 'MIA', 'LAX', 'SFO']  # airports of the six CBP mail facilities (31_mail_facilities.py)


def transtats_body(form, fields=None, year='All'):
    """POST body for a TranStats download form: the page's ASP.NET state plus our selections."""
    page = http('GET', form, timeout=120).text
    body = {k: html.unescape(v) for k, v in
            re.findall(r'<input type="hidden" name="(__\w+)" id="\1" value="([^"]*)"', page)}
    boxes = [b for b in re.findall(r'<input id="(\w+)" type="checkbox" name="\1"', page)
             if not b.startswith('chk')]
    fields = boxes if fields is None else fields
    missing = sorted(set(fields) - set(boxes))
    if missing or '__VIEWSTATE' not in body:
        raise ValueError(f'unexpected TranStats form (missing {missing or "__VIEWSTATE"})')
    body.update(txtSearch='', cboGeography='All', cboYear=str(year), cboPeriod='All', btnDownload='Download')
    body.update({f: 'on' for f in fields})
    return body


def t100(raw):
    F = Folder(raw / 'bts_t100')
    print('BTS T-100 ->', F.dir)
    for y in T100_YEARS:
        fetch(F, f'raw/T_T100I_SEGMENT_ALL_CARRIER_{y}.zip', T100_FORM, 'POST',
              data=lambda y=y: transtats_body(T100_FORM, T100_FIELDS, y),
              params=json.dumps(dict(cboGeography='All', cboYear=y, cboPeriod='All', btnDownload='Download',
                                     fields=T100_FIELDS)),
              check=zip_csv_check(T100_FIELDS, y))
    fetch(F, 'raw/T_MASTER_CORD.zip', MCORD_FORM, 'POST', data=lambda: transtats_body(MCORD_FORM),
          params=json.dumps(dict(cboGeography='All', cboYear='All', cboPeriod='All', btnDownload='Download',
                                 fields='all')),
          check=zip_csv_check(['AIRPORT_ID', 'AIRPORT', 'LATITUDE', 'LONGITUDE', 'AIRPORT_IS_LATEST']))
    for name, code in LOOKUPS.items():
        fetch(F, f'lookups/{name}.csv', TS + 'Download_Lookup.asp?Y11x72=' + code,
              check=starts_with(b'Code,Description'))
    for rel, url in T100_DOCS.items():
        fetch(F, rel, url, check=is_html)
    s = build_t100(F)
    write_text(F / 'README.md', readme_t100(F, s))
    manifest(F)


def build_t100(F):
    use = ['YEAR', 'MONTH', 'CARRIER_GROUP_NEW', 'CLASS', 'ORIGIN_AIRPORT_ID', 'ORIGIN', 'ORIGIN_CITY_NAME',
           'ORIGIN_COUNTRY', 'DEST_AIRPORT_ID', 'DEST', 'DEST_CITY_NAME', 'DEST_COUNTRY',
           'DEPARTURES_PERFORMED', 'PASSENGERS', 'FREIGHT', 'MAIL']
    t = pd.concat([read_zip_csv(F / f'raw/T_T100I_SEGMENT_ALL_CARRIER_{y}.zip', usecols=use)
                   for y in T100_YEARS], ignore_index=True)
    us_o, us_d = t.ORIGIN_COUNTRY.eq('US'), t.DEST_COUNTRY.eq('US')
    inb, outb = t[us_d & ~us_o], t[us_o & ~us_d]

    def side(df, end, **sums):
        g = df.groupby([f'{end}_AIRPORT_ID', end, 'YEAR', 'MONTH']).agg(**sums)
        g.index.names = ['us_airport_id', 'us_airport', 'year', 'month']
        return g
    a = side(inb, 'DEST', intl_mail_in_lbs=('MAIL', 'sum'), intl_freight_in_lbs=('FREIGHT', 'sum'),
             intl_passengers_in=('PASSENGERS', 'sum'), intl_departures_in=('DEPARTURES_PERFORMED', 'sum'))
    b = side(outb, 'ORIGIN', intl_mail_out_lbs=('MAIL', 'sum'), intl_freight_out_lbs=('FREIGHT', 'sum'))
    m = a.join(b, how='outer').fillna(0).reset_index()
    # state / territory from the T-100 city name ("Boston, MA"), latest name per airport
    city = pd.concat([inb[['YEAR', 'MONTH', 'DEST_AIRPORT_ID', 'DEST_CITY_NAME']].set_axis(['y', 'm', 'id', 'city'], axis=1),
                      outb[['YEAR', 'MONTH', 'ORIGIN_AIRPORT_ID', 'ORIGIN_CITY_NAME']].set_axis(['y', 'm', 'id', 'city'], axis=1)])
    city = city.sort_values(['y', 'm']).groupby('id').city.last()
    m['us_state'] = m.us_airport_id.map(city.str.extract(r',\s*([A-Z]{2})$')[0])
    vals = ['intl_mail_in_lbs', 'intl_freight_in_lbs', 'intl_mail_out_lbs', 'intl_freight_out_lbs',
            'intl_passengers_in', 'intl_departures_in']
    for c in vals:
        m[c] = as_int(m[c])
    m = m[['us_airport', 'us_airport_id', 'us_state', 'year', 'month'] + vals].sort_values(
        ['us_airport', 'year', 'month', 'us_airport_id'])
    write_csv(m, F / 't100_us_airport_month.csv')

    mc = read_zip_csv(F / 'raw/T_MASTER_CORD.zip')
    mc = mc[mc.AIRPORT_IS_LATEST.eq(1) & mc.AIRPORT_COUNTRY_CODE_ISO.eq('US')].copy()
    for c in ['AIRPORT_START_DATE', 'AIRPORT_THRU_DATE']:
        mc[c] = pd.to_datetime(mc[c], format='%m/%d/%Y %I:%M:%S %p', errors='coerce').dt.strftime('%Y-%m-%d')
    co = mc.rename(columns={'AIRPORT_ID': 'airport_id', 'AIRPORT': 'airport', 'DISPLAY_AIRPORT_NAME': 'airport_name',
                            'DISPLAY_AIRPORT_CITY_NAME_FULL': 'city_name', 'AIRPORT_STATE_CODE': 'state_code',
                            'AIRPORT_STATE_FIPS': 'state_fips', 'LATITUDE': 'latitude', 'LONGITUDE': 'longitude',
                            'AIRPORT_START_DATE': 'airport_start_date', 'AIRPORT_THRU_DATE': 'airport_thru_date',
                            'AIRPORT_IS_CLOSED': 'airport_is_closed'})
    co['state_fips'] = as_int(co.state_fips).astype(str).str.zfill(2).replace('<NA>', '')
    co['in_t100_intl'] = co.airport_id.isin(m.us_airport_id).astype(int)
    co = co[['airport_id', 'airport', 'airport_name', 'city_name', 'state_code', 'state_fips', 'latitude',
             'longitude', 'airport_start_date', 'airport_thru_date', 'airport_is_closed', 'in_t100_intl']]
    write_csv(co.sort_values('airport_id'), F / 'us_airport_coords.csv')

    # ---- statistics for the README
    raw_rows = t.groupby('YEAR').size()
    yr = pd.DataFrame({
        'year': list(T100_YEARS),
        'raw rows': raw_rows.reindex(T100_YEARS).values,
        'US airports with inbound records': inb.groupby('YEAR').DEST_AIRPORT_ID.nunique().reindex(T100_YEARS).values,
        'inbound mail (M lb)': (inb.groupby('YEAR').MAIL.sum() / 1e6).round(1).reindex(T100_YEARS).values,
        'inbound freight (M lb)': (inb.groupby('YEAR').FREIGHT.sum() / 1e6).round(0).astype(int).reindex(T100_YEARS).values,
        'inbound passengers (M)': (inb.groupby('YEAR').PASSENGERS.sum() / 1e6).round(1).reindex(T100_YEARS).values,
        'outbound mail (M lb)': (outb.groupby('YEAR').MAIL.sum() / 1e6).round(1).reindex(T100_YEARS).values,
        'inbound mail at the 6 IMF airports': (inb[inb.DEST.isin(IMF6)].groupby('YEAR').MAIL.sum()
                                               / inb.groupby('YEAR').MAIL.sum()).map('{:.0%}'.format).reindex(T100_YEARS).values,
        'foreign-carrier share of inbound freight': (inb[inb.CARRIER_GROUP_NEW.eq(0)].groupby('YEAR').FREIGHT.sum()
                                                     / inb.groupby('YEAR').FREIGHT.sum()).map('{:.0%}'.format).reindex(T100_YEARS).values,
    })
    top = lambda col: (inb.groupby('DEST')[col].sum().sort_values(ascending=False).head(10) / inb[col].sum())
    cls = (inb.groupby('CLASS')[['MAIL', 'FREIGHT']].sum() / inb[['MAIL', 'FREIGHT']].sum()).sort_values('MAIL', ascending=False)
    missing_coords = sorted(set(m.us_airport_id) - set(co.airport_id))
    fs = inb[inb.CARRIER_GROUP_NEW.eq(0)].groupby('YEAR').FREIGHT.sum() / inb.groupby('YEAR').FREIGHT.sum()
    return dict(yr=yr, rows=len(m), airports=m.us_airport_id.nunique(), raw_rows=len(t),
                classes=t.CLASS.value_counts(), fshare_gap=fs.loc[2023:2024].mean() - fs.loc[2017:2019].mean(),
                top_mail=top('MAIL'), top_freight=top('FREIGHT'), cls=cls, coords=len(co),
                coords_t100=int(co.in_t100_intl.sum()), missing_coords=missing_coords,
                no_state=sorted(m.loc[m.us_state.isna(), 'us_airport'].unique()),
                states=sorted(m.us_state.dropna().unique()))


def readme_t100(F, s):
    log = F.logged()
    form = (F / 'docs/t100_intl_segment_download_form.html')
    latest = re.search(r'Latest Available Data:\s*([A-Za-z]+ \d{4})',
                       re.sub(r'<[^>]+>', ' ', form.read_text(encoding='utf-8', errors='replace'))) if form.exists() else None
    zips = sorted((F / 'raw').glob('T_T100I_SEGMENT_ALL_CARRIER_*.zip'))
    topm = ', '.join(f'{k} {v:.0%}' for k, v in s['top_mail'].items())
    topf = ', '.join(f'{k} {v:.0%}' for k, v in s['top_freight'].items())
    cls = ', '.join(f'{k} {r.MAIL:.0%} of mail / {r.FREIGHT:.0%} of freight' for k, r in s['cls'].head(6).iterrows())
    return f"""# BTS T-100 International Segment (All Carriers), 2010-2024

Monthly non-stop segment traffic (passengers, freight and mail) on every international flight
segment with one end at a US airport (states and territories), as reported by US carriers (Form
T-100) and foreign carriers (Form T-100(f)) to the Bureau of Transportation Statistics (BTS).
Pulled with `{SCRIPT}` on {F.pulled()} (UTC); TranStats showed "Latest Available Data:
{latest.group(1) if latest else 'see docs/t100_intl_segment_download_form.html'}". Folder size {mb(folder_bytes(F))}.

## Source and route

- Table: T-100 International Segment (All Carriers), database "Air Carrier Statistics (Form 41
  Traffic) - All Carriers", BTS Office of Airline Information, TranStats.
  Profile: https://www.transtats.bts.gov/DatabaseInfo.asp?QO_VQ=EEE ;
  field list: https://www.transtats.bts.gov/Fields.asp?gnoyr_VQ=FJE (both saved in `docs/`).
- Route (scriptable, no login, no terms to accept): the download form
  {T100_FORM}
  is an ASP.NET page. The script GETs it, then POSTs it back with its hidden `__VIEWSTATE`,
  `__VIEWSTATEGENERATOR` and `__EVENTVALIDATION` values plus `cboGeography=All`,
  `cboYear=<year>`, `cboPeriod=All` (all months), `btnDownload=Download` and `<FIELD>=on` for
  each field below. The reply is a zip holding `T_T100I_SEGMENT_ALL_CARRIER.csv`; one request
  per year, 2010-2024. Not used: https://transtats.bts.gov/PREZIP/ (holds only on-time and
  DB1B files, no T-100) and data.bts.gov, whose T-100 items are summaries (e.g. "AFF - T100
  Segment Summary By Origin Airport", https://data.bts.gov/d/r495-tyji, monthly totals per
  airport) without the segment endpoints, carrier and service class kept here.
- Fields requested: {', '.join(T100_FIELDS)}.
  This table has no ORIGIN_STATE_ABR / DEST_STATE_ABR on the form; the US airport's state is
  the suffix of ORIGIN_CITY_NAME / DEST_CITY_NAME ("Boston, MA"), the WAC (US states and
  territories are WAC 1-93) or AIRPORT_STATE_CODE in the Master Coordinate table.
- Airport coordinates: BTS Aviation Support Tables, Master Coordinate, all fields, all rows,
  same form route at {MCORD_FORM}
  (`cboGeography`, `cboYear`, `cboPeriod` all `All`). Field list in `docs/master_coordinate_fields.html`.
- Code lookups: `https://www.transtats.bts.gov/Download_Lookup.asp?Y11x72=<code>` for
  {', '.join(f'{k} ({v})' for k, v in LOOKUPS.items())}.

## Files

| file | contents |
|---|---|
| `raw/T_T100I_SEGMENT_ALL_CARRIER_<year>.zip` | {len(zips)} zips (2010-2024) as served, {s['raw_rows']:,} segment records in all; one record per carrier x origin x destination x aircraft type x service class x month |
| `raw/T_MASTER_CORD.zip` | Master Coordinate (`T_MASTER_CORD.csv`): every airport ever coded by BTS, one row per airport x attribute period (AIRPORT_SEQ_ID) |
| `lookups/*.csv` | `Code,Description` tables for the coded fields |
| `docs/*.html` | TranStats pages as of the pull: field definitions, database profile, the download form |
| `t100_us_airport_month.csv` | tidy, {s['rows']:,} rows, {s['airports']} US airports (below) |
| `us_airport_coords.csv` | tidy, {s['coords']:,} US airports (below) |
| `pull_log.csv` | one row per downloaded file: URL, method, parameters (ASP.NET form state omitted), bytes, UTC time |
| `MANIFEST.sha256` | SHA-256 of every other file here (`sha256sum -c MANIFEST.sha256`) |

## Raw fields (T_T100I_SEGMENT_ALL_CARRIER.csv)

DEPARTURES_PERFORMED (flights flown), PASSENGERS (non-stop segment passengers), FREIGHT and
MAIL (non-stop segment freight / mail transported, **pounds**), UNIQUE_CARRIER (carrier code,
unique across years), CARRIER (IATA-style code, may be reused), CARRIER_GROUP_NEW (0 = foreign
carrier; see lookups), CLASS (service class: F scheduled passenger/cargo, G scheduled all-cargo,
L non-scheduled civilian passenger/cargo, P non-scheduled civilian all-cargo, others in
`lookups/L_SERVICE_CLASS.csv`), ORIGIN/DEST (airport code), ORIGIN_AIRPORT_ID/DEST_AIRPORT_ID
(BTS airport ID, stable when codes change), *_CITY_NAME, *_COUNTRY (ISO-2; US territories are
"US"), *_WAC (world area code), AIRCRAFT_TYPE, AIRCRAFT_CONFIG (1 passenger, 2 freighter, 3
combi, 4 seaplane), YEAR, MONTH. Definitions as on the TranStats field page (`docs/`).

## t100_us_airport_month.csv

One row per US airport x month with at least one international segment record (either
direction). Built from the raw zips only; sums run over all carriers, service classes and
aircraft. Inbound = segments whose destination is the US airport and whose origin is foreign
(DEST_COUNTRY = US, ORIGIN_COUNTRY != US); outbound = the reverse. No row has both ends in the
US (that traffic is in the domestic tables).

| column | definition |
|---|---|
| us_airport | airport code (T-100 DEST / ORIGIN) |
| us_airport_id | BTS AIRPORT_ID; join key to `us_airport_coords.csv` |
| us_state | state / territory from the T-100 city name, latest month (PR, VI, TT = Pacific trust territories and possessions) |
| year, month | reporting month |
| intl_mail_in_lbs | sum of MAIL, inbound segments (pounds) |
| intl_freight_in_lbs | sum of FREIGHT, inbound segments (pounds) |
| intl_mail_out_lbs | sum of MAIL, outbound segments (pounds) |
| intl_freight_out_lbs | sum of FREIGHT, outbound segments (pounds) |
| intl_passengers_in | sum of PASSENGERS, inbound segments |
| intl_departures_in | sum of DEPARTURES_PERFORMED, inbound segments (international flights arriving) |

A 0 means no traffic of that kind was reported for that airport-month although other
international records exist (e.g. outbound only). Airport-months with no international
segment record at all are absent; nothing is filled in. States/territories present:
{', '.join(s['states'])}.{(' Airports without a state suffix: ' + ', '.join(s['no_state']) + '.') if s['no_state'] else ''}

## us_airport_coords.csv

The Master Coordinate record flagged AIRPORT_IS_LATEST = 1 for every airport whose country is
the US (AIRPORT_COUNTRY_CODE_ISO = US, which includes PR, VI and the Pacific territories): one
row per BTS airport ID. Columns: airport_id, airport (code), airport_name, city_name, state_code,
state_fips (2-digit, blank if none), latitude, longitude (decimal degrees, as published),
airport_start_date / airport_thru_date (validity of that record, ISO dates; thru blank if
current), airport_is_closed (0/1), in_t100_intl (1 if the airport appears in
`t100_us_airport_month.csv`). {s['coords_t100']} of the {s['airports']} T-100 airports are matched;
{('unmatched IDs: ' + ', '.join(map(str, s['missing_coords']))) if s['missing_coords'] else 'none is missing'}.
Coordinates of earlier records (AIRPORT_SEQ_ID) can differ slightly (resurveys, relocations);
they are in the raw zip.

## Coverage and checks (from the raw zips)

{md_table(s['yr'])}

Inbound mail, 2010-2024, top 10 airports (share of all inbound mail): {topm}.
Inbound freight, top 10: {topf}.
Inbound mail and freight by service class: {cls}.

## Caveats

- MAIL is mail tendered by postal administrations (USPS and foreign posts) and carried under
  mail contracts, including postal small packets; parcels shipped by express integrators
  (FedEx, UPS, DHL) or as air cargo are FREIGHT, so a fall in MAIL with rising FREIGHT can
  reflect a shift of small parcels from the post to express or cargo channels rather than a
  change in parcel volume.
- Segment data count goods at the first US landing point of an international flight. A
  freighter Shanghai-Anchorage-Chicago is inbound at ANC only; its Anchorage-Chicago leg is a
  domestic segment (in the T-100 domestic tables, not here). Trans-Pacific freighters stop at
  ANC, which is why it leads inbound freight; much of what lands there (and some of what lands
  at HNL or GUM) continues to other US airports, which this table does not show.
- All carriers: US and foreign carriers each report their own flights, so segments are not
  double counted. Service classes present (records): {', '.join(f'{k} {v:,}' for k, v in s['classes'].items())}.
- International data are released about three months after domestic data and BTS revises
  earlier months; a BTS reference document on the segment product (DB28,
  https://www.bts.gov/sites/bts.dot.gov/files/docs/explore-topics-and-geography/topics/airlines-and-airports/230176/reference-file-db28-segment-data-product.pdf,
  HTTP 403 to scripted clients, not read or saved) is described in search listings as saying
  some records are held back from public release for three years. Treat 2022-2024 as subject
  to revision. The foreign-carrier share of inbound freight in 2023-2024 is
  {abs(s['fshare_gap']) * 100:.1f} points {'below' if s['fshare_gap'] < 0 else 'above'} its 2017-2019 mean
  (a large drop would point to withheld foreign-carrier records). The year zips carry a
  download time stamp, so their SHA-256 changes when re-downloaded even if the data do not.
- Pounds are as reported by carriers (no conversion). Zero-departure rows (scheduled, not flown)
  are kept; they carry no traffic.

## Terms

BTS data are works of the US Government, free of copyright in the US; no registration, login or
acceptance of terms is needed. Cite: Bureau of Transportation Statistics, T-100 International
Segment (All Carriers) and Master Coordinate tables, TranStats, accessed {F.pulled()}.
"""


# ---------------------------------------------------------------- 2. FAF5

FAF = 'https://ops.fhwa.dot.gov/freight/freight_analysis/faf/'
FAF_ZIPS = {
    'raw/FAF5_Model_Highway_Network.zip': FAF + 'faf_highway_assignment_results/FAF5_Model_Highway_Network.zip',
    'raw/FAF5_2017_HighwayAssignmentResults_04_07_2022.zip':
        FAF + 'faf_highway_assignment_results/FAF5_2017_HighwayAssignmentResults_04_07_2022.zip',
    'raw/FAF5_2022_HighwayAssignmentResults_04_07_2022.zip':
        FAF + 'faf_highway_assignment_results/FAF5_2022_HighwayAssignmentResults_04_07_2022.zip'}
FAF_DOCS = {
    'docs/fhwa_faf_page.html': FAF,
    'docs/FAF5_FHWA_Webinar2_Highway_Assignment_October20.pdf': FAF + 'faf5/FAF5_FHWA_Webinar2_Highway_Assignment_October20.pdf',
    'docs/FAF5FHWAWebinarJuly282022final.pdf': FAF + 'faf5/FAF5FHWAWebinarJuly282022final.pdf',
    'docs/fhwahop22037_FAF5_forecasts_report.pdf': 'https://ops.fhwa.dot.gov/publications/fhwahop22037/fhwahop22037.pdf'}
DOC_EXT = ('.pdf', '.doc', '.docx', '.xlsx', '.xls', '.txt', '.htm', '.html', '.md', '.rtf')


def faf5(raw):
    F = Folder(raw / 'faf5')
    print('FAF5 ->', F.dir)
    for rel, url in FAF_DOCS.items():
        fetch(F, rel, url, check=is_pdf if rel.endswith('.pdf') else is_html)
    for rel, url in FAF_ZIPS.items():
        fetch(F, rel, url, check=is_zip)
    contents = faf_contents(F)
    layers = faf_gdb(F, contents)
    write_text(F / 'README.md', readme_faf5(F, contents, layers))
    manifest(F)


def faf_gdb(F, contents):
    """Layers, feature counts, CRS and fields of the network geodatabase, read in place through
    GDAL's /vsizip/ (nothing unpacked). Needs pyogrio; skipped without it."""
    out = F / 'network_layers.csv'
    if out.exists():
        return pd.read_csv(out)
    try:
        import pyogrio
    except ImportError:
        return pd.DataFrame()
    gdbs = sorted({re.sub(r'(\.gdb)/.*$', r'\1', m) for z, m in zip(contents.zip, contents.member)
                   if '.gdb/' in m and z == Path('raw/FAF5_Model_Highway_Network.zip').name})
    rows = []
    for g in gdbs:
        path = '/vsizip/' + (F / 'raw/FAF5_Model_Highway_Network.zip').resolve().as_posix() + '/' + g
        for lyr, geom in pyogrio.list_layers(path):
            info = pyogrio.read_info(path, layer=lyr)
            rows.append(dict(gdb=g, layer=lyr, geometry=geom, features=info['features'], crs=info['crs'],
                             fields=','.join(info['fields'])))
    df = pd.DataFrame(rows)
    write_csv(df, out)
    return df


def faf_contents(F):
    """List every zip member; for CSV tables, the header and row count (streamed from the zip,
    nothing unpacked to disk); copy small documentation members to docs/from_zips/<zip>/."""
    out = F / 'zip_contents.csv'
    if out.exists():
        return pd.read_csv(out)
    rows = []
    for rel in FAF_ZIPS:
        with zipfile.ZipFile(F / rel) as z:
            for i in z.infolist():
                if i.is_dir():
                    continue
                low = i.filename.lower()
                row = dict(zip=Path(rel).name, member=i.filename, bytes=i.file_size,
                           compressed_bytes=i.compress_size, modified='%04d-%02d-%02d' % i.date_time[:3],
                           header='', rows='')
                if low.endswith('.csv') and i.file_size > 0:
                    with z.open(i) as fh:
                        row['header'] = fh.readline().decode('utf-8', 'replace').strip()
                        n, last = 0, b'\n'
                        for chunk in iter(lambda: fh.read(1 << 24), b''):
                            n += chunk.count(b'\n')
                            last = chunk[-1:]
                    row['rows'] = n + (last != b'\n')  # data lines after the header
                if low.endswith(DOC_EXT) and i.file_size < (2e6 if low.endswith('.txt') else 30e6):
                    dest = F / 'docs' / 'from_zips' / Path(rel).stem / Path(i.filename).name
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.write_bytes(z.read(i))
                    row['copied_to'] = dest.relative_to(F.dir).as_posix()
                rows.append(row)
                print(f'  {Path(rel).name}: {i.filename}')
    df = pd.DataFrame(rows)
    write_csv(df, out)
    return df


def readme_faf5(F, c, layers):
    c = c.fillna('')
    zt = c.groupby('zip').agg(members=('member', 'size'), unzipped=('bytes', 'sum')).reset_index()
    zt['zip size'] = [mb((F / 'raw' / z).stat().st_size) for z in zt.zip]
    zt['unzipped'] = zt.unzipped.map(mb)
    zt['url'] = [FAF_ZIPS['raw/' + z] for z in zt.zip]
    tabs = c[c.member.str.lower().str.endswith('.csv')].copy()
    tabs['year'] = tabs.zip.str.extract(r'FAF5_(\d{4})_')[0]
    tabs['file'] = tabs.member.str.split('/').str[-1]
    tabs['links (data rows)'] = tabs.rows.map(lambda v: f'{int(float(v)):,}' if str(v) != '' else '')
    cols = tabs.header.astype(str).map(lambda h: next(csv.reader([h])))
    tabs['columns'] = cols.map(len)
    tabs['first columns'] = cols.map(lambda c: ', '.join(c[:7]))
    tabs = tabs[['year', 'file', 'links (data rows)', 'columns', 'first columns']]
    lay = '' if layers.empty else md_table(layers.assign(
        features=layers.features.map('{:,}'.format), n_fields=layers.fields.str.count(',') + 1)[
        ['gdb', 'layer', 'geometry', 'features', 'crs', 'n_fields']])
    link_fields = '' if layers.empty else ', '.join(layers.loc[layers.layer.eq('FAF5_Links'), 'fields'].iloc[0].split(','))
    docs = sorted(p.relative_to(F.dir).as_posix() for p in (F / 'docs').rglob('*') if p.is_file())
    return f"""# FAF5 highway network and highway assignment results (truck flows by link)

FHWA / BTS Freight Analysis Framework version 5 (FAF5): the model highway network used to assign
FAF truck flows, and the link-level highway assignment results for base year 2017 and for the
2022 baseline scenario. Pulled with `{SCRIPT}` on {F.pulled()} (UTC). Folder size {mb(folder_bytes(F))}.

## Source

FHWA Office of Freight Management and Operations, Freight Analysis Framework page
{FAF} (saved as `docs/fhwa_faf_page.html`), section "FAF Highway Assignment Results -
Download Estimated FAF Flows for Trucks". Plain HTTPS downloads, no login or terms. The same
package is catalogued by BTS (NTAD "Freight Analysis Framework (FAF5) Highway Network
Assignments", ROSA P https://rosap.ntl.bts.gov/view/dot/88267, DOI 10.21949/1402687, listed with
the same 2017, 2022 and 2050 years); bts.gov and rosap.ntl.bts.gov answer scripted clients with
HTTP 403, so the FHWA copies were used.

{md_table(zt[['zip', 'zip size', 'members', 'unzipped', 'url']])}

Not downloaded: the 2050 baseline assignment
({FAF}faf_highway_assignment_results/FAF5_2050_HighwayAssignmentResults_09_17_2022.zip, 748 MB) and
the dashboard data (Accessible_FAF_Dashboard_Data.zip, 848 MB). The FHWA page offers no highway
assignment later than the 2022 baseline. It announces FAF6 (benchmark year 2022,
origin-destination flows) on the BTS website (https://www.bts.gov/faf); that site refuses
scripted access, so it was not checked for a FAF6 network or assignment, and a web search found
none. To check by hand: open https://www.bts.gov/faf in a browser and look for "Highway Network
Assignments" under FAF6.

## What is here

| path | contents |
|---|---|
| `raw/*.zip` | the three zips as served (kept zipped; nothing unpacked) |
| `zip_contents.csv` | every zip member: name, size, compressed size, date; for CSV members the header line and the number of data lines (read from the zip in memory); `copied_to` for documentation copied out |
| `network_layers.csv` | layers of the network geodatabase: feature count, geometry, CRS, field names (read in place through GDAL `/vsizip/`) |
| `docs/` | FAF page snapshot; FAF5 highway network assignment webinar (Oct 20, 2022); FAF5 overview webinar (Jul 28, 2022); FAF5 Forecasts Report (FHWA-HOP-22-037); `docs/from_zips/` the data dictionaries copied out of the zips |
| `pull_log.csv` | one row per downloaded file: URL, bytes, UTC time |
| `MANIFEST.sha256` | SHA-256 of every other file here |

Documentation files: {', '.join(f'`{d}`' for d in docs)}.

## Network (FAF5_Model_Highway_Network.zip)

Esri file geodatabase `Networks/Geodatabase Format/FAF5Network.gdb` plus a TransCAD copy
(`Networks/TransCAD Format/CFNFAFNet.*`) and the data dictionary
(`docs/from_zips/FAF5_Model_Highway_Network/FAF5 Network Data Dictionary.pdf`).

{lay}

Link fields: {link_fields}.
Key ones: `ID` (joins the assignment tables), `LENGTH` (miles), `DIR` (0 two-way, 1 one-way),
`Class` (11 Interstate ... 50 centroid connector), `F_Class` (FHWA functional class, 1 =
Interstate), `Facility_Type` (HPMS coding), `STFIPS`, `CTFIPS` (5-digit county FIPS of the
link, US roads), `Urban_Code`, `FAFZONE`, `NHS`, `NHFN`, `Sign_Rte`, `AB_Lanes`/`BA_Lanes`,
and the 2018 HPMS route ID and milepoints (`HPMS_USA_RouteID`, `HPMS_Begin_Point`,
`HPMS_End_Point`). Interstates and other divided expressways are dual-carriageway one-way
links. The dictionary gives 487,384 links and 348,498 nodes; the geodatabase layers hold the
counts above.

## Assignment results (FAF5_<year>_HighwayAssignmentResults_04_07_2022.zip)

Six CSV tables per year (TransCAD .BIN/.DCB copies alongside), one row per network link that
carries FAF truck flow: Domestic, Import and Export flows (all trucks), and Total flows for
single-unit (SU, FHWA classes 5-7), combination (CU, classes 8-13) and all trucks.

{md_table(tabs)}

Columns (data dictionary in `docs/from_zips/`): `ID` = network link ID; `AB`/`BA`/`TOT`
`Tons_<yy> <type>` = annual thousand tons in the link's AB direction, BA direction and both;
`AB`/`BA`/`TOT` `Trips_<yy> <type>` = average daily truck trips; then the same six measures for
12 commodity groups (Farm Products; Food, Bev and Tobacco; Stone Sand Gravel & Ores; Liquid and
Gases; Chemicals; Logs & Oth Wood Prods; Waste and Scrap; Consumer Manuf; Durable Manuf (low
tech); Durable Manuf (high tech); Motor and Other Veh; Mixed Freight). `<yy>` is 17 or 22 and
`<type>` Dom, Imp, Exp, SU, CU or All. County totals follow from joining `ID` to the link
attributes (`CTFIPS`, `LENGTH`) of `FAF5_Links`; no geometry is needed.

## Notes and caveats

- 2017 is the FAF5 base year. The "2022" tables are the FAF5 2022 **baseline projection** made
  from the 2017 base (files dated 04/07/2022; the webinar lists "projections for 2022 and
  2050"), not observed 2022 flows.
- The flows are model output, not counts (assignment webinar, `docs/`): FAF5 commodity flows
  are disaggregated from 132 FAF zones to 3,497 counties, sub-county areas, ports, airports and
  border crossings; converted to truck trips with payload factors by commodity group, length of
  haul and truck type; and routed with path enumeration and a path-size logit route choice on
  congested travel times and tolls, checked against ATRI truck GPS routes for over 50 city
  pairs. They represent "truck trips carrying FAF commodities" (webinar), not all truck
  traffic, so they are not on the same footing as HPMS truck AADT.
- The FAF5 network is a different link set from the FAF4 network in `data/raw/faf4/` (2012
  flows); link IDs do not carry over.

## Terms

FHWA and BTS products are works of the US Government, free of copyright in the US; the NTAD
metadata for this package states the works are not protected by US copyright. Cite: FHWA and
BTS, Freight Analysis Framework version 5, highway network and highway assignment results,
accessed {F.pulled()}.
"""


# ---------------------------------------------------------------- 3. HPMS

GEO = 'https://geo.dot.gov/server/rest/services/Hosted'
FHWA_HPMS = 'https://www.fhwa.dot.gov/policyinformation/hpms/'
HPMS_YEARS = (2018, 2019, 2022, 2024)
HPMS_DOCS = {'docs/hpms_field_manual_dec2016.pdf': FHWA_HPMS + 'fieldmanual/hpms_field_manual_dec2016.pdf',
             'docs/fhwa_hpms_public_release_page.html': FHWA_HPMS + 'shapefiles.cfm',
             'docs/fhwa_hpms_shapefiles_2011_2017_page.html': FHWA_HPMS + 'shapefiles_2017.cfm'}
PR2018 = dict(zip(
    'Alabama Alaska Arizona Arkansas California Colorado Connecticut Delaware District Florida Georgia '
    'Hawaii Idaho Illinois Indiana Iowa Kansas Kentucky Louisiana Maine Maryland Massachusetts Michigan '
    'Minnesota Mississippi Missouri Montana Nebraska Nevada NewHampshire NewJersey NewMexico NewYork '
    'NorthCarolina NorthDakota Ohio Oklahoma Oregon Pennsylvania RhodeIsland SouthCarolina SouthDakota '
    'Tennessee Texas Utah Vermont Virginia Washington WestVirginia Wisconsin Wyoming PuertoRico'.split(),
    'AL AK AZ AR CA CO CT DE DC FL GA HI ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH NJ NM NY '
    'NC ND OH OK OR PA RI SC SD TN TX UT VT VA WA WV WI WY PR'.split()))
FIELD_CAND = {  # standard name -> field names used by the different service generations
    'data_year': ['year_record', 'year_recor', 'data_year'], 'state': ['stateid', 'state_code', 'state_id'],
    'county': ['county_id', 'county_code'], 'route': ['routeid', 'route_id'],
    'route_number': ['route_number', 'routenumber'], 'urban': ['urban_id', 'urban_code'],
    'facility_type': ['facility_type'], 'through_lanes': ['through_lanes'],
    'aadt': ['aadt'], 'aadt_su': ['aadt_single_unit'], 'aadt_cu': ['aadt_combination'],
    'begin': ['beginpoint', 'begin_point'], 'end': ['endpoint', 'end_point'], 'f_system': ['f_system']}
GROUP = ['data_year', 'state', 'county', 'route', 'route_number', 'urban', 'facility_type', 'through_lanes',
         'aadt', 'aadt_su', 'aadt_cu']
STATS = ['n_records', 'sum_begin', 'sum_end', 'min_begin', 'max_end']


def hpms_services(listing):
    """(year, state) -> Hosted service name, from the saved geo.dot.gov service directory."""
    names = sorted({s['name'].split('/', 1)[1] for s in json.loads(listing.read_text(encoding='utf-8'))['services']
                    if s['type'] == 'FeatureServer'})
    out = {}
    for n in names:
        m = re.fullmatch(r'([A-Za-z]+)_2018_PR', n)
        if m and m.group(1) in PR2018:
            out[(2018, PR2018[m.group(1)])] = n
        m = re.fullmatch(r'HPMS_([A-Z]{2})_GeoIntersections_?2019([rR]?)', n)
        if m and ((2019, m.group(1)) not in out or m.group(2)):  # prefer the revised ("r") service
            out[(2019, m.group(1))] = n
        m = re.fullmatch(r'HPMS_FULL_([A-Z]{2})_(2022|2024)', n, re.I)
        if m:
            out[(int(m.group(2)), m.group(1).upper())] = n
    return out


def hpms_query(url, **q):
    d = http('GET', url + '/query', params=dict(q, f='json'), timeout=300).json()
    if 'error' in d:
        raise RuntimeError(f'{url}: {d["error"]}')
    return d


def hpms_pages(F, url, q, stem):
    """Run a paged statistics query; save each reply as raw/<stem>_p<k>.json; return the paths."""
    pages, off = [], 0
    while True:
        qq = dict(q, resultOffset=off, resultRecordCount=2000)
        d = hpms_query(url, **qq)
        rel = f'raw/{stem}_p{len(pages)}.json'
        (F / rel).parent.mkdir(parents=True, exist_ok=True)
        txt = json.dumps(d, separators=(',', ':'))
        write_text(F / rel, txt)
        F.log(rel, url + '/query', 'GET', json.dumps(dict(qq, f='json')), len(txt.encode()))
        pages.append(rel)
        off += len(d.get('features', []))
        if not d.get('features') or not d.get('exceededTransferLimit'):
            return pages, off


def hpms_service(F, year, st, svc):
    """Interstate mainline sections of one state-year, summed server side by
    (county, route, urban code, facility type, lanes, AADT values). Raw pages + a meta file."""
    meta_rel = f'raw/{year}/{st}_meta.json'
    if (F / meta_rel).exists():
        return json.loads((F / meta_rel).read_text(encoding='utf-8'))
    url = f'{GEO}/{svc}/FeatureServer/0'
    layer = http('GET', url, params={'f': 'json'}, timeout=120).json()
    names = {f['name'].lower(): f['name'] for f in layer['fields']}
    fm = {k: next((names[c] for c in cands if c in names), None) for k, cands in FIELD_CAND.items()}
    if None in fm.values():
        raise RuntimeError(f'{svc}: fields not found {[k for k, v in fm.items() if v is None]}')
    oid = layer.get('objectIdField') or next(f['name'] for f in layer['fields'] if f['type'] == 'esriFieldTypeOID')
    where = f"{fm['f_system']} = 1 AND {fm['facility_type']} IN (1, 2)"
    group = ','.join(fm[k] for k in GROUP)
    stats = json.dumps([dict(statisticType='count', onStatisticField=oid, outStatisticFieldName='n_records'),
                        dict(statisticType='sum', onStatisticField=fm['begin'], outStatisticFieldName='sum_begin'),
                        dict(statisticType='sum', onStatisticField=fm['end'], outStatisticFieldName='sum_end'),
                        dict(statisticType='min', onStatisticField=fm['begin'], outStatisticFieldName='min_begin'),
                        dict(statisticType='max', onStatisticField=fm['end'], outStatisticFieldName='max_end')])
    pages, off = hpms_pages(F, url, dict(where=where, outStatistics=stats, groupByFieldsForStatistics=group,
                                         orderByFields=group), f'{year}/{st}_sections')
    n_count = hpms_query(url, where=where, returnCountOnly='true')['count']
    dup = hpms_query(url, where=where, groupByFieldsForStatistics=f"{fm['route']},{fm['begin']},{fm['end']}",
                     outStatistics=json.dumps([dict(statisticType='count', onStatisticField=oid,
                                                    outStatisticFieldName='n')]),
                     having=f'COUNT({oid}) > 1', resultRecordCount=2000)
    meta = dict(year=year, state=st, service=svc, layer_url=url, layer_name=layer.get('name'), fields=fm,
                object_id=oid, where=where, group_by=group, pages=pages, n_records_count=n_count,
                duplicate_interval_groups=len(dup.get('features', [])),
                duplicate_check_truncated=bool(dup.get('exceededTransferLimit')),
                layer_fields=[[f['name'], f['type']] for f in layer['fields']], retrieved_utc=utc_now())
    write_text(F / meta_rel, json.dumps(meta, indent=1))
    F.log(meta_rel, url, 'GET', 'layer metadata; returnCountOnly; duplicate-interval check (see file)',
          (F / meta_rel).stat().st_size)
    print(f'  {year} {st}: {off} sections, {n_count} records, {meta["duplicate_interval_groups"]} duplicate intervals')
    return meta


def hpms_intervals(F, meta):
    """For a service with duplicated records: one row per distinct record (all group fields plus
    begin and end point, with the number of identical copies), so that each copy counts once."""
    year, st = meta['year'], meta['state']
    done = F / f'raw/{year}/{st}_intervals_meta.json'
    if done.exists():
        return
    fm = meta['fields']
    group = meta['group_by'] + f",{fm['begin']},{fm['end']}"
    stats = json.dumps([dict(statisticType='count', onStatisticField=meta['object_id'], outStatisticFieldName='copies')])
    pages, n = hpms_pages(F, meta['layer_url'], dict(where=meta['where'], outStatistics=stats,
                                                     groupByFieldsForStatistics=group, orderByFields=group),
                          f'{year}/{st}_intervals')
    write_text(done, json.dumps(dict(year=year, state=st, service=meta['service'], where=meta['where'],
                                     group_by=group, pages=pages, rows=n, retrieved_utc=utc_now()), indent=1))
    F.log(done.relative_to(F.dir).as_posix(), meta['layer_url'], 'GET', 'index of the interval pages',
          done.stat().st_size)
    print(f'  {year} {st}: {n} distinct records (duplicates present)')


def bulk_sizes(F):
    """Sizes (HTTP HEAD) of the FHWA bulk HPMS state shapefile zips for 2011-2017 (not downloaded)."""
    out = F / 'docs/fhwa_hpms_bulk_shapefile_sizes.csv'
    if out.exists():
        return pd.read_csv(out)
    page = (F / 'docs/fhwa_hpms_shapefiles_2011_2017_page.html').read_text(encoding='utf-8', errors='replace')
    rows = []
    for link in sorted(set(re.findall(r'href=["\']([^"\']+\.zip)["\']', page, re.I))):
        url = urljoin(FHWA_HPMS + 'shapefiles_2017.cfm', link)
        y = re.search(r'(20\d\d)\.zip$', link)
        try:
            r = http('HEAD', url, timeout=60, allow_redirects=True)
            size, mod = int(r.headers.get('Content-Length', -1)), r.headers.get('Last-Modified', '')
        except requests.RequestException as e:
            size, mod = None, f'error: {e}'
        rows.append(dict(year=int(y.group(1)) if y else None, file=link.split('/')[-1], url=url, bytes=size,
                         last_modified=mod))
    df = pd.DataFrame(rows)
    df['year'] = df.year.astype('Int64')
    write_csv(df, out)
    F.log(out.relative_to(F.dir).as_posix(), FHWA_HPMS + 'shapefiles_2017.cfm', 'HEAD',
          f'HEAD of {len(df)} zip links on the page', out.stat().st_size)
    return df


def hpms(raw):
    F = Folder(raw / 'hpms')
    print('HPMS ->', F.dir)
    for rel, url in HPMS_DOCS.items():
        fetch(F, rel, url, check=is_pdf if rel.endswith('.pdf') else is_html)
    fetch(F, 'raw/geo_dot_gov_hosted_services.json', GEO + '?f=json', check=is_json)
    services = hpms_services(F / 'raw/geo_dot_gov_hosted_services.json')
    for (year, st), svc in sorted(services.items()):
        if year in HPMS_YEARS:
            meta = hpms_service(F, year, st, svc)
            if meta['duplicate_interval_groups'] > 0:
                hpms_intervals(F, meta)
    bulk = bulk_sizes(F)
    s = build_hpms(F)
    write_text(F / 'README.md', readme_hpms(F, s, bulk))
    manifest(F)


def page_rows(F, pages):
    for rel in pages:
        for f in json.loads((F / rel).read_text(encoding='utf-8')).get('features', []):
            yield {k.lower(): v for k, v in f['attributes'].items()}


def build_hpms(F):
    """Sections from the server-side sums, or, where a service has duplicated records, from its
    distinct records summed here the same way."""
    rows, metas = [], []
    for mp in sorted((F / 'raw').glob('*/*_meta.json')):
        if mp.name.endswith('_intervals_meta.json'):
            continue
        meta = json.loads(mp.read_text(encoding='utf-8'))
        if meta['year'] not in HPMS_YEARS:
            continue
        fm = {('data_year' if k == 'year' else k): v.lower() for k, v in meta['fields'].items()}
        base = dict(year=meta['year'], service=meta['service'], st=meta['state'])
        qa = dict(year=meta['year'], state=meta['state'], service=meta['service'], source='server-side sums',
                  n_records_count=meta['n_records_count'], duplicates_dropped=0, conflicting_intervals=None,
                  overlapping_intervals=None, duplicate_interval_groups=meta['duplicate_interval_groups']
                  if not meta['duplicate_check_truncated'] else f">={meta['duplicate_interval_groups']}")
        ivm = mp.with_name(f"{meta['state']}_intervals_meta.json")
        if ivm.exists():
            iv = pd.DataFrame([dict({k: a.get(fm[k]) for k in GROUP + ['begin', 'end']}, copies=a.get('copies'))
                               for a in page_rows(F, json.loads(ivm.read_text(encoding='utf-8'))['pages'])])
            key = ['route', 'begin', 'end']
            u = iv.drop_duplicates(key).sort_values(key)
            nxt = u.groupby('route').begin.shift(-1)
            sums = iv.groupby(GROUP, dropna=False).agg(
                n_records=('copies', 'size'), sum_begin=('begin', 'sum'), sum_end=('end', 'sum'),
                min_begin=('begin', 'min'), max_end=('end', 'max')).reset_index()
            rows += [dict(base, **r) for r in sums.to_dict('records')]
            qa.update(source='distinct records', n_records_in_sections=len(iv),
                      duplicates_dropped=int((iv.copies - 1).sum()),
                      conflicting_intervals=int(iv.duplicated(key, keep=False).sum()),
                      overlapping_intervals=int((nxt < u.end - 1e-9).sum()))
        else:
            n = 0
            for a in page_rows(F, meta['pages']):
                rows.append(dict(base, **{k: a.get(fm[k]) for k in GROUP}, **{k: a.get(k) for k in STATS}))
                n += a.get('n_records') or 0
            qa['n_records_in_sections'] = n
        metas.append(qa)
    d = pd.DataFrame(rows)
    sec = pd.DataFrame({'year': d.year})
    sec['data_year'] = as_int(d.data_year)
    sec['state_fips'] = as_int(d.state).astype(str).str.zfill(2)
    cty = as_int(d.county)
    sec['county_fips'] = (sec.state_fips + cty.astype(str).str.zfill(3)).where(cty.notna() & (cty > 0))
    sec['route_id'] = d.route.astype('string')
    sec['route_number'] = as_int(d.route_number)
    sec['urban_code'] = as_int(d.urban)
    sec['facility_type'] = as_int(d.facility_type)
    sec['through_lanes'] = as_int(d.through_lanes)
    sec['aadt'] = as_int(d.aadt)
    sec['aadt_single_unit'] = as_int(d.aadt_su)
    sec['aadt_combination'] = as_int(d.aadt_cu)
    sec['length_mi'] = (d.sum_end - d.sum_begin).round(5)
    sec['begin_mi'] = d.min_begin.round(5)
    sec['end_mi'] = d.max_end.round(5)
    sec['contiguous'] = ((d.max_end - d.min_begin) - (d.sum_end - d.sum_begin)).abs().lt(0.001).astype(int)
    sec['n_records'] = d.n_records.astype(int)
    sec['service'] = d.service
    sec['st'] = d.st
    other = sec.state_fips != sec.st.map(FIPS)  # records of another state inside a state's service
    dropped = sec[other].groupby(['year', 'st', 'state_fips']).length_mi.sum().round(1).reset_index()
    sec = sec[~other].sort_values(['year', 'state_fips', 'county_fips', 'route_id', 'begin_mi'], na_position='last')
    write_csv(sec.drop(columns='st'), F / 'hpms_interstate_sections.csv')

    x = sec.assign(
        oneway_mi=sec.length_mi.where(sec.facility_type.eq(1), 0),
        mi_aadt=sec.length_mi.where(sec.aadt.notna(), 0),
        mi_su=sec.length_mi.where(sec.aadt_single_unit.notna(), 0),
        mi_cu=sec.length_mi.where(sec.aadt_combination.notna(), 0),
        vmt_daily=sec.aadt.astype(float) * sec.length_mi,
        vmt_su_daily=sec.aadt_single_unit.astype(float) * sec.length_mi,
        vmt_cu_daily=sec.aadt_combination.astype(float) * sec.length_mi)
    val = ['length_mi', 'oneway_mi', 'mi_aadt', 'mi_su', 'mi_cu', 'vmt_daily', 'vmt_su_daily', 'vmt_cu_daily']
    cy = x[x.county_fips.notna()].groupby(['county_fips', 'year', 'state_fips'])[val].sum(min_count=1).reset_index()
    cy = cy.rename(columns={'length_mi': 'interstate_mi'})
    for c in ['interstate_mi', 'oneway_mi', 'mi_aadt', 'mi_su', 'mi_cu']:
        cy[c] = cy[c].round(4)
    for c in ['vmt_daily', 'vmt_su_daily', 'vmt_cu_daily']:
        cy[c] = cy[c].round(1)
    write_csv(cy.sort_values(['county_fips', 'year']), F / 'hpms_interstate_county_year.csv')

    st = x.groupby(['year', 'state_fips', 'st'])[val].sum(min_count=1)
    st['sections'] = x.groupby(['year', 'state_fips', 'st']).size()
    st['mi_no_county'] = x[x.county_fips.isna()].groupby(['year', 'state_fips', 'st']).length_mi.sum()
    st = st.reset_index().rename(columns={'st': 'state', 'length_mi': 'interstate_mi'})
    st['mi_no_county'] = st.mi_no_county.fillna(0)
    st['mi_ratio_to_state_median'] = st.interstate_mi / st.groupby('state').interstate_mi.transform('median')
    st = st.merge(pd.DataFrame(metas), on=['year', 'state'], how='left')
    for c in ['interstate_mi', 'oneway_mi', 'mi_aadt', 'mi_su', 'mi_cu', 'mi_no_county']:
        st[c] = st[c].round(2)
    for c in ['vmt_daily', 'vmt_su_daily', 'vmt_cu_daily']:
        st[c] = st[c].round(0)
    st['mi_ratio_to_state_median'] = st.mi_ratio_to_state_median.round(3)
    st = st[['year', 'state', 'state_fips', 'service', 'source', 'sections', 'n_records_in_sections',
             'duplicates_dropped', 'n_records_count', 'duplicate_interval_groups', 'conflicting_intervals',
             'overlapping_intervals', 'interstate_mi', 'oneway_mi', 'mi_no_county', 'mi_aadt', 'mi_su', 'mi_cu',
             'vmt_daily', 'vmt_su_daily', 'vmt_cu_daily', 'mi_ratio_to_state_median']]
    write_csv(st.sort_values(['year', 'state']), F / 'hpms_interstate_state_year_qa.csv')
    return dict(sec=sec, cy=cy, st=st, dropped=dropped)


def readme_hpms(F, s, bulk):
    sec, cy, st = s['sec'], s['cy'], s['st']
    have = {y: sorted(st[st.year == y].state) for y in HPMS_YEARS}
    allst = sorted(FIPS)
    cov = pd.DataFrame([{
        'year': y, 'jurisdictions': len(have[y]), 'missing': ', '.join(sorted(set(allst) - set(have[y]))) or '-',
        'service pattern': {2018: '`<State>_2018_PR`', 2019: '`HPMS_<ST>_GeoIntersections_2019[r]`',
                            2022: '`HPMS_FULL_<ST>_2022`', 2024: '`HPMS_FULL_<ST>_2024`'}[y],
        'sections': f"{int((sec.year == y).sum()):,}",
        'mainline mi': f"{st[st.year == y].interstate_mi.sum():,.0f}",
        'mi w/ AADT': f"{st[st.year == y].mi_aadt.sum() / st[st.year == y].interstate_mi.sum():.1%}",
        'mi w/ CU AADT': f"{st[st.year == y].mi_cu.sum() / st[st.year == y].interstate_mi.sum():.1%}",
        'VMT/day (M)': f"{st[st.year == y].vmt_daily.sum() / 1e6:,.0f}",
        'CU truck VMT/day (M)': f"{st[st.year == y].vmt_cu_daily.sum() / 1e6:,.0f}",
        'SU truck VMT/day (M)': f"{st[st.year == y].vmt_su_daily.sum() / 1e6:,.0f}",
        'counties': f"{cy[cy.year == y].county_fips.nunique():,}"} for y in HPMS_YEARS])
    flag = st[(st.mi_ratio_to_state_median - 1).abs() > 0.1][['year', 'state', 'interstate_mi', 'mi_ratio_to_state_median']]
    dups = st[st.source.eq('distinct records')]
    cnt = st[st.n_records_in_sections + st.duplicates_dropped != st.n_records_count][
        ['year', 'state', 'n_records_in_sections', 'duplicates_dropped', 'n_records_count']]
    bad_iv = st[(st.conflicting_intervals > 0) | (st.overlapping_intervals > 0)]
    nocty = st[st.mi_no_county > 0][['year', 'state', 'mi_no_county']]
    b = bulk.dropna(subset=['year']).groupby('year').agg(state_zips=('file', 'size'), total_bytes=('bytes', 'sum')).reset_index()
    b['total'] = b.total_bytes.map(mb)
    b['year'] = b.year.astype(int)
    b = b.drop(columns='total_bytes')
    ct_regions = cy.county_fips.str.match(r'091[1-9]0$').any()
    full = {}
    for s_ in json.loads((F / 'raw/geo_dot_gov_hosted_services.json').read_text(encoding='utf-8'))['services']:
        m = re.fullmatch(r'Hosted/HPMS_FULL_([A-Z]{2})\d?_(\d{4})', s_['name'], re.I)
        if m and s_['type'] == 'FeatureServer':
            full.setdefault(int(m.group(2)), set()).add(m.group(1).upper())
    full_txt = ', '.join(f'{y}: {len(v)}' for y, v in sorted(full.items()))

    def codes(stf):
        return '; '.join(f"{y}: {', '.join(sorted(set(cy[(cy.year == y) & (cy.state_fips == stf)].county_fips))) or 'none'}"
                         for y in HPMS_YEARS)
    gaps = []  # routes short of their median length in state-years with < 90% of the usual miles
    for r in st[st.mi_ratio_to_state_median < 0.9].itertuples():
        x = sec[sec.state_fips == r.state_fips].pivot_table(index='route_number', columns='year', values='length_mi',
                                                            aggfunc='sum').fillna(0)
        short = (x.median(axis=1) - x[r.year]).loc[lambda v: v > 5]
        gaps.append(f"{r.year} {r.state} (" + ', '.join(f'I-{int(k)} {v:,.0f} mi' for k, v in short.items()) + ')')
    return f"""# HPMS Interstate traffic: AADT and truck AADT, 2018, 2019, 2022, 2024

Highway Performance Monitoring System (HPMS, FHWA Office of Highway Policy Information) sections
on the Interstate System (F_SYSTEM = 1), mainline only, with annual average daily traffic (AADT)
and single-unit (SU) and combination-unit (CU) truck AADT, with state and county FIPS codes.
Pulled with `{SCRIPT}` on {F.pulled()} (UTC). Folder size {mb(folder_bytes(F))}.

## Source and route

FHWA publishes the HPMS public-release data as ArcGIS feature services on
https://geo.dot.gov/server/rest/services/Hosted (no login; the service directory is saved as
`raw/geo_dot_gov_hosted_services.json`). The FHWA page "HPMS Public Release of Geospatial Data
in Shapefile Format" ({FHWA_HPMS}shapefiles.cfm, saved in `docs/`) links the 2018 services and
gives the field definitions; the HPMS Field Manual (Dec 2016) is in `docs/`.

Per state and year the script sends one statistics query to
`{GEO}/<service>/FeatureServer/0/query` with

- `where = f_system = 1 AND facility_type IN (1, 2)` (Interstate; one-way and two-way mainline
  roadway; ramps = 4, non-mainline = 5, non-inventory direction of divided highways = 6 and
  planned/unbuilt = 7 are excluded, so no carriageway is counted twice),
- `groupByFieldsForStatistics` = year, state, county, route ID, route number, urban code, facility
  type, through lanes, AADT, SU AADT, CU AADT (field names differ by service generation; the map
  used is in each `raw/<year>/<ST>_meta.json`),
- `outStatistics` = count of records, sum and min of begin point, sum and max of end point,
- `orderByFields` = the group fields, pages of 2000 (`resultOffset`), `f=json`.

So each output row is the set of HPMS records on one route in one county that share the same
AADT, truck AADT, lanes and urban code; its length is exactly sum(end) - sum(begin) when records
do not overlap. Splits caused by other attributes (pavement, speed, etc.) are merged. Two more
queries per service record the plain record count (`returnCountOnly`) and the number of exact
duplicate intervals (same route, begin and end; `groupByFieldsForStatistics` = route, begin,
end with `having = COUNT(objectid) > 1`). Some services store every record two or more times
(identical attributes, different object IDs). For those the script instead pulls one row per
distinct record (the same grouping plus begin and end point, with the number of copies), keeps
each record once, and sums the sections locally in the same way; it also checks that no two
distinct records share an interval with different values and that no intervals overlap.

{md_table(cov)}

Years: at most four were taken. Section-level HPMS with AADT and county codes is on this server
only from 2018: the 2018 public release `<State>_2018_PR` ({len(have[2018])} services; none for
Alaska), the 2019 `HPMS_<ST>_GeoIntersections_2019` services, and `HPMS_FULL_<ST>_<year>`
services (states per year in the saved directory: {full_txt}). 2020 was not used: it lacks LA, SD
and TX, and a probe of Nebraska 2020 found its Interstate mainline repeated (1,450 mi against
483 mi in the other years). 2021 has 13 states; 2023 and 2025 were left out to keep four
spread-out years within the 2010-2024 study period.

Earlier years (2011-2017, e.g. 2012 and 2015) exist only as bulk statewide shapefile zips (all
roads and attributes) listed on {FHWA_HPMS}shapefiles_2017.cfm (saved in `docs/`). They were not
downloaded; sizes from HTTP HEAD (per-file list in `docs/fhwa_hpms_bulk_shapefile_sizes.csv`):

{md_table(b)}

## Files

| file | contents |
|---|---|
| `raw/<year>/<ST>_sections_p<k>.json` | statistics query replies as received (one per page) |
| `raw/<year>/<ST>_meta.json` | service, layer URL and fields, field-name map, where clause, group fields, record count, duplicate check, UTC time |
| `raw/<year>/<ST>_intervals_p<k>.json`, `<ST>_intervals_meta.json` | only for services with duplicated records: distinct records with their copy counts, and the page index |
| `raw/geo_dot_gov_hosted_services.json` | geo.dot.gov Hosted service directory at the pull |
| `hpms_interstate_sections.csv` | tidy, {len(sec):,} rows: one homogeneous section group per row (below) |
| `hpms_interstate_county_year.csv` | tidy, {len(cy):,} rows: county x year sums (below) |
| `hpms_interstate_state_year_qa.csv` | state x year totals and checks |
| `docs/` | HPMS Field Manual (Dec 2016); FHWA public-release pages; bulk shapefile sizes |
| `pull_log.csv` | one row per request saved: URL, full query, bytes, UTC time |
| `MANIFEST.sha256` | SHA-256 of every other file here |

## hpms_interstate_sections.csv

| column | definition |
|---|---|
| year | HPMS data year of the service (2018, 2019, 2022, 2024) |
| data_year | YEAR_RECORD in the data (equals year) |
| state_fips | 2-digit state FIPS (from the data) |
| county_fips | 5-digit county FIPS = state + HPMS COUNTY_CODE; blank if the code is missing or 0 |
| route_id | HPMS ROUTE_ID (state linear-referencing route) |
| route_number | signed route number (e.g. 80 for I-80) |
| urban_code | Census urban area code (99999 rural, 99998 small urban) |
| facility_type | 1 one-way roadway (each direction inventoried; AADT is directional), 2 two-way roadway (AADT both directions) |
| through_lanes | through lanes (both directions for facility type 2) |
| aadt | annual average daily traffic, vehicles/day |
| aadt_single_unit | single-unit truck and bus AADT (FHWA classes 4-7), vehicles/day |
| aadt_combination | combination truck AADT (FHWA classes 8-13), vehicles/day |
| length_mi | miles in the group (sum of record lengths) |
| begin_mi, end_mi | lowest begin point and highest end point of the group on route_id (milepoints) |
| contiguous | 1 if end_mi - begin_mi equals length_mi (one unbroken stretch) |
| n_records | HPMS records merged into the row (distinct records where a service duplicates them) |
| service | geo.dot.gov service queried |

Blank AADT / truck AADT = not reported (nothing imputed). Values are as published; {int((sec.aadt.dropna() % 1 != 0).sum())}
AADT value(s) are not whole numbers, so that column is written with decimals.

## hpms_interstate_county_year.csv

Sums over the sections of each county and year (sections without a county code are left out;
their miles are in the QA file). interstate_mi = mainline miles (both directions counted
separately where a state inventories them as one-way roadways); oneway_mi = the part with
facility type 1; mi_aadt, mi_su, mi_cu = miles with AADT, SU AADT, CU AADT reported;
vmt_daily = sum of AADT x miles (vehicle-miles per average day), vmt_su_daily and vmt_cu_daily
the same for SU and CU trucks, each over the miles where that count is reported (blank if none).
Annual VMT = 365 x daily. Truck shares should be computed on miles where both are present.

## hpms_interstate_state_year_qa.csv

One row per state x year: service; source (`server-side sums`, or `distinct records` where the
service duplicates records); sections; n_records_in_sections (records merged into sections,
distinct records for the second source); duplicates_dropped (extra copies not counted);
n_records_count (plain mainline record count from the server); duplicate_interval_groups
(intervals stored more than once, ">=2000" if the check hit its page limit);
conflicting_intervals / overlapping_intervals (distinct records sharing an interval with
different values / overlapping on a route; checked only for `distinct records`); the mileage
and VMT sums as in the county file over all sections (mi_no_county = miles without a county
code); mi_ratio_to_state_median = mainline miles over the state's median across the four years.

## Checks

- Record counts: records in sections plus duplicate copies dropped equal the plain count for
  every state-year{(', except:' + chr(10) + chr(10) + md_table(cnt) + chr(10)) if len(cnt) else ' (all match)'}.
- Services storing records more than once (built from distinct records; copies dropped):
  {(', '.join(f"{r.year} {r.state} ({r.duplicates_dropped:,} of {r.n_records_count:,} records)" for r in dups.itertuples())) if len(dups) else 'none'}.
  Distinct records sharing an interval with different values, or overlapping intervals, in
  those services: {(', '.join(f"{r.year} {r.state} ({r.conflicting_intervals} / {r.overlapping_intervals})" for r in bad_iv.itertuples())) if len(bad_iv) else 'none'}.
- Mainline miles more than 10% away from the state's median over the four years:
  {(', '.join(f"{r.year} {r.state} ({r.interstate_mi:,.0f} mi, ratio {r.mi_ratio_to_state_median})" for r in flag.itertuples())) if len(flag) else 'none'}.
- Mainline miles without a county code: {(', '.join(f"{r.year} {r.state} {r.mi_no_county:,.2f} mi" for r in nocty.itertuples())) if len(nocty) else 'none'}.
- Records whose state code differs from the service's state are dropped (they repeat the other
  state's own service): {(', '.join(f"{r.year} {r.st} service, {r.length_mi:,.1f} mi coded {STATES.get(r.state_fips, r.state_fips)}" for r in s['dropped'].itertuples())) if len(s['dropped']) else 'none'}.

## Caveats

- AADT on most sections is an estimate: states take short-duration counts on a multi-year
  cycle, factor them to an annual average and grow them in years without a count, with few
  continuous counters; truck AADT rests on fewer vehicle-classification counts still. A
  section's change between two years is often a growth factor, not a measured change.
- County codes follow each state's coding in that data year. Connecticut ({codes('09')}):
  Census geography replaced its 8 counties with 9 planning regions (09110-09190) from 2022;
  {'some years here use the planning regions, so map them before joining to 2015 counties' if ct_regions else 'all four years here still use the old county codes, which match 2015 boundaries'}.
  Alaska ({codes('02')}): Valdez-Cordova (02261) was split into Chugach (02063) and Copper River
  (02066) in 2019; 2018 has no Alaska service.
- FHWA warns that national totals built from these geospatial files can differ from its
  Highway Statistics tables (the official totals) and that coverage of Federal-aid roads may be
  incomplete; geometry accuracy was not evaluated (none is taken here).
- Gaps in the published services are left as they are (no rows, nothing filled): miles short of
  each route's median length over the four years, in state-years with under 90% of the
  state's usual mainline miles: {'; '.join(gaps) or 'none'}. Counties along those stretches
  have missing or partial values in that year.
- Ramps and the non-inventory direction are excluded by design; ramp VMT is not in any total.

## Terms

FHWA data are works of the US Government, free of copyright in the US. Use as published, with
FHWA's disclaimers on the public-release page (not for navigation; the user assumes the risk).
Cite: FHWA, Highway Performance Monitoring System public release data, accessed {F.pulled()}.
"""


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('raw', nargs='?', default=str(ROOT / 'data' / 'raw'), help='data/raw directory')
    ap.add_argument('--only', default='t100,faf5,hpms', help='comma list of t100, faf5, hpms')
    a = ap.parse_args()
    raw = Path(a.raw)
    for name in [n.strip() for n in a.only.split(',') if n.strip()]:
        {'t100': t100, 'faf5': faf5, 'hpms': hpms}[name](raw)


if __name__ == '__main__':
    main()
