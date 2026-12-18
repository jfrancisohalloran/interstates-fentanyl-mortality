"""Public data for test 1 (two eras of supply).

- NFLIS public data (DEA Diversion Control, National Forensic Laboratory Information System): the yearly "<year> Public
  Data.zip", 2012-2022, whose Table 3 counts drug reports by state, year and substance (fentanyl analogues named).
- FCC Form 477 Area Tables (opendata.fcc.gov, Dec 2016-Jun 2021): the population of each county with 0, 1, 2 or 3+
  fixed providers, by technology and speed. Kept: wireline technologies (ADSL, cable, fiber, other copper: tech
  "acfo"), at 10 and 25 Mbps, summed over urban/rural and tribal splits.
- ACS table B28002 (internet subscriptions), Census API: households, those with broadband of any type, and those with
  cable, fiber or DSL; 1-year 2013-2019 and 2021-2024 (counties of 65,000+) and 5-year 2017-2024 (all counties). The key
  is read from ~/.config/api_keys.env at run time and never written out.
The FCC's county connection and tier files block scripted downloads and are saved by hand into data/raw/fcc477/.
Writes data/raw/nflis_public/, data/raw/fcc_area/ and data/raw/acs_b28002/ (git-ignored), each with README.md.
Usage (repo root):  python -I code/113_pull_test1_data.py
"""
import datetime as dt
import hashlib
import json
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
UA = {"User-Agent": "Mozilla/5.0"}
now = lambda: dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def get(url, timeout=300):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout).read()


def readme(folder, title, intro, rows):
    (folder / "README.md").write_text(f"# {title}\n\n{intro}\n\n| file | source | retrieved (UTC) | bytes | sha256 |\n|---|---|---|---|---|\n"
                                      + "\n".join(rows) + "\n", encoding="utf-8")


def row(f, src, b):
    return f"| `{f}` | {src} | {now()} | {len(b)} | {hashlib.sha256(b).hexdigest()} |"


# NFLIS public data
out = RAW / "nflis_public"; out.mkdir(parents=True, exist_ok=True); rows = []
for y in range(2012, 2023):
    url = "https://www.nflis.deadiversion.usdoj.gov/nflisdata/docs/publications/" + urllib.parse.quote(f"{y} Public Data.zip")
    try:
        b = get(url)
    except Exception as e:
        print("NFLIS", y, "not found:", e); continue
    f = f"nflis_{y}_public_data.zip"; (out / f).write_bytes(b); rows.append(row(f, url, b)); print("NFLIS", y, len(b))
readme(out, "NFLIS public data, 2012-2022", "Pulled by `code/113_pull_test1_data.py`. Publisher: "
       "DEA Diversion Control Division, NFLIS. Public domain. Table 3 counts drug reports by state, year and substance; "
       "reports are not cases, and lab participation varies by state and year.", rows)

# FCC Area Tables
AREA = {"2016-12": "xv2f-wqqz", "2017-06": "yikn-7er3", "2017-12": "fnid-qg8r", "2018-06": "cekp-f8tj", "2018-12": "wucg-w9k9",
        "2019-06": "udcw-naqn", "2019-12": "ws2a-amik", "2020-06": "ktav-pdj7", "2020-12": "ymd4-xaiz", "2021-06": "xvwq-qtaj"}
out = RAW / "fcc_area"; out.mkdir(parents=True, exist_ok=True); rows = []
for per, ds in AREA.items():
    q = urllib.parse.urlencode({"$select": "id,speed,sum(has_0) as has_0,sum(has_1) as has_1,sum(has_2) as has_2,sum(has_3more) as has_3more",
                                "$where": "type='county' AND tech='acfo' AND speed in('10','25')", "$group": "id,speed", "$limit": 50000})
    url = f"https://opendata.fcc.gov/resource/{ds}.csv?{q}"
    b = get(url)
    f = f"area_county_wireline_{per}.csv"; (out / f).write_bytes(b); rows.append(row(f, f"opendata.fcc.gov dataset {ds}", b))
    print("FCC area", per, len(pd.read_csv(out / f)))
readme(out, "FCC Form 477 Area Tables: wireline broadband coverage by county, Dec 2016-Jun 2021",
       "Pulled by `code/113_pull_test1_data.py`. Publisher: FCC (opendata.fcc.gov), public "
       "domain. Rows: county (id), speed (10 or 25 Mbps), and the population with 0, 1, 2 or 3+ wireline providers (ADSL, "
       "cable, fiber, other copper; satellite and fixed wireless left out), summed over urban/rural and tribal splits.", rows)

# ACS B28002
key = next(l.split("=", 1)[1].strip() for l in (Path.home() / ".config" / "api_keys.env").read_text().splitlines() if l.startswith("CENSUS_API_KEY="))
out = RAW / "acs_b28002"; out.mkdir(parents=True, exist_ok=True); rows = []
for survey, years in (("acs1", [*range(2013, 2020), *range(2021, 2025)]), ("acs5", range(2017, 2025))):
    for y in years:
        src = f"https://api.census.gov/data/{y}/acs/{survey}?get=NAME,B28002_001E,B28002_004E,B28002_007E&for=county:*"
        try:
            b = get(src + "&key=" + key)
        except Exception as e:
            print("ACS", survey, y, "not available:", type(e).__name__); continue
        d = json.loads(b); df = pd.DataFrame(d[1:], columns=d[0])
        f = f"b28002_{survey}_{y}.csv"; df.to_csv(out / f, index=False); rows.append(row(f, src + " (key withheld)", df.to_csv(index=False).encode()))
        print("ACS", survey, y, len(df))
readme(out, "ACS B28002: households with an internet subscription, by county",
       "Pulled by `code/113_pull_test1_data.py`. Publisher: US Census Bureau (API), public "
       "domain. B28002_001E households; _004E broadband of any type; _007E cable, fiber or DSL. 1-year: counties of 65,000+; "
       "5-year: all counties. The questions changed in 2016.", rows)
