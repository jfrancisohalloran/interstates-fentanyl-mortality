"""Wisconsin's county-by-year drug overdose deaths from WISH (Wisconsin Interactive Statistics on Health, Drug Overdose
Deaths module, Office of Health Informatics, DHS), for section 35. One query per drug returns every county of
residence by year, 2000-2024. The module's form passes the drug as its own field (e.g. synthopioid=1) through its
submit script; a request without it returns all drug overdose deaths. Counts of 1-4 are shown as "X" (kept as the
interval 1-4) and zeros as ".".
Measures: synthetic opioids other than methadone (fentanyl and analogues; synthopioid), all drug overdoses
(drgovdose), heroin and any opioid. All intents.
Writes data/raw/state_od/wi/ (git-ignored): each query's HTML, wi_county_year.csv (state_fips, county, fips, year,
measure, lo, hi, place_basis, source_file) and README.md with URLs, times, bytes and sha256.
Usage (repo root):  python -I code/108_pull_wi_wish.py
"""
import datetime as dt
import hashlib
import re
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw" / "state_od" / "wi"
URL = "https://wish.wisconsin.gov/results/"
MEASURES = {"synthopioid": "synthetic opioids (fentanyl)", "drgovdose": "all drugs", "heroin": "heroin", "allopioid": "any opioid"}
BASE = {"ls": "10", "ps": "20", "config": "/san/wshquery/measures/opioidmort24a/long.cfg", "user_name": "%user_name%",
        "recipient": "", "sequence": "age_f dist_r cntynum sex hispanic year_f quarter", "sas": "0", "test": "0",
        "stdpop_t": "2000", "func": "1", "inj": "", "geo_f": "cntynum", "year_f": "1", "year1": "", "age_f": "1", "age1": "",
        "sex": "", "race6": "", "hispanic": "", "cross1": "cntynum", "cross2": "year_f"}


def parse(html):
    """County rows from WISH's split tables: {county: {year: cell}}."""
    out = {}
    for t in html.split("<table")[1:]:
        years = re.findall(r"<th[^>]*>(?:<a[^>]*>)?\s*(All|\d{4})\s*(?:</a>)?</th>", t)
        for name, cells in re.findall(r"<tr class='trnew'><th>(?:<a[^>]*>)?([^<]+?)(?:</a>)?</th>((?:\s*<td>[^<]*</td>)+)", t):
            vals = re.findall(r"<td>([^<]*)</td>", cells)
            out.setdefault(name.strip(), {}).update(dict(zip(years, [v.strip() for v in vals])))
    return out


c = pd.read_csv(ROOT / "data" / "raw" / "cenpop2010.txt", dtype={"STATEFP": str, "COUNTYFP": str}, encoding="latin-1")
c = c[c.STATEFP == "55"]
key = lambda s: re.sub(r"[^A-Z]", "", s.upper())
fips = dict(zip(c.COUNAME.map(key), c.STATEFP + c.COUNTYFP))
OUT.mkdir(parents=True, exist_ok=True)
rows, readme = [], []
for m, label in MEASURES.items():
    p = dict(BASE, charac=m, **{m: "1"})
    req = urllib.request.Request(URL, data=urllib.parse.urlencode(p).encode(), method="POST",
                                 headers={"Content-Type": "application/x-www-form-urlencoded", "User-Agent": "Mozilla/5.0"})
    raw = urllib.request.urlopen(req, timeout=180).read()
    f = OUT / f"wish_{m}_county_year.html"; f.write_bytes(raw)
    html = raw.decode("utf-8", "replace")
    if m != "drgovdose":
        assert "= Yes" in html, f"{m}: the drug field was not applied"
    readme.append(f"| `{f.name}` | POST {URL} with charac={m}, {m}=1, cross1=cntynum, cross2=year_f "
                  f"| {dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ} | {len(raw)} | {hashlib.sha256(raw).hexdigest()} |")
    for county, cells in parse(html).items():
        if county.lower().startswith("all"):
            continue
        for y, v in cells.items():
            if y == "All":
                continue
            lo, hi = (1, 4) if v == "X" else (0, 0) if v == "." else (int(v.replace(",", "")),) * 2
            rows.append(dict(state_fips=55, county=county, fips=fips.get(key(county)), year=int(y), measure=label, lo=lo, hi=hi,
                             place_basis="residence", source_file=f.name))
d = pd.DataFrame(rows)
assert d.fips.notna().all(), d[d.fips.isna()].county.unique()
d.to_csv(OUT / "wi_county_year.csv", index=False)
(OUT / "README.md").write_text(
    "# Wisconsin drug overdose deaths by county of residence and year, 2000-2024 (WISH)\n\n"
    "Pulled by `code/108_pull_wi_wish.py`. Publisher: Wisconsin "
    "Department of Health Services, Division of Public Health, Office of Health Informatics, WISH Drug Overdose Deaths "
    "module (https://www.dhs.wisconsin.gov/wish/opioid/mortality.htm). Public; cite as the module suggests. Counts of "
    "1-4 are shown as X (kept as lo = 1, hi = 4); a period is zero. All intents. 2024 is provisional.\n\n"
    "| file | request | retrieved (UTC) | bytes | sha256 |\n|---|---|---|---|---|\n" + "\n".join(readme) + "\n", encoding="utf-8")
s = d.groupby(["measure", "year"]).agg(lo=("lo", "sum"), hi=("hi", "sum"), hidden=("lo", lambda v: int(((d.loc[v.index, "hi"] - v) > 0).sum())))
print(s.unstack(0).loc[[2010, 2014, 2016, 2018, 2020, 2022, 2023]].to_string())
print(d.groupby("measure").county.nunique().to_dict())
