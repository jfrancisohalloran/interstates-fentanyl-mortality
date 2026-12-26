"""Decennial county population, 2000 and 2010 (Census API, SF1 P001001), for section 32's suburbanisation control.

Writes data/raw/census_dec/: source/ (the API responses exactly as received), county_pop_2000_2010.csv (fips, pop2000,
pop2010, growth = log(pop2010 / pop2000)), and pull_log.csv (URL without the key, UTC time, bytes).
The key comes from $CENSUS_API_KEY or ~/.config/api_keys.env (a CENSUS_API_KEY=... line). It is sent only as a request
parameter and is never printed, logged or written to disk.

Usage (repo root):  python -I code/86_pull_dec_pop.py
"""
import datetime as dt
import json
import os
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data" / "raw" / "census_dec"
(D / "source").mkdir(parents=True, exist_ok=True)


def key():
    k = os.environ.get("CENSUS_API_KEY")
    if not k:
        for line in (Path.home() / ".config" / "api_keys.env").read_text().splitlines():
            if line.startswith("CENSUS_API_KEY="):
                k = line.split("=", 1)[1].strip().strip('"').strip("'")
    if not k:
        raise SystemExit("no CENSUS_API_KEY")
    return k


log, frames = [], []
for year in (2000, 2010):
    url = f"https://api.census.gov/data/{year}/dec/sf1"
    src = D / "source" / f"sf1_{year}_P001001_county.json"
    if not src.exists():
        r = requests.get(url, params={"get": "P001001", "for": "county:*", "key": key()}, timeout=120)
        r.raise_for_status()
        src.write_bytes(r.content)
        log.append({"url": f"{url}?get=P001001&for=county:*", "utc": dt.datetime.now(dt.timezone.utc).isoformat(),
                    "bytes": len(r.content)})
    rows = json.loads(src.read_text())
    t = pd.DataFrame(rows[1:], columns=rows[0])
    t["fips"] = (t.state + t.county).astype(int)
    frames.append(t[["fips"]].assign(**{f"pop{year}": pd.to_numeric(t.P001001)}))
if log:
    pd.DataFrame(log).to_csv(D / "pull_log.csv", mode="a", index=False, header=not (D / "pull_log.csv").exists())
p = frames[0].merge(frames[1], on="fips", how="outer")
p["growth"] = (p.pop2010 / p.pop2000).pipe(lambda x: x.where(x > 0)).apply(lambda x: pd.NA if pd.isna(x) else __import__("math").log(x))
p.to_csv(D / "county_pop_2000_2010.csv", index=False)
print(f"{len(p)} counties; 2000 missing {p.pop2000.isna().sum()}, 2010 missing {p.pop2010.isna().sum()}")
