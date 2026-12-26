"""Populations for section 34's item 4(b): ACS 5-year total population (B01003_001E) for Connecticut's towns (county
subdivisions, 2015-2019 estimates, which use the pre-2022 counties of the TIGER 2020 town file) and for ZIP code
tabulation areas (2018-2022 estimates, on the 2020 ZCTAs of the cartographic boundary file).

Writes data/raw/geo_me/: source/ (the API responses exactly as received), acs_ct_towns_2019.csv (geoid, name, pop),
acs_zcta_2022.csv (zcta, pop) and pull_log.csv (URL without the key, UTC time, bytes).
The key comes from $CENSUS_API_KEY or ~/.config/api_keys.env (a CENSUS_API_KEY=... line). It is sent only as a request
parameter and is never printed, logged or written to disk.

Usage (repo root):  python -I code/92_pull_me_pop.py
"""
import datetime as dt
import json
import os
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data" / "raw" / "geo_me"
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


PULLS = {
    "acs5_2019_ct_cousub.json": ("https://api.census.gov/data/2019/acs/acs5",
                                 {"get": "NAME,B01003_001E", "for": "county subdivision:*", "in": "state:09 county:*"}),
    "acs5_2022_zcta.json": ("https://api.census.gov/data/2022/acs/acs5",
                            {"get": "B01003_001E", "for": "zip code tabulation area:*"}),
}
log = []
for name, (url, params) in PULLS.items():
    src = D / "source" / name
    if not src.exists():
        r = requests.get(url, params={**params, "key": key()}, timeout=180)
        r.raise_for_status()
        src.write_bytes(r.content)
        log.append({"file": name, "url": url + "?" + "&".join(f"{k}={v}" for k, v in params.items()),
                    "retrieved_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "bytes": len(r.content)})
if log:
    pd.DataFrame(log).to_csv(D / "pull_log.csv", mode="a", index=False, header=not (D / "pull_log.csv").exists())

ct = pd.DataFrame(json.loads((D / "source" / "acs5_2019_ct_cousub.json").read_text())[1:],
                  columns=["name", "pop", "state", "county", "cousub"])
ct["geoid"] = ct.state + ct.county + ct.cousub
ct = ct[ct.cousub != "00000"][["geoid", "name", "pop"]].astype({"pop": int})
ct.to_csv(D / "acs_ct_towns_2019.csv", index=False)
z = pd.DataFrame(json.loads((D / "source" / "acs5_2022_zcta.json").read_text())[1:], columns=["pop", "zcta"])
z[["zcta", "pop"]].astype({"pop": int}).to_csv(D / "acs_zcta_2022.csv", index=False)
print(f"Connecticut towns: {len(ct)} (population {ct['pop'].sum():,}); ZCTAs: {len(z)}")
