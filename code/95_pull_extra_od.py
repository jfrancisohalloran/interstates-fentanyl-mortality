"""More overdose-death sources for section 34's unsuppressed checks, pulled with personal identifiers stripped on the way in.

Official map layers (ArcGIS REST):
- Nashville-Davidson (Metro Public Health): ME_1022_ZIP, all-drug overdose deaths for 57 ZIPs by year, 2010-2023; and
  ME_TRIM_1023 (table 12), de-identified records 2018-2023 with year, ZIP and a fentanyl flag (demographics dropped).
- Sacramento County coroner: Drug_Deaths, 2021 on, by incident ZIP (case numbers and demographics dropped).
Unofficial copies of medical examiners' data (UK-IPOP open-data-pipeline on GitHub), read from the web with only the
needed columns, so names, birth dates, ages, addresses, coordinates and case numbers are never written to disk:
- Cuyahoga County OH: residence city and ZIP, death year and month, manner, cause text, drug flags.
- Pima County AZ (and the other Arizona counties its office serves): residence city, county and ZIP, homeless flag,
  death year and month, death and injury city and ZIP, manner, cause lines.
- Milwaukee County WI (release 2025-12-01): death city and ZIP (place of death, not residence), year and month, manner,
  cause text, fentanyl flags.
Writes data/raw/me_nashville/, me_sacramento/, me_cuyahoga/, me_pima/, me_milwaukee/, and prints counts.
Usage (repo root):  python -I code/95_pull_extra_od.py
"""
import json
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

RAW = Path(__file__).resolve().parents[1] / "data" / "raw"
GH = "https://raw.githubusercontent.com/UK-IPOP/open-data-pipeline/main/data"


def arcgis(url, fields):
    """All rows of an ArcGIS layer or table, attributes only, paged."""
    rows, off = [], 0
    while True:
        q = urllib.parse.urlencode({"where": "1=1", "outFields": ",".join(fields), "returnGeometry": "false",
                                    "resultOffset": off, "resultRecordCount": 1000, "f": "json"})
        with urllib.request.urlopen(f"{url}/query?{q}", timeout=180) as r:
            d = json.load(r)
        feats = [f["attributes"] for f in d.get("features", [])]
        rows += feats; off += len(feats)
        if not feats or not d.get("exceededTransferLimit"):
            return pd.DataFrame(rows)


def ym(s, unit=None):
    t = pd.to_datetime(s, unit=unit, errors="coerce")
    return t.dt.strftime("%Y-%m")


def save(df, folder, name):
    p = RAW / folder; p.mkdir(parents=True, exist_ok=True)
    df.to_csv(p / name, index=False); print(f"{folder}/{name}: {len(df)} rows, columns {list(df.columns)[:10]}")


nash = "https://services2.arcgis.com/HdTo6HJqh92wn4D8/ArcGIS/rest/services"
yrs = [f"USER_year{y}" for y in range(2010, 2024)]
save(arcgis(f"{nash}/ME_1022_ZIP/FeatureServer/0", ["ZipCode", "POName"] + yrs), "me_nashville", "nashville_zip_year_alldrug.csv")
save(arcgis(f"{nash}/ME_TRIM_1023/FeatureServer/12", ["Year", "Zip", "fentanyl", "Suspected"]), "me_nashville",
     "nashville_records_2018_2023.csv")

sac = arcgis("https://services1.arcgis.com/5NARefyPVtAeuJPU/arcgis/rest/services/Drug_Deaths/FeatureServer/0",
             ["DeathDate", "IncidentDate", "Incident_Zip", "IncidentPlace", "FentanylCause", "CAUSE", "Drug_Summary"])
sac["death_month"] = ym(sac.pop("DeathDate"), unit="ms"); sac["incident_month"] = ym(sac.pop("IncidentDate"), unit="ms")
save(sac, "me_sacramento", "sacramento_drug_deaths.csv")

cols = pd.read_csv(f"{GH}/cuyahoga_records.csv", nrows=0).columns
keep = ["city", "state", "zip", "death_date_month", "death_date_year", "accidental", "rc_app_manner", "cause_of_death",
        "cod_othdrugname_all"] + [c for c in cols if c.startswith("cod_drugs")]
save(pd.read_csv(f"{GH}/cuyahoga_records.csv", usecols=keep, dtype=str, keep_default_na=False), "me_cuyahoga",
     "cuyahoga_drug_deaths_stripped.csv")

pk = ["Case Administration - County", "Identification - Homeless", "Identification - City", "Identification - State",
      "Identification - County", "Identification - Zip", "Identification - Date of death", "Death Location - City",
      "Death Location - Zip", "Injury Location - City", "Injury Location - Zip", "DC Worksheet - Manner of death",
      "DC Worksheet - Immediate cause", "DC Worksheet - Cause of death 2", "DC Worksheet - Cause of death 3",
      "DC Worksheet - Cause of death 4", "DC Worksheet - Other conditions"]
pima = pd.concat([pd.read_csv(f"{GH}/pima_county/{f}.csv", usecols=pk, dtype=str, keep_default_na=False)
                  for f in ("historical", "running")], ignore_index=True).drop_duplicates()
pima["death_month"] = ym(pima.pop("Identification - Date of death"))
save(pima, "me_pima", "pima_deaths_stripped.csv")

mu = "https://github.com/UK-IPOP/open-data-pipeline/releases/download/2025-12-01/milwaukee_county_wide_form.csv"
mc = pd.read_csv(mu, nrows=0).columns
mk = ["deathzip", "deathcity", "death_year", "death_month_num", "mode", "deathtype", "deathsubtype", "causea", "causeb",
      "causeother"] + [c for c in mc if "fentanyl" in c.lower()]
save(pd.read_csv(mu, usecols=mk, dtype=str, keep_default_na=False), "me_milwaukee", "milwaukee_deaths_stripped.csv")
