"""Turns the two WONDER psychostimulant exports (overdose deaths with T43.6, by county and year; D77 for 2010-2017 and D157 for
2018-2024, pulled 2026-12-06, source folder wonder_county_year_t436/20261206) into the four-column files the county models
read (fips, year, deaths, population), as the synthetic-opioid files were. Names follow code/78's expectations.
Usage: python3 -I code/273_clean_wonder_stim.py RAW_DIR OUT_DIR
"""
import csv
import sys
from pathlib import Path

raw, out = Path(sys.argv[1]), Path(sys.argv[2])
pairs = [("wonder_mcd_stim_t436_2010_2017.tsv", "wonder_mcd_stim_t436.tsv"),
         ("wonder_sr_stim_t436_2018_2024.tsv", "wonder_sr_stim_2018_2024.tsv")]
for src, dst in pairs:
    rows = []
    with open(raw / src, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        for x in r:
            code = (x.get("County Code") or "").strip()
            if len(code) != 5 or not code.isdigit():
                continue  # notes, footers and blank lines
            rows.append((code, x["Year Code"].strip(), x["Deaths"].strip(), x["Population"].strip()))
    with open(out / dst, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["fips", "year", "deaths", "population"])
        w.writerows(rows)
    supp = sum(1 for x in rows if x[2] == "Suppressed")
    shown = [int(x[2]) for x in rows if x[2].isdigit()]
    print(f"{dst}: {len(rows)} county-years, {supp} suppressed, {len(shown)} shown with {sum(shown)} deaths, "
          f"years {min(x[1] for x in rows)}-{max(x[1] for x in rows)}")
