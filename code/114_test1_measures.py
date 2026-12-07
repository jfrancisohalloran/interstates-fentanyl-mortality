"""Test 1's measures (SCOPING_theory_tests.md, two eras of supply), from the files of 113_pull_test1_data.py.

County (data/swan_mech/test1_county.csv), by FIPS:
  bb_acs    share of households with cable, fiber or DSL (ACS B28002_007 / _001, 5-year 2013-2017, every county);
  bb_any    the same with broadband of any type (_004);
  bb_cov25  share of the population with at least one wireline provider at 25 Mbps (FCC Area Table, Dec 2016);
  mail      frame-era mail access (mail_facilities.csv's mail6_near, Table 1's mail channel).
State by year (data/swan_mech/nflis_analog_state_year.csv), 2012-2022: NFLIS Table 3 reports of fentanyl and of
fentanyl-related substances (analogues; precursors such as ANPP left out), and the analogue share of the two.
Usage (repo root):  python -I code/114_test1_measures.py
"""
import io
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW, MECH = ROOT / "data" / "raw", ROOT / "data" / "swan_mech"

acs = pd.read_csv(RAW / "acs_b28002" / "b28002_acs5_2017.csv", dtype=str)
acs = pd.DataFrame({"fips": (acs.state + acs.county).astype(int), "bb_acs": acs.B28002_007E.astype(float) / acs.B28002_001E.astype(float),
                    "bb_any": acs.B28002_004E.astype(float) / acs.B28002_001E.astype(float)})
fa = pd.read_csv(RAW / "fcc_area" / "area_county_wireline_2016-12.csv")
fa = fa[fa.speed == 25]
fa = pd.DataFrame({"fips": fa.id.astype(int), "bb_cov25": (fa.has_1 + fa.has_2 + fa.has_3more) / (fa.has_0 + fa.has_1 + fa.has_2 + fa.has_3more)})
mail = pd.read_csv(MECH / "mail_facilities.csv")[["fips", "mail6_near"]].rename(columns={"mail6_near": "mail"})
c = acs.merge(fa, on="fips", how="outer").merge(mail, on="fips", how="outer")
c.to_csv(MECH / "test1_county.csv", index=False)
print(c.describe().round(3).to_string()); print(c[["bb_acs", "bb_any", "bb_cov25", "mail"]].corr().round(2).to_string())

STATES = None
rows = []
for y in range(2012, 2023):
    z = zipfile.ZipFile(RAW / "nflis_public" / f"nflis_{y}_public_data.zip")
    name = next((n for n in z.namelist() if n.lower().endswith(("table3.csv", "table3.xlsx"))), None)
    if name is None:
        print("no Table 3 for", y); continue
    if name.endswith(".csv"):
        lines = z.read(name).decode("latin-1").splitlines()
        grid = pd.read_csv(io.StringIO("\n".join(lines)), header=None, dtype=str, keep_default_na=False, on_bad_lines="skip",
                           names=range(40), engine="python")
    else:
        grid = pd.read_excel(io.BytesIO(z.read(name)), header=None, dtype=str).fillna("")
    head = None
    for _, r in grid.iterrows():
        v = [str(x).strip() for x in r.tolist()]
        if v[0].lower() in ("drug", "substance", "state"):
            head = v; continue
        if head is None or not v[0] or v[0].lower().startswith(("table", "counts", "note", "source", "*")):
            continue
        for st, x in zip(head[1:], v[1:]):
            if st and st.lower() not in ("total", "nan") and x not in ("", "nan"):
                n = pd.to_numeric(x.replace(",", ""), errors="coerce")
                if np.isfinite(n):
                    rows.append(dict(year=y, state=st, drug=v[0], n=n))
d = pd.DataFrame(rows).drop_duplicates(["year", "state", "drug"])
d["kind"] = np.where(d.drug.str.strip().str.lower() == "fentanyl", "fentanyl",
                     np.where(d.drug.str.contains("ANPP|NPP|precursor", case=False), "precursor", "analogue"))
s = d.pivot_table(index=["state", "year"], columns="kind", values="n", aggfunc="sum").fillna(0).reset_index()
s["analog_share"] = s.analogue / (s.analogue + s.fentanyl).replace(0, np.nan)
cen = pd.read_csv(RAW / "cenpop2010.txt", dtype={"STATEFP": str}, encoding="latin-1")   # state names to FIPS
s["st"] = s.state.str.strip().map(dict(zip(cen.STNAME, cen.STATEFP.astype(int))))
print("states without a FIPS code:", sorted(s[s.st.isna()].state.unique()))
s.to_csv(MECH / "nflis_analog_state_year.csv", index=False)
print(s.groupby("year")[["fentanyl", "analogue"]].sum().astype(int).assign(share=lambda t: (t.analogue / (t.analogue + t.fentanyl)).round(3)).to_string())
print("states:", s.state.nunique())
