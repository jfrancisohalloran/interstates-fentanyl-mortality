"""Inputs for the section 26 tests.

Writes data/mechanism_inputs/ (git-ignored: it holds copies of the restricted WONDER extracts):
  wonder_mcd_synth_t404.tsv, wonder_sr_synth_2018_2024.tsv   synthetic-opioid deaths (copies)
  frame.csv                                                    county covariates (copy; restricted)
  arrival_dqs.csv, mail_facilities.csv, neighbours_queen.csv  section 14 dates, closeness, queen neighbours
  dhe_corridors.csv                                            DHE corridor km by county (section 22; for section 28)
  state_policy_year.csv                                        state x year policy panel (copy)
  mech_county.csv   fips; nearest mail facility and express hub by road travel time (as in
                    31_mail_facilities.py); pills_z = standardized log oxycodone + hydrocodone
                    pills per person-year 2006-2012 (ARCOS); prime_z, hisp_z, nhblack_z =
                    standardized 2013 shares aged 25-54, Hispanic, non-Hispanic Black
  mech_dose.csv     fips x year: mail_dose = log(1 + inbound international mail at the nearest
                    facility airport) minus that airport's 2010-2019 mean, divided by its SD over
                    county-years; hub_dose the same for express-hub international freight
  commute_shares.csv  res_fips, work_fips, s = share of res_fips's resident workers working in
                    work_fips (ACS 2011-2015), other counties only
  migration_shares.csv  dest_fips, orig_fips, s = share of dest_fips's in-migrant returns from
                    orig_fips (IRS, year pairs ending 2012-2015), other counties only
Usage (repo root):  python -I code/57_mech_inputs.py
"""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
RAW, OUT, D = R / "data" / "raw", R / "out", R / "data" / "mechanism_inputs"
D.mkdir(parents=True, exist_ok=True)

for src in [R / "data" / "wonder_mcd_synth_t404.tsv", R / "data" / "wonder_sr_synth_2018_2024.tsv",
            OUT / "frame.csv", OUT / "arrival_dqs.csv", OUT / "mail_facilities.csv", OUT / "neighbours_queen.csv",
            OUT / "dhe_corridors.csv",
            RAW / "state_policy" / "state_policy_year.csv"]:
    shutil.copy2(src, D / src.name)

study = pd.read_csv(OUT / "county_base.csv", usecols=["fips"]).fips
z = lambda x: (x - x.mean()) / x.std()

# nearest mail facility and express hub, by symmetric road travel time (as in 31_mail_facilities.py)
n = np.load(OUT / "network.npz", allow_pickle=True)
fips = n["c_fips"]; T = n["T"].astype(float); T = (T + T.T) / 2
idx = {f: i for i, f in enumerate(fips)}
IMF = {"JFK": 36081, "EWR": 34013, "ORD": 17031, "MIA": 12086, "LAX": 6037, "SFO": 6081}
HUB = {"MEM": 47157, "SDF": 21111, "CVG": 21015}
near = lambda d: np.array(list(d))[T[:, [idx[f] for f in d.values()]].argmin(axis=1)]
c = pd.DataFrame({"fips": fips, "mail_fac": near(IMF), "hub_fac": near(HUB)})
c = c[c.fips.isin(study)]

a = pd.read_csv(RAW / "arcos" / "arcos_county_year.csv")
a = a[a.year <= 2012].groupby("fips").agg(p=("pills_oxy_hydro", "sum"), n=("population_wapo", "sum"))
pills = np.log(a.p / a.n).rename("pills_log").reset_index()
c = c.merge(pills, on="fips", how="left")
c["pills_z"] = z(c.pills_log)

p = pd.read_csv(RAW / "census_popest" / "popest_county_year.csv")
p = p[p.year == 2013].assign(prime=lambda x: x.share_age25_34 + x.share_age35_54)
c = c.merge(p[["fips", "prime", "share_hispanic", "share_nh_black"]], on="fips", how="left")
c["prime_z"], c["hisp_z"], c["nhblack_z"] = z(c.prime), z(c.share_hispanic), z(c.share_nh_black)
c.to_csv(D / "mech_county.csv", index=False)

# facility-year doses
t = pd.read_csv(RAW / "bts_t100" / "t100_us_airport_month.csv")
def dose(col, airports):
    v = t[t.us_airport.isin(airports)].groupby(["us_airport", "year"])[col].sum().rename("v").reset_index()
    v["lv"] = np.log1p(v.v)
    v["dev"] = v.lv - v.us_airport.map(v[v.year <= 2019].groupby("us_airport").lv.mean())
    return v[["us_airport", "year", "dev"]]
yrs = pd.DataFrame({"year": range(2010, 2025)})
cy = c[["fips", "mail_fac", "hub_fac"]].merge(yrs, how="cross")
cy = cy.merge(dose("intl_mail_in_lbs", list(IMF)).rename(columns={"us_airport": "mail_fac", "dev": "mail_dose"}),
              on=["mail_fac", "year"], how="left")
cy = cy.merge(dose("intl_freight_in_lbs", list(HUB)).rename(columns={"us_airport": "hub_fac", "dev": "hub_dose"}),
              on=["hub_fac", "year"], how="left")
cy["mail_dose"] = cy.mail_dose / cy.mail_dose.std()
cy["hub_dose"] = cy.hub_dose / cy.hub_dose.std()
cy[["fips", "year", "mail_dose", "hub_dose"]].to_csv(D / "mech_dose.csv", index=False)

# commuting shares, ACS 2011-2015
f = pd.read_csv(RAW / "acs_commuting" / "acs_commuting_flows.csv")
f = f[(f.period_end_year == 2015) & f.res_fips.isin(study)]
f["s"] = f.workers / f.groupby("res_fips").workers.transform("sum")
f[f.res_fips != f.work_fips][["res_fips", "work_fips", "s"]].to_csv(D / "commute_shares.csv", index=False)

# migration shares, IRS year pairs ending 2012-2015
m = pd.read_csv(RAW / "irs_migration" / "irs_county_flows.csv")
m = m[m.end_year.between(2012, 2015) & (m.origin_fips != m.dest_fips) & m.dest_fips.isin(study)]
m = m.groupby(["dest_fips", "origin_fips"]).n1.sum().reset_index()
m["s"] = m.n1 / m.groupby("dest_fips").n1.transform("sum")
m.rename(columns={"origin_fips": "orig_fips"})[["dest_fips", "orig_fips", "s"]].to_csv(D / "migration_shares.csv", index=False)

print("study counties:", len(c), "| missing pills:", int(c.pills_z.isna().sum()),
      "| missing composition:", int(c.prime_z.isna().sum()))
print("nearest facility:", c.mail_fac.value_counts().to_dict())
print("nearest express hub:", c.hub_fac.value_counts().to_dict())
print("dose rows:", len(cy), "| missing mail dose:", int(cy.mail_dose.isna().sum()),
      "| commute pairs:", int((f.res_fips != f.work_fips).sum()), "| migration pairs:", len(m))
