"""Section 35: is the connected places' extra fentanyl more than their extra drug deaths before fentanyl? For each source
and grouping (as in 103_unsup_shift_scale.py), the ratio of the connected group's pooled rate to the rest's:
  before: drug deaths without fentanyl in the years wholly before the state's arrival date (Tennessee and Wisconsin:
          all drug deaths minus those with fentanyl (Wisconsin: synthetic opioids; hidden 1-4 at 2.5); Connecticut, Cook, Marion, Allegheny: overdose deaths minus fentanyl's;
          San Diego and Milwaukee: opioid deaths without fentanyl); for Indiana's labs, heroin's share of cases;
  after:  fentanyl deaths per capita in the source's last three years (Marion and Allegheny, whose records end in
          2017: 2016-2017); for Indiana, fentanyl's share of cases in 2018-2020.
excess = log(after ratio) - log(before ratio): above zero, fentanyl hit the connected places harder than their earlier
drug deaths predict. Intervals: places resampled within groups (499); p: labels permuted across places (999).
Writes out/halfyear/unsup_baseline.csv.
Usage (repo root):  python -I code/105_unsup_baseline.py
"""
import importlib.util
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
spec = importlib.util.spec_from_file_location("ss", ROOT / "code" / "103_unsup_shift_scale.py")
ss = importlib.util.module_from_spec(spec); spec.loader.exec_module(ss)
r = lambda f, **k: pd.read_csv(f, dtype=str, keep_default_na=False, **k)
num = lambda s: pd.to_numeric(s, errors="coerce")
z5 = lambda s: num(s.astype(str).str.extract(r"(\d{5})")[0]).astype("Int64").astype(str).str.zfill(5)


def tally(place, year, flag):
    d = pd.DataFrame({"place": place, "year": num(year), "f": flag}).dropna()
    return d[d.f.astype(bool)].groupby(["place", "year"]).size()


before, after = {}, {}
tn = pd.read_excel(RAW / "state_od" / "tn" / "FatalOD-Downloadable-Data.xlsx", sheet_name="Fatal_Data_2013_2024")
tn = tn[(tn["Geography Type"] == "County") & tn.Demographics.isna() & (tn["Value Type"] == "Count")]
c = pd.read_csv(RAW / "cenpop2010.txt", dtype={"STATEFP": str, "COUNTYFP": str}, encoding="latin-1")
c = c[c.STATEFP == "47"]; nm = dict(zip(c.COUNAME.str.upper().str.replace(r"[^A-Z]", "", regex=True), c.STATEFP + c.COUNTYFP))
tn = tn.assign(place=tn.Geography.str.upper().str.replace(r"[^A-Z]", "", regex=True).map(nm), v=num(tn.Value))
w = tn.pivot_table(index=["place", "Year"], columns="Indicator", values="v", aggfunc="sum")
before["TN"] = (w["All Drug Overdose Deaths"] - w["Drug Overdose Deaths Involving Fentanyl"]).clip(lower=0).rename_axis(["place", "year"])
pm = pd.read_csv(ROOT / "data" / "me_panel" / "place_month.csv", dtype={"place": str})
for s in ("CT", "Cook"):
    q = pm[pm.source == s]
    before[s] = (q.assign(year=q.month.str[:4].astype(int), v=q["all"] - q.fent).groupby(["place", "year"]).v.sum())
sd = r(RAW / "me_sandiego" / "sandiego_me_drug_deaths.csv")
before["SanDiego"] = tally(z5(sd.res_zip).where(sd.res_zip.str.strip() != ""), sd.death_date.str[:4], sd.opioid_related == "Opioid")
mr = r(RAW / "me_marion" / "MarionCounty_2010-2017_DrugOverdoseDeaths-Toxicology_data.csv")
before["Marion"] = tally(z5(mr.Home_Zip), pd.to_datetime(mr.DOD, format="%b-%y", errors="coerce").dt.year,
                         ~((mr.Fentanyl == "1") | (mr.Any_Fentanyl == "1")))
za = zipfile.ZipFile(RAW / "me_allegheny_archive" / "fatal-accident-od-yearly-2008-2017.zip")
al = pd.concat([pd.read_csv(za.open(n), dtype=str, keep_default_na=False) for n in za.namelist() if n.endswith(".csv")], ignore_index=True)
od = al[[c for c in al.columns if c.startswith("Combined OD")]].agg(" ".join, axis=1)
before["Allegheny"] = tally(z5(al["Decedent Zip"]), pd.to_datetime(al["Death Date"], errors="coerce").dt.year,
                            ~od.str.contains("fentan", case=False))
ky = pd.read_csv(RAW / "state_od" / "ky" / "ky_county_year.csv", dtype={"fips": str}).assign(v=lambda d: (d.lo + d.hi) / 2)
ky = ky[ky.place_basis == "residence"].pivot_table(index=["fips", "year"], columns="measure", values="v", aggfunc="sum")
before["KY"] = (ky["all drugs"] - ky["fentanyl"]).clip(lower=0).dropna().rename_axis(["place", "year"])
for st, all_, fen in (("MN", "all drugs", "synthetic opioid"), ("MD", "any opioid", "fentanyl")):   # MD: opioids without fentanyl
    x = pd.read_csv(RAW / "state_od" / st.lower() / f"{st.lower()}_place_year.csv", dtype={"fips": str})
    x = x[x.fips.notna()].pivot_table(index=["fips", "year"], columns="measure", values="lo", aggfunc="sum")
    before[st] = (x[all_] - x[fen]).clip(lower=0).dropna().rename_axis(["place", "year"])
wi = pd.read_csv(RAW / "state_od" / "wi" / "wi_county_year.csv", dtype={"fips": str}).assign(v=lambda d: (d.lo + d.hi) / 2)
wi = wi.pivot_table(index=["fips", "year"], columns="measure", values="v", aggfunc="sum")
before["WI"] = (wi["all drugs"] - wi["synthetic opioids (fentanyl)"]).clip(lower=0).rename_axis(["place", "year"])
mw = r(RAW / "me_milwaukee" / "milwaukee_deaths_stripped.csv")
before["Milwaukee"] = tally(z5(mw.deathzip), mw.death_year,
                            (num(mw.nonfentanyl_opioid_meta).fillna(0) > 0) & ~(num(mw.fentanyl).fillna(0) > 0))
lab = r(RAW / "in_isp_lab" / "drug_submissions_to_indiana_state_police_laboratories.csv")
lab = lab[(lab.STATE == "IN") & num(lab.COUNTY_FIPS).notna()]
lab = lab.assign(t=pd.to_datetime(lab.SUBMIT_DATE, format="%m/%d/%Y"), h=lab.DRUG.str.fullmatch("Heroin", case=False))
cs = lab.groupby("LAB_NUMBER_HASHED").agg(cf=("COUNTY_FIPS", "first"), t=("t", "min"), h=("h", "any"))
cs = cs.assign(place=(18000 + num(cs.cf).astype(int)).astype(str), year=cs.t.dt.year)
before["INlab"] = cs.groupby(["place", "year"]).h.sum()
lab_cases = cs.groupby(["place", "year"]).size()



def main():
    sh = ss.load_real(ss.shells(2023))
    rng = np.random.default_rng(20261105)
    rows = []
    for s, z in sh.items():
        if s not in before:
            continue
        p = z["p"]; arr = p.arrival.iloc[0]; yr = np.floor(z["t"]).astype(int)
        y0 = int(before[s].index.get_level_values("year").min())
        pre = [y for y in range(y0, 2024) if y + 1 <= arr]
        b = before[s].unstack().reindex(index=p.place, columns=pre).fillna(0).to_numpy(float)
        if s == "INlab":
            bd = lab_cases.unstack().reindex(index=p.place, columns=pre).fillna(0).to_numpy(float)   # heroin share of cases
            last = [2018, 2019, 2020]
        else:
            bd = np.repeat(p["pop"].to_numpy(float)[:, None], len(pre), axis=1)
            last = sorted(set(yr))[-3:] if yr.max() > 2017 else [2016, 2017]
        keep = np.isin(yr, last)
        fa, fd = z["Y"][:, keep], z["E"][:, keep]
        def excess(lab_):
            L = lab_.astype(float)
            rb = np.log((L @ b.sum(1)) / (L @ bd.sum(1))) - np.log(((1 - L) @ b.sum(1)) / ((1 - L) @ bd.sum(1)))
            ra = np.log((L @ fa.sum(1)) / (L @ fd.sum(1))) - np.log(((1 - L) @ fa.sum(1)) / ((1 - L) @ fd.sum(1)))
            return ra, rb, ra - rb
        for g, labv in z["labs"].items():
            ra, rb, ex = excess(labv)
            ic, ir = np.where(labv)[0], np.where(~labv)[0]
            bs = []
            for _ in range(499):
                idx = np.r_[rng.choice(ic, len(ic)), rng.choice(ir, len(ir))]
                b0, bd0, fa0, fd0 = b, bd, fa, fd
                b, bd, fa, fd = b0[idx], bd0[idx], fa0[idx], fd0[idx]
                bs.append(excess(np.r_[np.ones(len(ic), bool), np.zeros(len(ir), bool)])[2])
                b, bd, fa, fd = b0, bd0, fa0, fd0
            pm = np.array([excess(rng.permutation(labv))[2] for _ in range(999)])
            rows.append(dict(source=s, grouping=g, years_before=f"{pre[0]}-{pre[-1]}",
                             years_after=f"{last[0]}-{last[-1]}", ratio_before=np.exp(rb), ratio_after=np.exp(ra), excess=np.exp(ex),
                             excess_lo=np.exp(np.nanquantile(bs, .05)), excess_hi=np.exp(np.nanquantile(bs, .95)),
                             p=(1 + np.sum(pm >= ex)) / 1000))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "out" / "halfyear" / "unsup_baseline.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
