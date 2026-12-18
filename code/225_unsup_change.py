"""Table 1's design, the change after arrival, in every unsuppressed panel rather than only Virginia's medical examiner records
(91_virginia_ocme.R).

For each source (the counties of Tennessee, Virginia, Wisconsin, Kentucky, Minnesota and Maryland, Connecticut's towns, and the ZIP
areas of Cook, San Diego and Milwaukee, the three with records through 2023): yearly fentanyl deaths (monthly sources summed to years;
Wisconsin's and Kentucky's hidden 1-4 at 2.5, as in 103; Kentucky's 2019-2020 left out, not counted as zeros), a Poisson regression
with place and year effects and log population x years as offset, on interstate density (SD within the source, 96's dens_z) x post.
Post is 0 before the state's half-year arrival date, 1 after, and the share of the arrival year after it (175's rule). SEs
clustered by place. Places with no deaths in any year carry nothing within place and are left out.
Control sets:
  none       place and year effects only;
  controls   plus year slopes (control x (year - 2015)) on Table 1's controls where they exist: for counties, frame.csv's economic
             distress, log opioid prescribing, night lights, urbanicity and population density, and log population; for towns and ZIP
             areas, log population and log distance from the centre. This is the counterpart of Table 1's state x year effects and
             slopes, since each source sits within one state.
Pooled by inverse variance and by DerSimonian-Laird random effects (215's pool()): the seven states' counties and towns; the five
without Wisconsin and Kentucky; the ZIP areas.
Writes out/halfyear/unsup_change.csv (coefficients only). Usage (paper folder):  python3 -I code/225_unsup_change.py [OUT_CSV]
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("ss", ROOT / "code" / "103_unsup_shift_scale.py")
ss = importlib.util.module_from_spec(spec); spec.loader.exec_module(ss)
exec(compile(open(ROOT / "code" / "215_re_pooling.py").read().split("rows = []")[0], "215_setup", "exec"))   # pool()
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "out" / "halfyear" / "unsup_change.csv"
COUNTY = ["TN", "VA", "WI", "KY", "MN", "MD"]
SOURCES = COUNTY + ["CT", "Cook", "SanDiego", "Milwaukee"]
POOLS = {"seven states": COUNTY + ["CT"], "five states, no WI or KY": ["TN", "VA", "MN", "MD", "CT"], "ZIP areas": ["Cook", "SanDiego", "Milwaukee"]}
FR = pd.read_csv(ROOT / "data" / "mechanism_inputs" / "frame.csv", usecols=["fips", "econ_distress", "rx_log", "ntl", "urban", "density"])
FR = FR.drop_duplicates("fips").assign(place=lambda d: d.fips.astype(str)).set_index("place").drop(columns="fips")

sh = ss.load_real(ss.shells(2023))
rows = []
for s in SOURCES:
    z = sh[s]; p = z["p"].reset_index(drop=True); yr = np.floor(z["t"]).astype(int)
    years = np.unique(yr); arr = float(p.arrival.iloc[0])
    Yy = np.column_stack([z["Y"][:, yr == t].sum(1) for t in years]); Ey = np.column_stack([z["E"][:, yr == t].sum(1) for t in years])
    L = pd.DataFrame({"place": np.repeat(np.arange(len(p)), len(years)), "year": np.tile(years, len(p)), "y": Yy.ravel(), "e": Ey.ravel()})
    L = L[L.e > 0]
    L = L[L.groupby("place").y.transform("sum") > 0].reset_index(drop=True)
    L["post"] = np.clip(L.year + 1 - arr, 0, 1)
    L["dens_post"] = p.dens_z.to_numpy(float)[L.place] * L.post
    if s in COUNTY:
        C = FR.reindex(p.place).assign(lpop=np.log(p["pop"].to_numpy(float)))
    else:
        C = pd.DataFrame({"lpop": np.log(p["pop"].to_numpy(float)), "ldist": np.log1p(p.dist_km.to_numpy(float))})
    C = C.reset_index(drop=True)
    miss = C.isna().any(axis=1).to_numpy()
    FE = pd.concat([pd.get_dummies(L.place, prefix="p", drop_first=True).astype(float),
                    pd.get_dummies(L.year, prefix="y", drop_first=True).astype(float)], axis=1)
    for ctl in ("none", "controls"):
        X = pd.concat([L[["dens_post"]], FE], axis=1); X.insert(0, "const", 1.)
        keep = np.ones(len(L), bool)
        if ctl == "controls":
            keep = ~miss[L.place]
            sl = pd.DataFrame({f"{c}_yr": C[c].to_numpy(float)[L.place] * (L.year - 2015) for c in C.columns})
            X = pd.concat([X, sl.fillna(0)], axis=1)
        Xk, Lk = X[keep], L[keep]
        Xk = Xk.loc[:, Xk.std() > 0].assign(const=1.) if ctl == "controls" else Xk
        f = sm.GLM(Lk.y.to_numpy(float), Xk, family=sm.families.Poisson(), offset=np.log(Lk.e.to_numpy(float))).fit(
            cov_type="cluster", cov_kwds={"groups": Lk.place.to_numpy()})
        rows.append(dict(source=s, controls=ctl, b=f.params["dens_post"], se=f.bse["dens_post"], places=Lk.place.nunique(),
                         places_left_out=len(p) - Lk.place.nunique(), years=f"{years.min()}-{years.max()}", arrival=arr))
    print(s, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in rows[-1].items()}, flush=True)

r = pd.DataFrame(rows)
for name, srcs in POOLS.items():
    for ctl in ("none", "controls"):
        x = r[r.source.isin(srcs) & (r.controls == ctl)]
        if len(x) >= 2:
            q = pool(x.b.to_numpy(float), x.se.to_numpy(float))
            rows.append(dict(source=f"pooled: {name}", controls=ctl, b=q["fe"], se=q["fe_se"], places=int(x.places.sum()), k=q["k"], i2=q["i2"],
                             tau2=q["tau2"], re=q["re"], re_se=q["re_se"]))
r = pd.DataFrame(rows).assign(z=lambda d: d.b / d.se, pct=lambda d: 100 * (np.exp(d.b) - 1), re_z=lambda d: d.re / d.re_se)
r.to_csv(OUT, index=False)
pd.set_option("display.width", 220)
print(r.round(4).to_string(index=False))
