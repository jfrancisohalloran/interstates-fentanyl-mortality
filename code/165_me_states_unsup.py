"""Section 44, check 1 in the unsuppressed counts: is the step at the network's edge a toxicology-testing artifact? Maryland's
death investigation is a centralized state medical examiner, and Virginia's a regional system under one state office
(CDC/NCHS COMEC, "Medicolegal Death Investigation Systems, by County", compiled December 2023), so fentanyl testing is set
the same way across each state. Connecticut's is centralized too; its towns are used if 103's shells hold them. Within each
state, with 134's setup:
  levels   fentanyl deaths in 2021-23 on the step groups (counties with an interstate, and the nearer half of counties with none, against the
           farther half; towns: any interstate against none), with log population and urbanicity, then prior drug deaths; and on interstate
           density (SD within the state). The edge is (any interstate) - (nearer half). Poisson, HC1 SEs.
  change   yearly fentanyl deaths, Poisson with place and year effects and log population as offset, on (any interstate) x post and (nearer
           half) x post, post as in Table 1 from the state's half-year arrival date; SEs clustered by place.
PREDICTIONS (written 2026-11-04, before this ran):
  T2. A testing artifact predicts no step inside these states: places with an interstate no higher than the nearer half of those with none,
      in levels and in the change after arrival.
  R2. A real step appears inside them, about as large as in the six states pooled (levels: +0.23 to +0.36 against the nearer half, 139).
  Inconclusive where the intervals hold both, which Maryland's 24 counties may.
Writes out/halfyear/me_states_unsup.csv. Usage (repo root):  python code/165_me_states_unsup.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
src = open(ROOT / "code" / "134_volume_levels.py").read().split("rows, pool = [], []")[0]   # 134's setup: ss, bl, FR, VOL, med, sh
exec(compile(src, "134_setup", "exec"))
print("states in the shells:", sorted(sh.keys()), flush=True)
rows = []


def add(state, design, ctl, f, terms, n, edge=True):
    V = f.cov_params()
    for t in terms:
        rows.append(dict(state=state, design=design, controls=ctl, term=t, b=f.params[t], se=f.bse[t], n=n))
    if edge and "on" in terms and "nearhalf" in terms:
        rows.append(dict(state=state, design=design, controls=ctl, term="edge (on - nearhalf)", b=f.params["on"] - f.params["nearhalf"],
                         se=np.sqrt(V.loc["on", "on"] + V.loc["nearhalf", "nearhalf"] - 2 * V.loc["on", "nearhalf"]), n=n))


for s in [k for k in ("VA", "MD", "CT") if k in sh]:
    z = sh[s]; p = z["p"].reset_index(drop=True); yr = np.floor(z["t"]).astype(int)
    if s in bl.before:
        pre = [y for y in range(2005, 2024) if y + 1 <= p.arrival.iloc[0]]
        b = bl.before[s].unstack().reindex(index=p.place, columns=pre); yrs = b.notna().any().sum()
        prior = np.log1p(b.fillna(0).sum(1).to_numpy() / (p["pop"].to_numpy() / 1e5 * max(yrs, 1)))
    else:
        prior = None
    v = VOL.reindex(p.place)
    if s == "CT" or v.present.isna().all():   # towns: any interstate from the town's own density
        on = (p.dens_z.to_numpy() > p.dens_z.min() + 1e-9).astype(float); nh = None
        urban = np.zeros(len(p))
    else:
        on = (v.present == 1).to_numpy(float); nh = ((v.present == 0) & (v.near > med)).to_numpy(float)
        urban = FR.reindex(p.place).urban.to_numpy(float)
    lpop = np.log(p["pop"].to_numpy(float))
    G = pd.DataFrame({"const": 1., "on": on}) if nh is None else pd.DataFrame({"const": 1., "on": on, "nearhalf": nh})
    late = np.isin(yr, [2021, 2022, 2023]); y, off = z["Y"][:, late].sum(1), np.log(z["E"][:, late].sum(1))
    for ctl in ("size+urban", "prior"):
        if ctl == "prior" and prior is None:
            continue
        X = G.assign(lpop=lpop, urban=urban)
        if s == "CT":
            X = X.drop(columns="urban")
        if ctl == "prior":
            X = X.assign(prior=prior)
        f = sm.GLM(y, X, family=sm.families.Poisson(), offset=off).fit(cov_type="HC1")
        add(s, "levels 2021-23", ctl, f, [c for c in ("on", "nearhalf") if c in X], len(p))
        Xd = X.drop(columns=[c for c in ("on", "nearhalf") if c in X]).assign(dens=p.dens_z.to_numpy(float))
        fd = sm.GLM(y, Xd, family=sm.families.Poisson(), offset=off).fit(cov_type="HC1")
        add(s, "levels 2021-23", ctl, fd, ["dens"], len(p), edge=False)
    # change after arrival: place x year panel
    years = np.unique(yr); arr = float(p.arrival.iloc[0])
    Yy = np.column_stack([z["Y"][:, yr == t].sum(1) for t in years]); Ey = np.column_stack([z["E"][:, yr == t].sum(1) for t in years])
    L = pd.DataFrame({"place": np.repeat(np.arange(len(p)), len(years)), "year": np.tile(years, len(p)), "y": Yy.ravel(), "e": Ey.ravel()})
    L = L[L.e > 0]
    L["post"] = np.clip(L.year + 1 - arr, 0, 1)
    L["on_post"] = on[L.place] * L.post
    terms = ["on_post"]
    if nh is not None:
        L["nearhalf_post"] = nh[L.place] * L.post; terms.append("nearhalf_post")
    X = pd.concat([L[terms], pd.get_dummies(L.place, prefix="p", drop_first=True).astype(float), pd.get_dummies(L.year, prefix="y", drop_first=True).astype(float)], axis=1)
    X.insert(0, "const", 1.)
    f = sm.GLM(L.y.to_numpy(float), X, family=sm.families.Poisson(), offset=np.log(L.e.to_numpy(float))).fit(cov_type="cluster", cov_kwds={"groups": L.place.to_numpy()})
    V = f.cov_params()
    for t in terms:
        rows.append(dict(state=s, design=f"change, {years.min()}-{years.max()}", controls="place and year effects", term=t, b=f.params[t], se=f.bse[t], n=len(p)))
    if nh is not None:
        rows.append(dict(state=s, design=f"change, {years.min()}-{years.max()}", controls="place and year effects", term="edge (on - nearhalf) x post",
                         b=f.params["on_post"] - f.params["nearhalf_post"], se=np.sqrt(V.loc["on_post", "on_post"] + V.loc["nearhalf_post", "nearhalf_post"] - 2 * V.loc["on_post", "nearhalf_post"]), n=len(p)))
    print(s, "places", len(p), "with an interstate", int(on.sum()), "nearer half", None if nh is None else int(nh.sum()), "years", years.min(), years.max(), flush=True)
o = pd.DataFrame(rows).assign(z=lambda d: d.b / d.se, pct=lambda d: 100 * (np.exp(d.b) - 1))
o.to_csv(ROOT / "out" / "halfyear" / "me_states_unsup.csv", index=False)
pd.set_option("display.width", 200)
print(o.round(3).to_string(index=False))
