"""Section 47 in the unsuppressed state counts: H4, cartel territory (174 has the national test and the predictions).
States with county counts and no suppression (TN, VA, WI, KY, MN, MD), with 134's setup. Moderators from the cartel coding (CARTEL_CSV):
S, the county's DEA field division is Sinaloa-dominated on DEA's July 2015 map; P, the Sinaloa Federation is present on NDIC's April 2008 maps.
  levels   fentanyl deaths in 2021-23 on interstate density (SD within the state), log population and urbanicity, then also prior drug deaths;
           HC0 SEs; pooled by inverse variance within S and within the rest, with their difference. Where a division holds a whole state, S compares
           states, so with six states the comparison is between at most six; a state split between divisions also gets density x S inside it.
           Then P, and density x P, in the same model: does the interstate gradient survive presence, and does presence moderate it?
  change   yearly fentanyl deaths with place and year effects and log exposure as offset, on density x post, then with P x post and density x P x
           post (post from the state's half-year arrival date, as in Table 1); SEs clustered by place; pooled as above.
PREDICTIONS: as 174's. H4: the gradient is positive outside Sinaloa divisions. O1, the
  organizational rival: it is confined to them. P1: it survives Federation presence, falling by less than a third. Report the comparison's size.
There is no placebo outcome in these counts (134); the placebo runs on WONDER in 174.
For 47c, the same on the office coding (177's out/county_office_moderator.csv: a county is outside
  Sinaloa territory where its nearest DEA office's 2015 pie is led by another cartel). That coding splits five of the six states (189 counties
  outside: TN 73, KY 51, WI 47, MD 12, VA 6), so the comparison runs inside states with no suppression. Split states also get the change design
  with S x post and density x S x post. In both designs, dens is the gradient outside Sinaloa territory and densS the Sinaloa difference.
  PREDICTIONS for the office coding: H4, dens > 0 with its pooled 95% interval above zero, in levels and in change, and densS small (its
  interval includes zero, or it is under half of dens). O1, the rival: dens near zero (its interval includes zero) with densS above zero. If
  both intervals include zero, the counts can't tell them apart: report the smallest densS they could detect (2.8 SE).
Writes OUT_CSV (default out/halfyear/cartel_unsup.csv). Usage (repo root):  python code/175_cartel_unsup.py CARTEL_CSV [OUT_CSV]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
src = open(ROOT / "code" / "134_volume_levels.py").read().split("rows, pool = [], []")[0]   # 134's setup: ss, bl, FR, VOL, med, sh
exec(compile(src, "134_setup", "exec"))
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "out" / "halfyear" / "cartel_unsup.csv"
K = pd.read_csv(sys.argv[1], dtype={"fips": str}).assign(place=lambda d: d.fips.astype(int).astype(str)).drop_duplicates("place").set_index("place")
rows = []


def rec(state, S, design, ctl, f, terms, n):
    for t in terms:
        rows.append(dict(state=state, S=S, design=design, controls=ctl, term=t, b=f.params[t], se=f.bse[t], n=n))


for s in ["TN", "VA", "WI", "KY", "MN", "MD"]:
    z = sh[s]; p = z["p"].reset_index(drop=True); yr = np.floor(z["t"]).astype(int)
    pre = [y for y in range(2005, 2024) if y + 1 <= p.arrival.iloc[0]]
    b = bl.before[s].unstack().reindex(index=p.place, columns=pre); yrs = b.notna().any().sum()
    prior = np.log1p(b.fillna(0).sum(1).to_numpy() / (p["pop"].to_numpy() / 1e5 * max(yrs, 1)))
    k = K.reindex(p.place)
    Sv = k.sinaloa_div.to_numpy(float); P = k.fed_2008.fillna(0).to_numpy(float)
    if np.isnan(Sv).any():
        print(s, "places without a cartel code, set to Sinaloa:", int(np.isnan(Sv).sum()), flush=True); Sv = np.nan_to_num(Sv, nan=1.0)
    S_state = float(np.nanmean(Sv)); split = np.nanmin(Sv) != np.nanmax(Sv)
    dens = p.dens_z.to_numpy(float); lpop = np.log(p["pop"].to_numpy(float)); urban = FR.reindex(p.place).urban.to_numpy(float)
    late = np.isin(yr, [2021, 2022, 2023]); y, off = z["Y"][:, late].sum(1), np.log(z["E"][:, late].sum(1))
    glm = lambda X: sm.GLM(y, X, family=sm.families.Poisson(), offset=off).fit(cov_type="HC0")
    for ctl in ("size+urban", "prior"):
        X = pd.DataFrame({"const": 1., "dens": dens, "lpop": lpop, "urban": urban})
        if ctl == "prior":
            X = X.assign(prior=prior)
        rec(s, S_state, "levels 2021-23", ctl, glm(X), ["dens"], len(p))
        if split:
            rec(s, S_state, "levels 2021-23, S inside the state", ctl, glm(X.assign(S=Sv, densS=dens * Sv)), ["dens", "densS"], len(p))
        if 0 < P.sum() < len(P):
            rec(s, S_state, "levels 2021-23, presence", ctl, glm(X.assign(P=P)), ["dens", "P"], len(p))
            if P.sum() > 1:                                        # with presence in one county only, P and densP are the same column
                rec(s, S_state, "levels 2021-23, presence moderator", ctl, glm(X.assign(P=P, densP=dens * P)), ["dens", "P", "densP"], len(p))
    years = np.unique(yr); arr = float(p.arrival.iloc[0])
    Yy = np.column_stack([z["Y"][:, yr == t].sum(1) for t in years]); Ey = np.column_stack([z["E"][:, yr == t].sum(1) for t in years])
    L = pd.DataFrame({"place": np.repeat(np.arange(len(p)), len(years)), "year": np.tile(years, len(p)), "y": Yy.ravel(), "e": Ey.ravel()})
    L = L[L.e > 0]
    L = L[L.groupby("place").y.transform("sum") > 0].reset_index(drop=True)   # places with no deaths in any year carry nothing within place
    L["post"] = np.clip(L.year + 1 - arr, 0, 1)
    L["dens_post"] = dens[L.place] * L.post; L["P_post"] = P[L.place] * L.post; L["densP_post"] = dens[L.place] * P[L.place] * L.post
    L["S_post"] = Sv[L.place] * L.post; L["densS_post"] = dens[L.place] * Sv[L.place] * L.post
    FE = pd.concat([pd.get_dummies(L.place, prefix="p", drop_first=True).astype(float), pd.get_dummies(L.year, prefix="y", drop_first=True).astype(float)], axis=1)
    specs = [("change", ["dens_post"])]
    if split:
        specs += [("change, S inside the state", ["dens_post", "S_post", "densS_post"])]
    if 0 < P.sum() < len(P):
        specs += [("change, presence", ["dens_post", "P_post"])]
        if P.sum() > 1:
            specs += [("change, presence moderator", ["dens_post", "P_post", "densP_post"])]
    for design, terms in specs:
        X = pd.concat([L[terms], FE], axis=1); X.insert(0, "const", 1.)
        f = sm.GLM(L.y.to_numpy(float), X, family=sm.families.Poisson(), offset=np.log(L.e.to_numpy(float))).fit(cov_type="cluster", cov_kwds={"groups": L.place.to_numpy()})
        rec(s, S_state, f"{design}, {years.min()}-{years.max()}", "place and year effects", f, terms, len(p))
    print(s, "places", len(p), "S share", round(S_state, 2), "split", split, "outside S", int((Sv == 0).sum()), "with P", int(P.sum()), "years", years.min(), years.max(), flush=True)

o = pd.DataFrame(rows)
o["design_key"] = o.design.str.replace(r", \d{4}-\d{4}$", "", regex=True)
pooled = []
for (dk, ctl, t), x in o.groupby(["design_key", "controls", "term"]):
    for grp, g in (("all", x), ("S", x[x.S >= 0.5]), ("rest", x[x.S < 0.5])):
        if len(g):
            w = 1 / g.se ** 2
            pooled.append(dict(state=f"pooled: {grp}", S=np.nan, design=dk, controls=ctl, term=t, b=(w * g.b).sum() / w.sum(), se=1 / np.sqrt(w.sum()), n=int(g.n.sum()), states=len(g)))
q = pd.DataFrame(pooled)
dif = []
for (dk, ctl, t), x in q.groupby(["design", "controls", "term"]):
    a, r = x[x.state == "pooled: S"], x[x.state == "pooled: rest"]
    if len(a) and len(r):
        dif.append(dict(state="difference: S - rest", S=np.nan, design=dk, controls=ctl, term=t, b=a.b.iloc[0] - r.b.iloc[0],
                        se=np.sqrt(a.se.iloc[0] ** 2 + r.se.iloc[0] ** 2), n=int(a.n.iloc[0] + r.n.iloc[0]), states=int(a.states.iloc[0] + r.states.iloc[0])))
o = pd.concat([o.drop(columns="design_key"), q, pd.DataFrame(dif)], ignore_index=True).assign(z=lambda d: d.b / d.se, pct=lambda d: 100 * (np.exp(d.b) - 1))
o.to_csv(OUT, index=False)
pd.set_option("display.width", 220)
print(o.round(3).to_string(index=False))
