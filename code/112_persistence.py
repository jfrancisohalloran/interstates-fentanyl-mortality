"""Test 2 (SCOPING_theory_tests.md): once fentanyl reached a county, did its local market persist, and does persistence depend
on interstate access (market reach) or on social ties to counties already hit (re-seeding)?

Panel: the clean county fentanyl series in data/unsup/ (Tennessee, Virginia, Wisconsin, Kentucky, Minnesota, Maryland;
a hidden count of 1-4 still means at least one death). A county's onset is its first year with a fentanyl death at or
after its state's arrival year; each later year is present (one or more deaths) or absent. Kentucky's missing 2019-2020
break its chains.
Two transitions, each a logistic regression with year and state effects and SEs clustered by county:
  fade-out  present one year, absent the next;
  re-entry  absent one year, present the next.
Covariates (standardised): log population; the county's level (log of its mean deaths per post-onset year, so that
small-count noise is not read as a market dying); interstate density (national SD units, as in Table 1); social
proximity (Kuchler et al.: the SCI-weighted share of the county's ties to counties with a fentanyl death the year before,
from WONDER's presence map; not weighted by population, so it does not load on big counties); road exposure (the
population-weighted road network of 69_effective_distance.py, the same share); and urbanicity (frame.csv's urban and
population density).
Market reach predicts less fade-out and more re-entry where interstate density is high; re-seeding predicts more re-entry
where social proximity is high; noise alone predicts that only the level matters.
Modes:
  build                         writes data/unsup/persist.csv (panel and covariates)
  real OUT_CSV                  the fits on the real data
  sim OUT_CSV WORLD REPS SEED   synthetic presence on the real counties, onsets and covariates (worlds: poisson, ccs,
                                market, contagion, urban), the same fits
  margins OUT_CSV               where the interstate effect lives: presence against deaths when present
Usage (repo root):  python -I code/112_persistence.py build
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
D, MECH = ROOT / "data" / "unsup", ROOT / "data" / "swan_mech"
SRC = ["TN", "VA", "WI", "KY", "MN", "MD"]
COV = ["level", "lpop", "interstate", "social", "road", "urban", "popdens"]


def build():
    p = pd.read_csv(D / "places.csv", dtype={"place": str}); a = pd.read_csv(D / "annual.csv", dtype={"place": str})
    p = p[p.source.isin(SRC) & (p["pop"] > 0)]
    a = a[a.source.isin(SRC)].merge(p[["source", "place", "state", "arrival", "pop", "density"]], on=["source", "place"])
    a = a.rename(columns={"density": "interstate"})   # counties: frame.csv's interstate density, national SD units
    # national presence map (WONDER fentanyl by residence: suppressed counts are 1-9, so present)
    w = pd.concat([pd.read_csv(MECH / f, sep="\t", dtype=str) for f in ("wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv")])
    w = w[w.population != "Missing"].assign(fips=lambda d: d.fips.astype(int), year=lambda d: d.year.astype(int),
                                             pres=lambda d: (d.deaths != "0").astype(float)).drop_duplicates(["fips", "year"])
    z = dict(np.load(ROOT / "data" / "spread" / "sim_networks.npz"))
    fips = z["fips"]; n = len(fips); ix = pd.Series(np.arange(n), index=fips)
    from scipy import sparse
    road = sparse.csr_matrix((z["road_data"], z["road_indices"], z["road_indptr"]), shape=(n, n))
    sci = pd.read_csv(ROOT / "data" / "raw" / "sci" / "us_counties.csv", usecols=["user_region", "friend_region", "scaled_sci"])
    sci = sci[sci.user_region.isin(ix.index) & sci.friend_region.isin(ix.index) & (sci.user_region != sci.friend_region)]
    S = sparse.csr_matrix((sci.scaled_sci.to_numpy(float), (ix[sci.user_region].to_numpy(), ix[sci.friend_region].to_numpy())), shape=(n, n))
    rs = np.asarray(S.sum(1)).ravel(); S = sparse.diags(np.where(rs > 0, 1 / np.maximum(rs, 1e-300), 0)) @ S
    pres = w.pivot_table(index="fips", columns="year", values="pres").reindex(index=fips).fillna(0)
    soc = pd.DataFrame(S @ pres.to_numpy(), index=fips, columns=pres.columns)
    rd = pd.DataFrame(road @ pres.to_numpy(), index=fips, columns=pres.columns)
    fr = pd.read_csv(MECH / "frame.csv", usecols=["fips", "urban", "density"]).drop_duplicates("fips").set_index("fips")
    a = a.assign(fips=a.place.astype(int), present=(a.lo >= 1).astype(int), v=(a.lo + a.hi) / 2)
    a = a.sort_values(["source", "place", "year"])
    on = a[(a.present == 1) & (a.year >= np.floor(a.arrival))].groupby("place").year.min().rename("onset")
    a = a.merge(on, on="place")
    post = a[a.year > a.onset].copy()
    post["level"] = np.log(post.groupby("place").v.transform("mean") + .5)
    prev = a.set_index(["place", "year"]).present
    post["prev"] = [prev.get((pl, y - 1), np.nan) for pl, y in zip(post.place, post.year)]   # NaN across Kentucky's gap
    get = lambda m, f, y: m.at[f, y] if (f in m.index and y in m.columns) else np.nan
    post["social"] = [get(soc, f, y - 1) for f, y in zip(post.fips, post.year)]
    post["road"] = [get(rd, f, y - 1) for f, y in zip(post.fips, post.year)]
    post["urban"], post["popdens"] = post.fips.map(fr.urban), post.fips.map(fr.density)
    post["lpop"] = np.log(post["pop"])
    out = post.dropna(subset=["prev", "social", "road", "urban"])[["source", "place", "state", "year", "onset", "present", "prev", "v", "pop"] + COV]
    out.to_csv(D / "persist.csv", index=False)
    print(f"{out.place.nunique()} counties, {len(out)} post-onset years; absent share {1 - out.present.mean():.2f}; "
          f"fade-out rows {int((out.prev == 1).sum())}, re-entry rows {int((out.prev == 0).sum())}")
    print(out.groupby("source").agg(counties=("place", "nunique"), years=("year", "size"), absent=("present", lambda v: 1 - v.mean())).round(2).to_string())


def logit(y, X, cl, it=60):
    """Logistic regression (Newton, tiny ridge); coefficients and SEs clustered on cl."""
    b = np.zeros(X.shape[1]); R = 1e-6 * np.eye(X.shape[1])
    for _ in range(it):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
        H = X.T @ ((p * (1 - p))[:, None] * X) + R
        step = np.linalg.solve(H, X.T @ (y - p) - R @ b); b += step
        if np.max(np.abs(step)) < 1e-8:
            break
    p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
    A = np.linalg.inv(H); g = X * (y - p)[:, None]
    G = pd.DataFrame(g).groupby(cl).sum().to_numpy()
    return b, np.sqrt(np.diag(A @ (G.T @ G) @ A))


def fit(d, present):
    """z of each covariate in the fade-out and re-entry models."""
    out = {}
    Zc = (d[COV] - d[COV].mean()) / d[COV].std()
    dummies = pd.get_dummies(d.year.astype(str), prefix="y", drop_first=True).join(
        pd.get_dummies(d.state.astype(str), prefix="s", drop_first=True)).astype(float)
    X = np.column_stack([np.ones(len(d)), Zc.to_numpy(), dummies.to_numpy()])
    for name, rows, y in (("fade", d.prev.to_numpy() == 1, 1 - present), ("reentry", d.prev.to_numpy() == 0, present)):
        b, se = logit(y[rows].astype(float), X[rows], d.place.to_numpy()[rows])
        out.update({f"{name}_{c}": b[1 + i] / se[1 + i] for i, c in enumerate(COV)})
        out[f"{name}_n"] = int(rows.sum())
    return out


def real(out):
    d = pd.read_csv(D / "persist.csv", dtype={"place": str})
    r = fit(d, d.present.to_numpy())
    pd.DataFrame([r]).to_csv(out, index=False)
    for m in ("fade", "reentry"):
        print(m, f"(n = {r[m + '_n']}):", {c: round(r[f"{m}_{c}"], 2) for c in COV})


def sim(out, world, reps, seed):
    """Presence drawn on the real counties: an on/off market (fade-out and re-entry hazards by world) times Poisson
    deaths at a level that rises over the two years after onset; the onsets, populations and covariates are the real ones.
    Hazards (logit, per year): fade-out -2.8 - 0.8 z(log pop), re-entry 1.0 + 0.5 z(log pop), tuned to the real absent
    share (17%) and number of re-entry chances; market adds -0.5 (fade-out) and +0.5 (re-entry) per SD of interstate
    density, contagion +0.6 per SD of social proximity to re-entry, urban the same as market on frame.csv's urbanicity;
    ccs only the size terms; poisson none (the market never fades, so only small counts make absences)."""
    rng = np.random.default_rng(seed)
    d = pd.read_csv(D / "persist.csv", dtype={"place": str}).sort_values(["place", "year"]).reset_index(drop=True)
    zs = lambda v: (v - v.mean()) / v.std()
    zc = {c: zs(d[c]).to_numpy() for c in ("lpop", "interstate", "social", "urban")}
    F = -2.8 - .8 * zc["lpop"] - .5 * zc["interstate"] * (world == "market") - .5 * zc["urban"] * (world == "urban")
    R = 1.0 + .5 * zc["lpop"] + .5 * zc["interstate"] * (world == "market") + .6 * zc["social"] * (world == "contagion") \
        + .5 * zc["urban"] * (world == "urban")
    pf, pr = 1 / (1 + np.exp(-F)), 1 / (1 + np.exp(-R))
    first = d.groupby("place").cumcount().to_numpy() == 0
    rows = []
    for r in range(reps):
        rate = pd.Series(np.exp(rng.normal(np.log(15), .7, d.place.nunique())), index=d.place.unique())[d.place].to_numpy()
        lam = rate * d["pop"].to_numpy() / 1e5 * np.minimum(1, .35 + .3 * (d.year - d.onset).to_numpy())
        on, u = np.ones(len(d)), rng.random(len(d))
        if world != "poisson":
            for i in range(len(d)):   # the onset year itself is present, so each county starts on
                was_on = 1. if first[i] else on[i - 1]
                on[i] = float(u[i] >= pf[i]) if was_on else float(u[i] < pr[i])
        cnt = rng.poisson(lam) * on
        present = (cnt > 0).astype(int)
        dd = d.copy(); dd["prev"] = np.where(first, 1, np.r_[1, present[:-1]])
        dd["level"] = np.log(pd.Series(cnt).groupby(dd.place.to_numpy()).transform("mean").to_numpy() + .5)
        rows.append(dict(world=world, rep=r, absent=1 - present.mean(), **fit(dd, present)))
    pd.DataFrame(rows).to_csv(out, index=False)


def margins(out):
    """Where the interstate effect lives in the post-onset years: whether a county has any fentanyl death (presence,
    logit) and how many when it has some (log deaths, OLS), against the total (Poisson on deaths); each on interstate
    density with log population, the prior drug-death rate of 105_unsup_baseline.py (Virginia's from WONDER's
    2010-2013 overdoses), urbanicity, population density, and year and state effects; SEs clustered by county."""
    import importlib.util
    import statsmodels.api as sm
    spec = importlib.util.spec_from_file_location("bl", ROOT / "code" / "105_unsup_baseline.py")
    bl = importlib.util.module_from_spec(spec); spec.loader.exec_module(bl)
    wo = pd.read_csv(ROOT / "data" / "wonder_ucd_od_county_year.tsv", sep="	", dtype=str)
    wo = wo[wo.fips.str.startswith("51") & wo.year.astype(int).between(2010, 2013)]
    bl.before["VA"] = wo.assign(place=wo.fips.astype(int).replace({51515: 51019}).astype(str), d=pd.to_numeric(wo.deaths, errors="coerce").fillna(5),
                                year=wo.year.astype(int)).groupby(["place", "year"]).d.sum()
    d = pd.read_csv(D / "persist.csv", dtype={"place": str})
    pl = pd.read_csv(D / "places.csv", dtype={"place": str}).set_index(["source", "place"])
    prior = {}
    for s in SRC:
        arr = pl.loc[s].arrival.iloc[0]; b = bl.before[s]
        b = b[b.index.get_level_values("year") + 1 <= arr]
        rate = b.groupby(level=0).sum() / b.groupby(level=0).size()   # deaths a year before arrival
        prior.update({(s, k): v for k, v in rate.items()})
    d["prior"] = np.log1p([prior.get((s, k), np.nan) / pp * 1e5 for s, k, pp in zip(d.source, d.place, d["pop"])])
    d = d.dropna(subset=["prior"])
    X0 = d[["interstate", "lpop", "prior", "urban", "popdens"]]
    X0 = (X0 - X0.mean()) / X0.std()
    fe = pd.get_dummies(d.year.astype(str), prefix="y", drop_first=True).join(pd.get_dummies(d.state.astype(str), prefix="s", drop_first=True)).astype(float)
    X = sm.add_constant(pd.concat([X0, fe], axis=1))
    cl = {"groups": pd.factorize(d.place)[0]}
    res = {}
    m = sm.GLM(d.v, X, family=sm.families.Poisson(), offset=np.log(d["pop"] / 1e5)).fit(cov_type="cluster", cov_kwds=cl)
    res["total (Poisson on deaths)"] = (m.params.interstate, m.bse.interstate)
    m = sm.GLM(d.present, X, family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds=cl)
    res["presence (logit)"] = (m.params.interstate, m.bse.interstate)
    k = d.present.to_numpy() == 1
    m = sm.OLS(np.log(d.v[k]) - np.log(d["pop"][k] / 1e5), X[k]).fit(cov_type="cluster", cov_kwds={"groups": cl["groups"][k]})
    res["deaths when present (log rate, OLS)"] = (m.params.interstate, m.bse.interstate)
    r = pd.DataFrame([dict(margin=k_, b=b, se=se, z=b / se) for k_, (b, se) in res.items()])
    r.to_csv(out, index=False)
    print(f"{d.place.nunique()} counties, {len(d)} post-onset years; per SD of interstate density:")
    print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "build":
        build()
    elif a[0] == "real":
        real(a[1])
    elif a[0] == "margins":
        margins(a[1])
    else:
        sim(a[1], a[2], int(a[3]), int(a[4]))
