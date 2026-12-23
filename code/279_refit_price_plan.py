"""Prices of press-release buys on the 1947 routes, refitted in Python from the Methods text. Checks code/272.
Separate from code/272: prices are recomputed from the dollars and the amount, counties come from the frame and not from the panel's
layer groups, and the regression is written out (dummies, least squares, county-clustered errors with fixest's small-sample factor).
Then three stress tests: errors clustered by state, each county left out in turn, and planned density shuffled among a state's counties
(999 times). Prints estimates and numbers of buys only.
Usage: python3 code/279_refit_price_plan.py PANEL_CSV FLAGS_CSV COUNTIES_CSV OUT_CSV
COUNTIES_CSV has one row per county and year with the columns fips, year, wpop (population) and urban (urban share)
"""
import sys

import numpy as np
import pandas as pd

panel, flags, counties, out = sys.argv[1:5]
d = pd.read_csv(panel, dtype={"loc_fips": str, "fips": str}, low_memory=False)
x = pd.read_csv(flags)
x = x[(x.bundle == 1) | (x.duplicate == 1)][["key", "tx"]].drop_duplicates()
d = d.merge(x.assign(drop=1), on=["key", "tx"], how="left")
d = d[d["drop"].isna()]
print("buys after repeats and buys that never took place are left out:", len(d))
fr = pd.read_csv(counties, usecols=["fips", "year", "wpop", "urban"]).drop_duplicates(["fips", "year"])
c = fr.groupby("fips").agg(pop=("wpop", "mean"), urban=("urban", "first")).reset_index()
c = c.merge(pd.read_csv("out/plan1947.csv")[["fips", "plan47"]], on="fips", how="left")
d["state"] = d.state.astype(object).where(d.state.notna(), "blank")   # a buy with no state recorded: its own group, as in code/272
d["f"] = pd.to_numeric(d.loc_fips, errors="coerce")
d = d.merge(c, left_on="f", right_on="fips", suffixes=("_p", ""))
d = d[(d.year >= 2010) & ~d.gun_in_sentence.astype(str).eq("True")]
pill = d.unit.eq("pill")
d["amount"] = np.where(pill, d.pills, d.grams)
kind = pd.Series(np.nan, index=d.index, dtype=object)
kind[d.drug.isin(["fentanyl", "heroin and fentanyl"]) & ~pill] = "fentanyl powder"
kind[d.drug.eq("fentanyl") & pill] = "fentanyl pills"
kind[d.drug.eq("heroin") & ~pill] = "heroin"
kind[d.drug.eq("methamphetamine") & ~pill] = "methamphetamine"
kind[d.drug.isin(["cocaine", "crack cocaine"]) & ~pill] = "cocaine"
d["kind"] = kind
d = d[d.kind.notna() & (d.amount > 0) & (d.price_usd > 0)].copy()
d["lp"], d["lq"], d["lpop"] = np.log(d.price_usd / d.amount), np.log(d.amount), np.log(d["pop"])
off = d.component.fillna("").str.extract(r"(USAO - [A-Za-z .]+(?:, (?:Eastern|Western|Northern|Southern|Middle|Central))?)")[0]
d["office"] = off.where(off.notna(), "state " + d.state.astype(str))
d["du"] = d.drug + np.where(d.unit.eq("pill"), " pill", "")
stated = pd.to_numeric(d.usd_per_gram, errors="coerce").where(~d.unit.eq("pill"), pd.to_numeric(d.usd_per_pill, errors="coerce"))
print("largest gap between the recomputed and the panel's log price:", round(float((d.lp - np.log(stated)).abs().max()), 5))


def drop_singletons(z, fx):
    while True:
        k = np.ones(len(z), bool)
        for f in fx:
            k &= z.groupby(f)[f].transform("size").to_numpy() > 1
        if k.all():
            return z
        z = z[k]


def fit(z, fx, clus="fips", plan=None, only_b=False):
    z = drop_singletons(z, fx)
    p = z.plan47.to_numpy() if plan is None else z.fips.map(plan).to_numpy()
    X = np.column_stack([p, z.lq, z.lpop, z.urban])
    F = np.column_stack([pd.get_dummies(z[f]).to_numpy(float) for f in fx])
    Y = np.column_stack([z.lp, X])
    Y = Y - F @ np.linalg.lstsq(F, Y, rcond=None)[0]                 # partial out the fixed effects
    y, W = Y[:, 0], Y[:, 1:]
    XX = np.linalg.pinv(W.T @ W); b = XX @ W.T @ y
    if only_b:
        return b[0]
    e = y - W @ b
    S = pd.DataFrame(W * e[:, None]).groupby(z[clus].to_numpy()).sum().to_numpy()
    # fixed effects nested in the clusters aren't counted (fixest's default); state is nested only when clustering by state
    n, G = len(z), S.shape[0]
    k = W.shape[1] + sum(z[f].nunique() - (1 if i else 0) for i, f in enumerate(fx) if not (z.groupby(f)[clus].nunique().max() and z.groupby(clus)[f].nunique().max() == 1))
    V = XX @ (S.T @ S) @ XX * G / (G - 1) * (n - 1) / (n - k)
    return b[0], np.sqrt(V[0, 0]), n, z.fips.nunique()


rng = np.random.default_rng(20261222)
SETS = {"heroin": ["heroin"], "methamphetamine": ["methamphetamine"], "fentanyl powder": ["fentanyl powder"], "cocaine": ["cocaine"],
        "pooled": ["heroin", "methamphetamine", "fentanyl powder", "fentanyl pills", "cocaine"]}
rows = []
for name, ks in SETS.items():
    z = d[d.kind.isin(ks)]
    extra = ["du"] if len(ks) > 1 else []
    for spec, fx in (("state and year", ["state", "year"]), ("office and year", ["office", "year"])):
        b, s, n, G = fit(z, fx + extra)
        r = dict(drug=name, spec=spec, b=b, se=s, z=b / s, pct=100 * (np.exp(b) - 1), buys=len(z), used=n, counties=z.fips.nunique())
        if spec == "state and year":
            r["z_state_clusters"] = b / fit(z, fx + extra, "state")[1]
            lo = [fit(z[z.fips != f], fx + extra, only_b=True) for f in z.fips.unique()]
            r["loo_min_pct"], r["loo_max_pct"] = 100 * (np.exp(min(lo)) - 1), 100 * (np.exp(max(lo)) - 1)
            u = z.drop_duplicates("fips")[["fips", "state", "plan47"]]
            sim = []
            for _ in range(999):
                q = u.groupby("state").plan47.transform(lambda v: rng.permutation(v.to_numpy()))
                sim.append(fit(z, fx + extra, plan=dict(zip(u.fips, q)), only_b=True))
            r["p_shuffle"] = (1 + sum(abs(v) >= abs(b) for v in sim)) / 1000
        rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(out, index=False)
print(R.round(3).to_string(index=False))
