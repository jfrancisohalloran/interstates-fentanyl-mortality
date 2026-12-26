"""Road-clustering check (section 29b, D): do the main model's
residuals, and county onset years, cluster along roads more than in plain space?

Links, six per county so that every network has the same degree:
  straight line   nearest county centres (county_base.csv cx, cy)
  road            shortest road travel time (out/network.npz T, FAF4 network, symmetrized)
  commuting       largest shares of the county's resident workers who work there (ACS 2011-2015)
  migration       largest shares of the county's in-migrant returns (IRS, years ending 2012-2015)
  social          largest Facebook connectedness (Meta SCI, scaled_sci)
  random          six random counties in the same state (the baseline the state x year FE leave)
plus shared borders (queen contiguity, all neighbours).
Values: (1) Pearson residuals of the main section 17 model (65_model_residuals.R), turned into
normal scores within each year, 2014-2024; linked counties are paired in the same year.
(2) Section 26's onset year minus the state's arrival year, demeaned by state, for counties that
reach onset. The statistic is the correlation of the values at the two ends of each link.
Road against straight line: links among a county's six nearest by road but not by distance
("road only") against the reverse ("straight-line only"). The difference in correlation is
tested by shuffling the two labels within same-state and cross-state links (2,000 draws).
Writes out/network_clustering.csv (statistics only).
Usage (repo root):  python -I code/66_network_clustering.py data/residuals_main.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

R = Path(__file__).resolve().parents[1]
RAW, OUT, MECH = R / "data" / "raw", R / "out", R / "data" / "mechanism_inputs"
K, DRAWS, rng = 6, 2000, np.random.default_rng(20261028)

b = pd.read_csv(OUT / "county_base.csv", usecols=["fips", "st", "cx", "cy"]).sort_values("fips").reset_index(drop=True)
fips = b.fips.to_numpy(); idx = pd.Series(np.arange(len(b)), index=fips); st = b.st.to_numpy()

def top_k(score, k=K):   # score: n x n, larger = closer; self excluded
    s = score.copy(); np.fill_diagonal(s, -np.inf)
    j = np.argpartition(-s, k, axis=1)[:, :k]
    i = np.repeat(np.arange(len(s)), k)
    ok = np.isfinite(s[i, j.ravel()])
    return np.column_stack([i, j.ravel()])[ok]

def top_k_long(df, a, c, w):   # long table of (a, c, weight): the k largest c per a
    d = df[df[a].isin(idx.index) & df[c].isin(idx.index) & (df[a] != df[c])]
    d = d.sort_values([a, w], ascending=[True, False]).groupby(a).head(K)
    return np.column_stack([idx[d[a]].to_numpy(), idx[d[c]].to_numpy()])

L = {}
xy = b[["cx", "cy"]].to_numpy()
L["straight line"] = top_k(-np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1)))
n = np.load(OUT / "network.npz", allow_pickle=True)
T = n["T"].astype(float); T = (T + T.T) / 2
o = idx[n["c_fips"]].to_numpy(); Tn = np.empty_like(T); Tn[np.ix_(o, o)] = T
L["road"] = top_k(-Tn)
L["commuting"] = top_k_long(pd.read_csv(MECH / "commute_shares.csv"), "res_fips", "work_fips", "s")
L["migration"] = top_k_long(pd.read_csv(MECH / "migration_shares.csv"), "dest_fips", "orig_fips", "s")
sci = pd.read_csv(RAW / "sci" / "us_counties.csv", usecols=["user_region", "friend_region", "scaled_sci"])
L["social"] = top_k_long(sci, "user_region", "friend_region", "scaled_sci"); del sci
rnd = []
for s in np.unique(st):
    m = np.flatnonzero(st == s)
    for i in m:
        c = m[m != i]
        rnd += [(i, j) for j in rng.choice(c, size=min(K, len(c)), replace=False)]
L["random, same state"] = np.array(rnd)
q = pd.read_csv(OUT / "neighbours_queen.csv")
q = q[q.i.isin(idx.index) & q.j.isin(idx.index)]
L["shared border (queen)"] = np.column_stack([idx[q.i].to_numpy(), idx[q.j].to_numpy()])

# values: residual normal scores by year (2014-2024), and state-demeaned onset lag
res = pd.read_csv(sys.argv[1])
res = res[res.year.between(2014, 2024) & res.fips.isin(idx.index)].copy()
res["z"] = res.groupby("year").resid.transform(lambda r: stats.norm.ppf((r.rank() - 0.5) / len(r)))
years = sorted(res.year.unique())
Z = np.full((len(years), len(b)), np.nan)
Z[res.year.map({y: k for k, y in enumerate(years)}).to_numpy(), idx[res.fips].to_numpy()] = res.z.to_numpy()

def wonder(file, yrs):
    w = pd.read_csv(MECH / file, sep="\t", dtype=str)
    w = w[w.population != "Missing"].astype({"fips": int, "year": int})
    w = w[w.year.isin(yrs) & w.fips.isin(idx.index)]
    pop = pd.to_numeric(w.population, errors="coerce")   # "Not Available" -> NaN, dropped by pop > 0
    d = pd.to_numeric(w.deaths, errors="coerce").where(w.deaths != "Suppressed", 1)
    return w.assign(rate_lo=d / pop * 1e5)[pop > 0][["fips", "year", "rate_lo"]]
w = pd.concat([wonder("wonder_mcd_synth_t404.tsv", range(2010, 2018)), wonder("wonder_sr_synth_2018_2024.tsv", range(2018, 2025))])
arr = pd.read_csv(OUT / "arrival_dqs.csv").set_index("st").arr_share1
w["arrival"] = (w.fips // 1000).map(arr)
on = w[(w.year >= w.arrival) & (w.rate_lo >= 10)].groupby("fips").year.min()
lag = (on - (on.index // 1000).map(arr).to_numpy()).rename("lag").to_frame()
lag["st"] = lag.index // 1000
lag["v"] = lag.lag - lag.groupby("st").lag.transform("mean")
V = np.full(len(b), np.nan); V[idx[lag.index].to_numpy()] = lag.v.to_numpy()

def edge_sums(E, M):   # per-link sums over years (M: years x counties, or 1 x counties)
    x, y = M[:, E[:, 0]], M[:, E[:, 1]]
    ok = ~(np.isnan(x) | np.isnan(y)); x, y = np.where(ok, x, 0), np.where(ok, y, 0)
    return np.column_stack([ok.sum(0), x.sum(0), y.sum(0), (x * x).sum(0), (y * y).sum(0), (x * y).sum(0)])

def corr(S):
    n, sx, sy, sxx, syy, sxy = S.sum(0)
    return (sxy - sx * sy / n) / np.sqrt((sxx - sx * sx / n) * (syy - sy * sy / n)), int(n)

rows = []
for name, E in L.items():
    rr, nr = corr(edge_sums(E, Z)); ro, no = corr(edge_sums(E, V[None, :]))
    rows.append(dict(comparison="network", links=name, n_links=len(E), cross_state=(st[E[:, 0]] != st[E[:, 1]]).mean(),
                     resid_corr=rr, resid_pairs=nr, onset_corr=ro, onset_pairs=no))

# road only against straight-line only, permuting the labels within same-state and cross-state links
key = lambda E: set(map(tuple, E))
ro_, so_ = key(L["road"]) - key(L["straight line"]), key(L["straight line"]) - key(L["road"])
E = np.array(sorted(ro_) + sorted(so_)); lab = np.r_[np.ones(len(ro_), bool), np.zeros(len(so_), bool)]
cross = st[E[:, 0]] != st[E[:, 1]]
for vname, M in (("resid", Z), ("onset", V[None, :])):
    S = edge_sums(E, M)
    d0 = corr(S[lab])[0] - corr(S[~lab])[0]
    null = np.empty(DRAWS)
    for k in range(DRAWS):
        p = lab.copy()
        for g in (cross, ~cross):
            p[g] = rng.permutation(lab[g])
        null[k] = corr(S[p])[0] - corr(S[~p])[0]
    rows.append(dict(comparison="road only minus straight-line only", links=vname, n_links=len(E),
                     cross_state=cross.mean(), road_only=len(ro_), straight_only=len(so_),
                     corr_road_only=corr(S[lab])[0], corr_straight_only=corr(S[~lab])[0],
                     diff=d0, perm_p_one_sided=(null >= d0).mean()))
out = pd.DataFrame(rows)
out.to_csv(OUT / "network_clustering.csv", index=False)
pd.set_option("display.width", 220, "display.max_columns", 20)
print("residual county-years:", int(np.isfinite(Z).sum()), "| counties with onset:", int(np.isfinite(V).sum()))
print(out.round(4).to_string(index=False))
