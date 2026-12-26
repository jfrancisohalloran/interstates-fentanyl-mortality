"""Do the paper's standard errors hold when nearby places may share errors? (Supplement, Section S6)

The national models cluster their errors by state, which treats counties in different states as independent. The models of the unsuppressed
counts treat every place as independent. A drug market can cross a state line or a county line, so nearby places may share errors. Each place
adds something to the error of an estimate, its contribution, and the printed variance is the sum of the squared contributions, added up by
state first where the model clusters by state. Here the products of different places' contributions enter as well, with a weight that falls
from one at distance zero to zero at a cutoff:
  national      the models of code/290, and take-off at 25% and 50% of a county's own peak (code/127, 260 and 262). Counties of one state share
                errors in full, as now, and counties of different states with the weight, at cutoffs of 150, 300, 500 and 800 km
  unsuppressed  the 2021-2023 death rates of code/107, on interstate density and on the 1947 plan, and the rise after arrival of code/225. Any
                two places of one source share errors with the weight, at 50 to 200 km for counties, 15 to 60 km for Connecticut's towns and
                5 to 20 km for ZIP areas. The pools keep the printed weights
  drugs         fentanyl's rise on the 1947 routes less another drug's (code/281, each state left out in turn). The shifts of two states are
                multiplied with the weight, at 400, 600, 800 and 1,200 km between the states' centres of population
Each row of the output gives the printed standard error, the four with shared errors, the largest of the five and the 95% interval at the
largest. The column chance gives every state a random sign, or every place where the model treats places as independent. That keeps what the
places of one state share and breaks what states share. It is the share of 9,999 such draws in which the largest addition is at least as large
as the real one.
The robust errors of the 2021-2023 death rates (HC0) have no factor for small samples. The columns b_corrected and se_corrected give each of
those estimates with the usual factor n / (n - k), which makes the errors HC1, and the pools with weights from the corrected errors.
The simulated worlds of code/80 draw each county on its own, so they hold no error that states share. Where the results of code/253 and
code/266 are there, a second table asks how many simulated estimates would reach the real one if each also carried the variance that sharing
adds: the simulated values are stretched about the mean of their world.

Distances are great-circle distances between the counties' 2010 centres of population (Census Bureau, cenpop2010.txt), and between the centres
of code/289 for towns and ZIP areas. Holds and prints estimates only, never counts.
Usage (paper folder), after code/107, 225, 281 and 290:
  python3 -I code/291_shared_errors.py CONTRIBUTIONS_DIR CENPOP_TXT CENCOUNTS_CSV
Writes out/halfyear/shared_errors.csv and out/halfyear/shared_errors_simulations.csv.
"""
import contextlib
import importlib.util
import io
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
H = ROOT / "out" / "halfyear"
FOLDER, CENPOP, CENCOUNTS = sys.argv[1:4]
STATES, SIX, ZIPS = ["TN", "VA", "WI", "KY", "MN", "MD", "CT"], ["TN", "VA", "WI", "KY", "MN", "MD"], ["Cook", "SanDiego", "Milwaukee"]
FAR, NEAR = (150, 300, 500, 800), {**{s: (50, 100, 150, 200) for s in SIX}, "CT": (15, 30, 45, 60), **{s: (5, 10, 15, 20) for s in ZIPS}}
cp = pd.read_csv(CENPOP, dtype={"STATEFP": str, "COUNTYFP": str}, encoding="latin-1")
cp.columns = [c.lstrip("\ufeff\xef\xbb\xbf") for c in cp.columns]
cp = cp.assign(fips=(cp.STATEFP + cp.COUNTYFP).astype(int), st=cp.STATEFP.astype(int)).set_index("fips")
pc = pd.read_csv(ROOT / "out" / "place_centres.csv", dtype={"place": str})
SIGNS = np.random.default_rng(20261225).choice([-1., 1.], size=(9999, 400))


def km(lat, lon):
    """great-circle distances between all pairs, in km"""
    la, lo = np.radians(np.asarray(lat, float)), np.radians(np.asarray(lon, float))
    assert np.isfinite(la).all() and np.isfinite(lo).all()
    h = np.sin((la[:, None] - la) / 2) ** 2 + np.cos(la)[:, None] * np.cos(la) * np.sin((lo[:, None] - lo) / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def between(fips):
    q = cp.reindex(np.asarray(fips, int))
    return km(q.LATITUDE, q.LONGITUDE)


def errors(v, D, group, cutoffs, factor=1.0):
    """The standard error with errors shared in full inside a group and not at all between groups, then with the weight between groups at each cutoff; and the chance."""
    code, names = pd.factorize(np.asarray(group), sort=True)
    T = np.eye(len(names))[code] * np.asarray(v, float)[:, None]
    own, se, most, real = float((T.sum(0) ** 2).sum()), [], np.full(len(SIGNS), -np.inf), -np.inf
    e = SIGNS[:, :len(names)]
    for C in cutoffs:
        M = T.T @ np.clip(1 - D / C, 0, None) @ T
        np.fill_diagonal(M, 0)
        se.append(np.sqrt(factor * max(own + M.sum(), 0)))
        most, real = np.maximum(most, ((e @ M) * e).sum(1)), max(real, M.sum())
    return np.sqrt(factor * own), se, (1 + (most >= real).sum()) / (1 + len(SIGNS))


rows = []


def add(part, model, places, b, se, near, cutoffs, chance=np.nan, largest=None, corrected=(np.nan, np.nan)):
    top = max([se, *near]) if largest is None else largest
    rows.append(dict(part=part, model=model, places=places, b=b, se=se, **{f"se_{i + 1}": x for i, x in enumerate(near)}, cutoffs_km="; ".join(map(str, cutoffs)),
                     largest=top, grows=top / se, low=b - 1.96 * top, high=b + 1.96 * top, chance=chance, b_corrected=corrected[0], se_corrected=corrected[1]))


# national models
resid, pairs = {}, {}
for f in sorted(Path(FOLDER).glob("model_*.csv")):
    d = pd.read_csv(f); r = d.iloc[0]
    se, near, chance = errors(d.contribution, between(d.fips), d.st, FAR, r.factor)
    assert abs(se / r.se - 1) < 1e-8, r.model
    add("national", r.model, len(d), r.b, se, near, FAR, chance)
    k = d[d.years >= 3]; z = ((k.residual - k.residual.mean()) / k.residual.std()).to_numpy(); D = between(k.fips)
    up = np.triu(np.ones(D.shape, bool), 1) & (k.st.to_numpy()[:, None] != k.st.to_numpy()); zz = np.outer(z, z)
    resid[r.model] = {f"{lo}-{hi} km": zz[up & (D >= lo) & (D < hi)].mean() for lo, hi in ((0, 75), (75, 150), (150, 300), (300, 500))}
    pairs[r.model] = int((up & (D < 75)).sum())

# take-off: the regressions of code/260 and code/262, on code/127's dates
spec = importlib.util.spec_from_file_location("p", ROOT / "code" / "260_timing_pop1950.py")
p = importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
W = p.load_wonder(); fips = pd.Series(W["fips"])
cc = pd.read_csv(CENCOUNTS, dtype={"fips": str})
cc = cc[~cc.fips.str.endswith("000") & ~cc.fips.str.contains(r"\.")].assign(fips=lambda d: d.fips.astype(int)).set_index("fips")
p50 = pd.to_numeric(fips.replace(p.RECODE).map(cc.pop1950), errors="coerce").to_numpy(float)
now, then, roads = np.log(W["pop"]), np.log(np.where(p50 > 0, p50, np.nan)), W["interstate"]
plan = fips.map(pd.read_csv(ROOT / "out" / "plan1947.csv").set_index("fips").plan47).to_numpy(float)
for q in (.25, .5):
    when = p.tv.timing(W, q, 10)[0]
    for name, x in (("interstate density, present size", (roads, now)), ("interstate density, 1950 size", (roads, then)), ("1947 plan, 1950 size", (plan, then))):
        k = np.isfinite(when) & np.isfinite(np.column_stack(x)).all(1); st = W["g"][k]
        inside = lambda v: v[k] - pd.Series(v[k]).groupby(st).transform("mean").to_numpy()
        y, X = inside(when), np.column_stack([inside(v) for v in x])
        A = np.linalg.inv(X.T @ X); b = A @ X.T @ y
        se, near, chance = errors(((X * (y - X @ b)[:, None]) @ A)[:, 0], between(fips[k]), st, FAR)
        add("timing", f"take-off at {q:.0%} of peak, {name}", int(k.sum()), b[0], se, near, FAR, chance)


# unsuppressed counts: the scripts behind the printed estimates run up to their pooling, and each fit is kept
def fits(script, end, line, keep, **env):
    t = (ROOT / "code" / script).read_text(encoding="utf-8")
    assert t.count(end) == 1 and t.count(line) == 1, script
    os.environ.update(env); out = []
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(t.split(end)[0].replace(line, keep + line), script, "exec"), {"__name__": "kept", "__file__": str(ROOT / "code" / script), "KEEP": out})
    for v in env:
        del os.environ[v]
    return out


CONTROLS = {"none": "no controls", "prior": "earlier drug deaths", "prior+more": "earlier drug deaths and all controls", "prior+more+highway": "all controls and the placebo road",
            "prior+more+1950": "all controls, 1950 size and growth", "controls": "year slopes on controls"}
one = "        rows.append(dict(source=s, controls=ctl, b=m.params[1]"
two = '        rows.append(dict(source=s, controls=ctl, b=f.params["dens_post"]'
one_keep = "        KEEP.append((s, ctl, p.place.to_numpy(), m, 1))\n"
two_keep = '        KEEP.append((s, ctl, p.place.to_numpy()[Lk.place.to_numpy()], f, list(Xk.columns).index("dens_post")))\n'
for part, pools, kept in (
        ("2021-2023 death rate, interstate density", {"seven states": STATES, "ZIP areas": ZIPS}, fits("107_unsup_late_levels.py", "r = pd.DataFrame(rows)\nfor name", one, one_keep)),
        ("2021-2023 death rate, 1947 plan", {"six states": SIX}, fits("107_unsup_late_levels.py", "r = pd.DataFrame(rows)\nfor name", one, one_keep, PLAN_1947=str(Path(CENCOUNTS).resolve()))),
        ("rise after arrival, interstate density", {"seven states": STATES, "ZIP areas": ZIPS}, fits("225_unsup_change.py", "r = pd.DataFrame(rows)\nfor name", two, two_keep))):
    done = {}
    for s, ctl, place, m, j in kept:
        if s not in NEAR:                                    # Indiana's laboratory counts are not deaths
            continue
        v = pd.Series((np.asarray(m.model.exog) * np.asarray(m.resid_response)[:, None]) @ np.asarray(m.normalized_cov_params)[:, j]).groupby(place).sum()
        n, x = m.model.exog.shape; g = len(v); b, printed = np.asarray(m.params)[j], np.asarray(m.bse)[j]
        factor = g / (g - 1) * (n - 1) / (n - x) if n > g else 1.   # errors clustered by place have the usual factor, and HC0 has none
        q = pc[pc.source == s].set_index("place").reindex(v.index) if s in ("CT", *ZIPS) else None
        se, near, chance = errors(v, between(v.index) if q is None else km(q.lat, q.lon), v.index, NEAR[s], factor)
        assert abs(se / printed - 1) < 1e-4, (part, s, ctl, se, printed)   # the fits stop a hair short of their maximum
        full = se if n > g else se * np.sqrt(n / (n - x))
        done[s, ctl] = (g, b, se, near, full)
        add("unsuppressed", f"{part}, {CONTROLS[ctl]}, {s}", g, b, se, near, NEAR[s], chance, corrected=(b, full))
    for pool, members in pools.items():
        for ctl in dict.fromkeys(c for _, c in done):
            z = [done[s, ctl] for s in members if (s, ctl) in done]
            if len(z) < 2:
                continue
            w = np.array([x[2] ** -2 for x in z]); mix = lambda e: np.sqrt((w ** 2 * np.asarray(e) ** 2).sum()) / w.sum()
            u = np.array([x[4] ** -2 for x in z])
            add("unsuppressed", f"{part}, {CONTROLS[ctl]}, {pool} pooled", sum(x[0] for x in z), (w * [x[1] for x in z]).sum() / w.sum(), mix([x[2] for x in z]),
                [mix([x[3][i] for x in z]) for i in range(4)], ("first", "second", "third", "fourth"), largest=mix([max(x[2], *x[3]) for x in z]),
                corrected=((u * [x[1] for x in z]).sum() / u.sum(), u.sum() ** -.5))

# fentanyl less another drug on the 1947 routes, each state left out in turn
z = {w: pd.read_csv(H / f"plan_states_{w}.csv").set_index("left_out").b for w in ("fent", "stim", "heroin")}
centre = cp.groupby("st")[["LATITUDE", "LONGITUDE", "POPULATION"]].apply(lambda d: pd.Series({c: np.average(d[c], weights=d.POPULATION) for c in ("LATITUDE", "LONGITUDE")}))
for name, d in (("fentanyl", z["fent"]), ("fentanyl less psychostimulants", z["fent"] - z["stim"]), ("fentanyl less heroin without fentanyl", z["fent"] - z["heroin"])):
    v = d.drop(0) - d.drop(0).mean(); q = centre.loc[v.index]; G = len(v)
    se, near, chance = errors(v, km(q.LATITUDE, q.LONGITUDE), v.index, (400, 600, 800, 1200), (G - 1) / G)
    add("drugs", f"{name}, 1947 plan, first appearance, three controls", G, d[0], se, near, (400, 600, 800, 1200), chance)

R = pd.DataFrame(rows)
R.to_csv(H / "shared_errors.csv", index=False, float_format="%.6g")
pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 100); pd.set_option("display.max_rows", 200)
print(R[R.part.ne("unsuppressed") | R.model.str.endswith("pooled")].drop(columns=["part", "cutoffs_km"]).round(4).to_string(index=False))
print("\nmean product of standardized residuals after arrival, counties of different states, by distance between them:")
print(pd.DataFrame(resid).T.assign(pairs_within_75_km=pd.Series(pairs)).round(3).to_string())

# the zero-effect simulations, if they are there
CASES = (("gradient_timing_null.csv", "p1_main", "interstate density, 1% date"), ("gradient_timing_null.csv", "p05_main", "interstate density, first appearance"),
         ("plan_height_null_p05.csv", "plan_main", "1947 plan, first appearance"), ("plan_height_null_p05.csv", "plan_all", "1947 plan, first appearance, three controls"),
         ("plan_height_null.csv", "plan_main", "1947 plan, 1% date"), ("plan_height_null.csv", "plan_all", "1947 plan, 1% date, three controls"))
sim = []
for file, col, model in CASES:
    r = R[R.model == model]
    if not (H / file).exists() or r.empty:
        continue
    r = r.iloc[0]; d = pd.read_csv(H / file, keep_default_na=False, na_values=[""])      # one world is named null
    more = r.largest ** 2 - r.se ** 2; g = d.groupby("world")[col]
    wide = g.transform("mean") + (d[col] - g.transform("mean")) * np.sqrt(1 + more / g.transform("std") ** 2)
    clears = lambda v: sum(r.b > v[d.world == w].quantile(.95) for w in d.world.unique())
    sim.append(dict(model=model, b=r.b, simulations=len(d), sd=d[col].std(), sd_shared=np.sqrt(d[col].var() + more), reach=int((d[col] >= r.b).sum()), reach_shared=int((wide >= r.b).sum()),
                    worlds=d.world.nunique(), cleared=clears(d[col]), cleared_shared=clears(wide)))
if sim:
    sim = pd.DataFrame(sim); sim.to_csv(H / "shared_errors_simulations.csv", index=False, float_format="%.6g")
    print("\nthe zero-effect simulations, as they are and with the variance that sharing adds:"); print(sim.round(4).to_string(index=False))
