"""Test 1's follow-up (SCOPING_theory_tests.md): is "mail first" the mail-order channel, or the eastern wave out of New
York? Two of the six USPS international service centres (Newark, JFK) sit in New York, so in the East mail access and
nearness to the wave's origin are the same thing. The other four (Chicago, Miami, Los Angeles, San Francisco) are not.

Per county (counties of 20,000+, data/spread/counties.csv), from the road travel times of T.bin:
  mail_far  log travel time to the nearest of the four non-New York centres;
  nyc       log travel time to the nearest New York City borough (the origin of section 29's eastern wave);
  hub       log travel time to the nearest of NDIC's 15 primary heroin markets (all four centres sit in big markets);
each standardised and signed so that higher means nearer (mail_far is renamed mail).
Model: a discrete-time logit of the size-robust onset (onset13r, 85_onsets.py; 2014-2024) on mail, nyc and hub, with log
population (linear and in deciles, since the onset rule needs a shown count of 10 or more and so depends steeply on
size), urbanicity, state effects and years since the state's arrival date (-3 to 8, in place of calendar years, so each
state keeps its own timeline); SEs clustered by state. The mail-order theory predicts a positive mail
term with nyc held fixed; the eastern wave predicts nyc and not mail.
Modes:
  real OUT_CSV
  sim OUT_CSV WORLD REPS SEED   onsets drawn with 110_spread_sim.py's arrival seeding times exp(0.5 x z), z the world's
                                nearness (mail: to any of the six centres; wave: to New York; hub: to a heroin market;
                                size: log population; null: none), observed through WONDER's suppression and the
                                size-robust rule; the same model
Design check (2026-11-02): with WONDER's suppression the size-robust onset (a shown count of 10 or more) can't detect a
seeding hazard 0.5 x higher per SD of nearness: simulated z stays near zero in the mail and wave worlds once size is in
deciles. So this national test was not used, and the separation was done in Florida instead (119_florida_mail_wave.py).
Usage (repo root):  python -I code/118_mail_vs_wave.py real out/halfyear/mail_vs_wave.csv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("sim110", ROOT / "code" / "110_spread_sim.py")
s110 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s110)
SP, MECH = ROOT / "data" / "spread", ROOT / "data" / "swan_mech"
CENTRES_FAR, CENTRES_NY = [6037, 6081, 12086, 17031], [34013, 36081]
NYC = [36005, 36047, 36061, 36081, 36085]


def covariates():
    c = pd.read_csv(SP / "counties.csv"); n = len(c)
    T = np.fromfile(SP / "T.bin", dtype=np.float32).reshape(n, n)
    ix = pd.Series(np.arange(n), index=c.fips)
    near = lambda f: np.min(T[:, ix[f].to_numpy()], axis=1)
    z = lambda v: -(np.log1p(v) - np.log1p(v).mean()) / np.log1p(v).std()   # nearer is higher
    fr = pd.read_csv(MECH / "frame.csv", usecols=["fips", "urban"]).drop_duplicates("fips").set_index("fips")
    arr = pd.read_csv(MECH / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist
    return pd.DataFrame({"fips": c.fips, "st": c.st, "arrival": c.st.map(arr).to_numpy(float), "pop": c.pop2013.astype(float), "mail": z(near(CENTRES_FAR)),
                         "mail_all": z(near(CENTRES_FAR + CENTRES_NY)), "nyc": z(near(NYC)), "hub": z(np.min(T[:, np.flatnonzero(c.hub == 1)], axis=1)),
                         "urban": c.fips.map(fr.urban).fillna(0).to_numpy()})


def hazard(cov, onset):
    """Discrete-time logit of onset on mail, nyc and hub (plus log population, urbanicity, state and year effects)."""
    k = cov["pop"].to_numpy() >= 20000
    rows = []
    for t in range(2014, 2025):
        risk = k & (onset >= t)
        rows.append(pd.DataFrame({"t": t, "et": np.clip(np.floor(t + .5 - cov.arrival.to_numpy()[risk]), -3, 8),
                                  "event": (onset[risk] == t).astype(float), "st": cov.st[risk].to_numpy(),
                                  **{v: cov[v].to_numpy()[risk] for v in ("mail", "nyc", "hub", "urban")},
                                  "lpop": np.log(cov["pop"].to_numpy()[risk])}))
    d = pd.concat(rows, ignore_index=True)
    Z = d[["mail", "nyc", "hub", "lpop", "urban"]]; Z = (Z - Z.mean()) / Z.std()
    dec = pd.qcut(d.lpop, 10, labels=False, duplicates="drop").astype(str)   # size in deciles: the onset rule's threshold is steep
    D = pd.get_dummies(d.et.astype(int).astype(str), prefix="e", drop_first=True).join(
        pd.get_dummies(d.st.astype(str), prefix="s", drop_first=True)).join(pd.get_dummies(dec, prefix="p", drop_first=True)).astype(float)
    X = np.column_stack([np.ones(len(d)), Z.to_numpy(), D.to_numpy()])
    b = np.zeros(X.shape[1]); R = 1e-6 * np.eye(X.shape[1])
    for _ in range(60):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
        H = X.T @ ((p * (1 - p))[:, None] * X) + R
        step = np.linalg.solve(H, X.T @ (d.event.to_numpy() - p) - R @ b); b += step
        if np.max(np.abs(step)) < 1e-8:
            break
    p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
    A = np.linalg.inv(H); G = pd.DataFrame(X * (d.event.to_numpy() - p)[:, None]).groupby(d.st.to_numpy()).sum().to_numpy()
    se = np.sqrt(np.diag(A @ (G.T @ G) @ A))
    return {f"z_{v}": b[1 + i] / se[1 + i] for i, v in enumerate(["mail", "nyc", "hub", "lpop", "urban"])} | {"b_mail": b[1], "b_nyc": b[2]}


def real(out):
    cov = covariates()
    on = pd.read_csv(SP / "onset.csv").set_index("fips").reindex(cov.fips).onset13r.fillna(2025).to_numpy()
    r = hazard(cov, on)
    pd.DataFrame([r]).to_csv(out, index=False)
    print({k: round(v, 3) for k, v in r.items()})
    print("correlations of the nearness measures:"); print(cov[["mail", "mail_all", "nyc", "hub"]].corr().round(2).to_string())


def sim(out, world, reps, seed):
    rng = np.random.default_rng(seed)
    cov = covariates()
    z = s110.load(SP / "sim_networks.npz")
    assert (z["fips"] == cov.fips.to_numpy()).all()
    mod = {"mail": cov.mail_all.to_numpy(), "wave": cov.nyc.to_numpy(), "hub": cov.hub.to_numpy(), "null": 0 * cov.nyc.to_numpy(),
           "size": np.zeros(len(cov))}[world]
    a, h = (s110.WORLDS["size"]["a"], 1) if world == "size" else (s110.WORLDS["arrival"]["a"], 0)
    rows = []
    for r in range(reps):
        base = a * (z["pop"] / 1e5) ** h * np.exp(.5 * mod)
        tip = np.full(len(cov), np.inf)
        for t in s110.STEPS:
            new = np.isinf(tip) & (t >= z["arrival"] - 1e-9) & (rng.random(len(cov)) < 1 - np.exp(-.5 * base))
            tip[new] = t + rng.random(new.sum()) * .5
        y, _ = s110.observe(z, tip, rng)
        rows.append(dict(world=world, rep=r, **hazard(cov, y)))
    pd.DataFrame(rows).to_csv(out, index=False)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "real":
        real(a[1])
    else:
        sim(a[1], a[2], int(a[3]), int(a[4]))
