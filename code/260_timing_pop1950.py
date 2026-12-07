"""Section 4.2's timing models enter county size as log population averaged over 2010-2024. Interstates may have drawn people,
so that measure could carry part of the roads' effect, and controlling for it could hide a lead. This reruns code/127's
WONDER take-off regressions with size measured before the
interstates: the 1950 census count, six years before the Federal-Aid Highway Act of 1956 (FHWA, History of the
Interstate Highway System, highways.dot.gov, read 2026-12-05), with the 1940 count as a check.

Result (2026-12-05): with 1950 size, interstate -0.171 years per SD (SE 0.050) at 50% of peak and -0.098 (0.061) at 25%;
with today's size -0.001 and +0.078 on the same counties. code/261_timing_pop1950_split.py splits the 1950 version: about
two-thirds runs through growth since 1950 (log growth +0.18 per SD at 50%), and the counting-noise slope of the
zero-effect worlds on today's size accounts for 0.02 years.

Take-off, sets and regressions are code/127's own: take-off is the half-year a county's deaths first reach Q (25%, 50%)
of its own peak, timed only where Q x peak is at least 10; within states, state-clustered standard errors. Each model is
run on the counties with a 1950 count, so the rows compare like with like: interstate alone; with today's size; with
1950 size; with 1940 size.

Source: Census Bureau, Population of Counties by Decennial Census: 1900 to 1990, compiled by Richard L. Forstall (1995),
NBER copy cencounts.csv. Counties are on 1990 codes; Miami-Dade's later code 12086 is mapped to 12025. Counties formed
after 1950 (no count) are dropped and counted.

Usage (repo root):  python -I code/260_timing_pop1950.py data/pop1950/cencounts.csv out/halfyear/timing_pop1950.csv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("tv", ROOT / "code" / "127_timing_variance.py")
tv = importlib.util.module_from_spec(spec); spec.loader.exec_module(tv)
M = ROOT / "data" / "swan_mech"
RECODE = {12086: 12025}


def load_wonder():
    """code/127's WONDER set, without the travel-time matrix (not used here)."""
    fr = pd.read_csv(M / "frame.csv", usecols=["fips", "st", "interstate"]).drop_duplicates("fips").sort_values("fips").reset_index(drop=True)
    arr = pd.read_csv(M / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist
    rows = []
    for f, yrs in (("wonder_mcd_synth_t404.tsv", range(2010, 2018)), ("wonder_sr_synth_2018_2024.tsv", range(2018, 2025))):
        x = pd.read_csv(M / f, sep="\t", dtype=str)
        x = x[x.year.astype(int).isin(yrs) & (x.population != "Missing")]
        rows.append(pd.DataFrame({"fips": x.fips.astype(int), "year": x.year.astype(int), "d": pd.to_numeric(x.deaths, errors="coerce"), "pop": pd.to_numeric(x.population, errors="coerce")}))
    w = pd.concat(rows)
    Y = w.groupby(["fips", "year"]).d.sum(min_count=1).unstack().reindex(index=fr.fips, columns=tv.YEARS).to_numpy(float)
    pop = fr.fips.map(w.groupby("fips")["pop"].mean()).to_numpy(float)
    ok = np.isfinite(pop) & (pop > 0) & fr.st.isin(arr.index).to_numpy()
    fr, Y, pop = fr[ok].reset_index(drop=True), Y[ok], pop[ok]
    return dict(name="WONDER", g=fr.st.to_numpy(), pop=pop, blocks=[dict(Y=Y, t=tv.YEARS + .5, idx=np.arange(len(fr)), hide=(1, 9), fill=5., year=tv.YEARS)],
                fips=fr.fips.to_numpy(), interstate=fr.interstate.to_numpy(float))


def ols(D, T, x, names, k, tag, sample):
    g = D["g"][k]; y = T[k]; X = x[k]
    dm = lambda v: v - pd.Series(v).groupby(g).transform("mean").to_numpy()
    yd = dm(y); Xd = np.column_stack([dm(X[:, j]) for j in range(X.shape[1])])
    A = np.linalg.pinv(Xd.T @ Xd); b = A @ Xd.T @ yd; e = yd - Xd @ b
    S = sum(np.outer(Xd[g == u].T @ e[g == u], Xd[g == u].T @ e[g == u]) for u in np.unique(g))
    se = np.sqrt(np.diag(A @ S @ A))
    return [dict(set=tag, sample=sample, model="+".join(names), term=n, b=b[j], se=se[j], z=b[j] / se[j], n=int(k.sum())) for j, n in enumerate(names)]


def main(cen, out):
    W = load_wonder()
    c = pd.read_csv(cen, dtype={"fips": str})
    c = c[~c.fips.str.endswith("000") & ~c.fips.str.contains(r"\.")].assign(fips=lambda d: d.fips.astype(int)).set_index("fips")
    fx = pd.Series(W["fips"]).replace(RECODE)
    p50 = pd.to_numeric(fx.map(c.pop1950), errors="coerce").to_numpy(float); p40 = pd.to_numeric(fx.map(c.pop1940), errors="coerce").to_numpy(float)
    have = np.isfinite(p50) & (p50 > 0)
    gone = pd.Series(W["fips"][~have])
    print(f"counties {len(have)}; with a 1950 count {have.sum()}; without {len(gone)}:", gone.tolist(), flush=True)
    lp, l50 = np.log(W["pop"]), np.log(np.where(have, p50, np.nan))
    l40 = np.log(np.where(np.isfinite(p40) & (p40 > 0), p40, np.nan))
    iz = W["interstate"]
    print("correlation, log population today and in 1950:", round(np.corrcoef(lp[have], l50[have])[0, 1], 3),
          "; log growth 1950 to today on interstate density, slope", round(np.polyfit(iz[have], lp[have] - l50[have], 1)[0], 3), flush=True)
    rows = []
    for Q in (.25, .5):
        T, _, _ = tv.timing(W, Q, 10)
        f = np.isfinite(T); tag = f"WONDER q={Q} min=10"
        rows += ols(W, T, np.column_stack([iz]), ["interstate_sd"], f, tag, "all")
        rows += ols(W, T, np.column_stack([lp, iz]), ["log_pop", "interstate_sd"], f, tag, "all")
        k = f & have
        rows += ols(W, T, np.column_stack([iz]), ["interstate_sd"], k, tag, "has_1950")
        rows += ols(W, T, np.column_stack([lp, iz]), ["log_pop", "interstate_sd"], k, tag, "has_1950")
        rows += ols(W, T, np.column_stack([l50, iz]), ["log_pop1950", "interstate_sd"], k, tag, "has_1950")
        rows += ols(W, T, np.column_stack([l50]), ["log_pop1950"], k, tag, "has_1950")
        k4 = k & np.isfinite(l40)
        rows += ols(W, T, np.column_stack([l40, iz]), ["log_pop1940", "interstate_sd"], k4, tag, "has_1940")
        print(tag, "timed", int(f.sum()), "with 1950 count", int(k.sum()), flush=True)
    r = pd.DataFrame(rows); r.to_csv(out, index=False)
    pd.set_option("display.width", 200); print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:3])
