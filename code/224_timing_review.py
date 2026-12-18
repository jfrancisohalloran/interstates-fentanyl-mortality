"""Variants of 127's take-off timing, using 127_timing_variance.py's own functions (imported unchanged):

  rate line   A place's take-off is the date its deaths first reach a fixed rate, R per 100,000 a year (R = 5, 10, 20), instead of
              a share of its own peak. The hiding rule is kept: a place is timed only if R x its population / 100,000 is at least
              the line 127 uses (10 deaths on WONDER, 5 in the state counts, 2.5 in ZIP areas), so the crossing is never hidden. Monthly
              sources use trailing 12-month sums, as in 127. Places above the line in the first period are left-censored and counted.
              Unlike the own-peak line, a taller curve crosses a fixed rate sooner, so this mixes "harder" into "sooner"; it shows
              which places the own-peak rule's eligibility (a peak of 40 or more at 25%) leaves out, not a cleaner timing.
  no WI, KY   The state counts without Wisconsin and Kentucky, which hide counts of 1-4 (at 2.5).
  KY gap      Kentucky has no county table for 2019-2020, so its series jumps from 2018 to 2021 and 127 interpolates across the gap.
              "drop" leaves untimed any Kentucky county whose crossing falls between 2018 and 2021 or whose peak is in 2018 or 2021,
              next to the gap; the row reports how many that is.

Each variant reports what 127 reports for its sets: places timed, left-censored, eligible, the people share timed, the one-way
variance components between and within states (or counties, for ZIP areas), and within-group slopes on log population and interstate
density. Rows marked "127" repeat 127's own specification and are compared with out/halfyear/timing_variance_real.csv if present.
Reads 127's inputs except the travel-time matrix (data/mechanism_inputs: frame, arrival dates, the WONDER files; data/unsup).
Writes out/halfyear/timing_variants.csv (statistics by set only). Usage (paper folder):  python3 -I code/224_timing_review.py [OUT_CSV]
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("tv", ROOT / "code" / "127_timing_variance.py")
tv = importlib.util.module_from_spec(spec); spec.loader.exec_module(tv)
ss = tv.ss
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "out" / "halfyear" / "timing_variants.csv"
GAP = (2018, 2021)   # Kentucky's last year before and first after the gap


def wonder():
    """127's WONDER set, without the travel-time matrix."""
    fr = pd.read_csv(tv.M / "frame.csv", usecols=["fips", "st", "interstate"]).drop_duplicates("fips").sort_values("fips").reset_index(drop=True)
    arr = pd.read_csv(tv.M / "arrival_halfyear.csv").set_index("st_fips").arr_p1_persist
    rows = []
    for f, yrs in (("wonder_mcd_synth_t404.tsv", range(2010, 2018)), ("wonder_sr_synth_2018_2024.tsv", range(2018, 2025))):
        x = pd.read_csv(tv.M / f, sep="\t", dtype=str)
        x = x[x.year.astype(int).isin(yrs) & (x.population != "Missing")]
        rows.append(pd.DataFrame({"fips": x.fips.astype(int), "year": x.year.astype(int), "d": pd.to_numeric(x.deaths, errors="coerce"),
                                  "pop": pd.to_numeric(x.population, errors="coerce")}))
    w = pd.concat(rows)
    Y = w.groupby(["fips", "year"]).d.sum(min_count=1).unstack().reindex(index=fr.fips, columns=tv.YEARS).to_numpy(float)
    pop = fr.fips.map(w.groupby("fips")["pop"].mean()).to_numpy(float)
    ok = np.isfinite(pop) & (pop > 0) & fr.st.isin(arr.index).to_numpy()
    fr, Y, pop = fr[ok].reset_index(drop=True), Y[ok], pop[ok]
    imin = fr.interstate.min()
    return dict(name="WONDER", g=fr.st.to_numpy(), pop=pop, arrival=fr.st.map(arr).to_numpy(float), interstate=fr.interstate.to_numpy(float),
                any=(fr.interstate > imin + 1e-9).to_numpy(), src=np.full(len(fr), "WONDER"),
                blocks=[dict(Y=Y, t=tv.YEARS + .5, idx=np.arange(len(fr)), hide=(1, 9), fill=5., year=tv.YEARS, src="WONDER")])


def build(name, srcs, grp, sh):
    """As 127's load().build, for any list of sources."""
    ps, blocks, at = [], [], 0
    for s in srcs:
        z = sh[s]; p = z["p"]; k = len(p)
        blocks.append(dict(Y=z["Y"], t=z["t"], idx=np.arange(at, at + k), hide=(1, 4) if s in ("WI", "KY") else None, fill=2.5,
                           year=np.floor(z["t"]).astype(int), monthly=z["dt"] < 1, dt=z["dt"], src=s))
        ps.append(p.assign(g=s if grp else p.state)); at += k
    P = pd.concat(ps, ignore_index=True)
    return dict(name=name, g=P.g.to_numpy(), pop=P["pop"].to_numpy(float), arrival=P.arrival.to_numpy(float), blocks=blocks,
                interstate=P.dens_z.to_numpy(float), any=P.any_interstate.to_numpy() == 1, src=P.source.to_numpy())


def cross(Y, t, thr, minthr, fill):
    """127's take_off with the line given per place (thr), not as a share of the peak."""
    V = np.where(np.isnan(Y), -np.inf, Y)
    elig = thr >= minthr
    ok = (V >= thr[:, None]) & elig[:, None]
    f = ok.argmax(1); has = ok.any(1); left = has & (f == 0)
    T = np.full(len(Y), np.nan)
    i = np.flatnonzero(has & ~left); fi = f[i]
    prev = Y[i, fi - 1]; prev = np.where(np.isnan(prev), fill, prev); cur = Y[i, fi]
    T[i] = t[fi - 1] + np.clip((thr[i] - prev) / np.maximum(cur - prev, 1e-9), 0, 1) * (t[fi] - t[fi - 1])
    return T, left, elig


def timing(D, line, val, minthr, kygap=False):
    T = np.full(len(D["g"]), np.nan); left = np.zeros(len(D["g"]), bool); elig = left.copy(); gapped = 0
    for b in D["blocks"]:
        y, t, i = b["Y"], b["t"], b["idx"]
        if b.get("monthly"):
            y, t = tv.rolling(y, t, b["dt"])
        if line == "own":
            Tb, lb, eb = tv.take_off(y, t, val, minthr, b["fill"])
        else:   # deaths a year at R per 100,000
            Tb, lb, eb = cross(y, t, val * D["pop"][i] / 1e5, minthr, b["fill"])
        if kygap and b["src"] == "KY":
            V = np.where(np.isnan(y), -np.inf, y)
            pk = np.floor(t[V.argmax(1)]).astype(int)
            bad = np.isfinite(Tb) & ((Tb > GAP[0] + .5) & (Tb < GAP[1] + .5) | np.isin(pk, GAP))
            gapped = int(bad.sum()); Tb = np.where(bad, np.nan, Tb)
        T[i], left[i], elig[i] = Tb, lb, eb
    return T, left, elig, gapped


def row(D, tag, line, val, minthr, kygap=False):
    T, left, elig, gapped = timing(D, line, val, minthr, kygap)
    out = dict(set=D["name"], variant=tag, line=line, value=val, minthr=minthr, places=len(T))
    out.update(tv.vc(T, D["g"], D["pop"]))
    out.update(left=int(left.sum()), eligible=int(elig.sum()), people_share=D["pop"][np.isfinite(T)].sum() / D["pop"].sum(),
               ky_gap_untimed=gapped, gap_arrival=np.nanmean(T - D["arrival"]) if np.isfinite(T).any() else np.nan)
    try:
        out.update(tv.slopes(T, D))
    except np.linalg.LinAlgError:
        pass
    return out


def main():
    sh = ss.load_real(ss.shells(2023))
    W, U, Z = wonder(), build("UNSUP", tv.UNSUP, False, sh), build("ZIP", tv.ZIPS, True, sh)
    U5 = build("UNSUP no WI, KY", [s for s in tv.UNSUP if s not in ("WI", "KY")], False, sh)
    rows = []
    for D, mt in ((W, 10), (U, 5), (Z, 2.5)):
        for q in (.25, .5):
            rows.append(row(D, "127", "own", q, mt))
        for R in (5, 10, 20):
            rows.append(row(D, "rate line", "rate", R, mt))
    for q in (.25, .5):
        rows.append(row(U5, "no WI, KY", "own", q, 5))
        rows.append(row(U, "KY gap dropped", "own", q, 5, kygap=True))
    rows.append(row(U5, "no WI, KY", "rate", 10, 5))
    r = pd.DataFrame(rows)
    ref = ROOT / "out" / "halfyear" / "timing_variance_real.csv"
    if ref.exists():   # the "127" rows should repeat 127's own numbers
        t = pd.read_csv(ref)
        for _, x in r[r.variant == "127"].iterrows():
            m = t[(t["set"] == x["set"]) & (t.q == x["value"]) & (t.minthr == x.minthr)]
            if len(m):
                m = m.iloc[0]
                same = int(m.n) == x.n and abs(m.sd_within - x.sd_within) < 1e-6
                print(f"127 check {x['set']} q={x['value']} min={x.minthr}: n {x.n} vs {int(m.n)}, sd_within {x.sd_within:.4f} vs {m.sd_within:.4f}",
                      "same" if same else "DIFFERENT", flush=True)
    r.to_csv(OUT, index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print(r[["set", "variant", "line", "value", "minthr", "places", "n", "left", "eligible", "people_share", "ky_gap_untimed", "sd_between",
             "sd_within", "share_between", "b_logpop", "b_interstate"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
