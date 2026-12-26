"""Do the timing results rest on North Carolina's short 2023 count? (Supplement, Section S6)

CDC's final file for 2023 holds 3,520 overdose deaths for the state, against a count CDC now puts at over 4,400 (code/286). The death-rate models
carry state-by-year effects, but take-off is set at a share of each county's own peak, so a short count can lower a peak and bring the date
forward. This refits the take-off regressions of code/260 and code/262, on code/127's dates, three ways: with every count as filed, with North
Carolina left out, and with its 2023 counts raised by a quarter (4,400 / 3,520), as if the missing deaths were spread evenly.

Prints and writes estimates only, never counts of deaths.
Usage: OMP_NUM_THREADS=1 python3.13 -I code/287_north_carolina_2023_timing.py out/north_carolina_2023_timing.csv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("p", ROOT / "code" / "260_timing_pop1950.py")
p = importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
W = p.load_wonder()
Y0, nc, fips = W["blocks"][0]["Y"].copy(), W["g"] == 37, pd.Series(W["fips"])
cen = pd.read_csv(ROOT / "data/pop1950/cencounts.csv", dtype={"fips": str})
cen = cen[~cen.fips.str.endswith("000") & ~cen.fips.str.contains(r"\.")].assign(fips=lambda d: d.fips.astype(int)).set_index("fips")
p50 = pd.to_numeric(fips.replace(p.RECODE).map(cen.pop1950), errors="coerce").to_numpy(float)
plan = fips.map(pd.read_csv(ROOT / "out/plan1947.csv").set_index("fips").plan47).to_numpy(float)
size, size50, roads = np.log10(W["pop"]), np.log10(np.where(p50 > 0, p50, np.nan)), W["interstate"]
MODELS = {"interstate density, present size held": ([size, roads], 1), "tenfold larger population": ([size, roads], 0),
          "interstate density, 1950 size held": ([size50, roads], 1), "1947 plan, 1950 size held": ([size50, plan], 1)}
raised = Y0.copy(); j = list(p.tv.YEARS).index(2023)
raised[nc, j] = np.round(raised[nc, j] * 4400 / 3520)
everyone = np.ones(len(nc), bool)
rows, when = [], {}
for counts, Y, keep in (("as filed", Y0, everyone), ("without North Carolina", Y0, ~nc), ("its 2023 counts raised by a quarter", raised, everyone)):
    W["blocks"][0]["Y"] = Y
    for q in (.25, .5):
        T = when[counts, q] = p.tv.timing(W, q, 10)[0]
        rows.append({"counts": counts, "at": f"{q:.0%}", "what": "share of the variance between states", "b": p.tv.vc(np.where(keep, T, np.nan), W["g"], W["pop"])["share_between"],
                     "n": int((np.isfinite(T) & keep).sum())})
        for name, (x, i) in MODELS.items():
            X = np.column_stack(x)
            r = p.ols(W, T, X, ["size", "trait"], np.isfinite(T) & np.isfinite(X).all(1) & keep, "", "")[i]
            rows.append({"counts": counts, "at": f"{q:.0%}", "what": name, "b": r["b"], "se": r["se"], "n": r["n"]})
r = pd.DataFrame(rows)
pd.set_option("display.width", 200)
print(r.assign(text=r.b.map("{:+.3f}".format) + r.se.map(lambda s: "" if np.isnan(s) else f" ({s:.3f})") + r.n.map(", n {}".format))
      .pivot(index=["at", "what"], columns="counts", values="text").to_string())
for q in (.25, .5):
    a, b = when["as filed", q], when["its 2023 counts raised by a quarter", q]
    k = nc & np.isfinite(a) & np.isfinite(b); s = b[k] - a[k]
    print(f"{q:.0%} of peak: {int((nc & np.isfinite(a)).sum())} North Carolina counties timed as filed, {int((nc & np.isfinite(b)).sum())} with the raised counts; average move {s.mean():+.2f} years, "
          f"more than a month in {int((np.abs(s) > 1 / 12).sum())}")
r.to_csv(sys.argv[1], index=False, float_format="%.5f")
