"""The event-study bins of Table 1's model, before and after each state's dated arrival, against the no-effect worlds of the
same design.

Reads committed outputs only:
  out/halfyear/event_study.csv            82_event_study.R's bins (years -5 to -2 and 0 to 5; the year before arrival is the
                                          reference), at suppressed cells set to 5 (main), 1 and 9
  out/halfyear/section32_sim_summary.csv  80_validate_table1.R's no-effect worlds for the same bins (part E1, event_bins; 500
                                          replicates), with each bin's 5th and 95th percentiles and p_sim, the share of no-effect
                                          estimates at or above the real one
Writes out/halfyear/event_study_bands.csv (one row per fill and bin: estimate, SE, null mean, 5th and 95th percentiles, the real
estimate's percentile in the null, and whether it lies outside the 5-95% band: "beyond the fill") and
out/figures/harder_fig5_event_study.png (greyscale, as 130's figures). No county counts are shown.
Usage (paper folder):  python3 -I code/216_event_study_figure.py
"""
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

R = Path(__file__).resolve().parents[1]
H, FIG = R / "out" / "halfyear", R / "out" / "figures"
INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e4e3de", "#ffffff"
DARK, LIGHT = "#111111", "#d0d0d0"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK, "axes.titlesize": 9,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURF, "axes.facecolor": SURF})
FILLS = {"main": "Hidden counts set to 5", "fill1": "Set to 1", "fill9": "Set to 9"}

es = pd.read_csv(H / "event_study.csv")
es = es[es.term.str.endswith(":interstate") & es.variant.isin(FILLS)].copy()
es["k"] = es.term.map(lambda t: int(re.match(r"kb::(-?\d+):", t).group(1)))
sim = pd.read_csv(H / "section32_sim_summary.csv")
sim = sim[(sim.part == "E1") & (sim.model == "event_bins") & sim.variant.isin(FILLS)].drop_duplicates(["stat", "variant"])
sim = sim.rename(columns={"stat": "term"})[["term", "variant", "real", "null_mean", "null_q05", "null_q95", "p_sim"]]
d = es.merge(sim, on=["term", "variant"], how="left", validate="one_to_one")
assert d.null_q05.notna().all() and (abs(d.b - d.real) < 1e-9).all(), "simulation rows do not match the real bins"
d["percentile"] = 100 * (1 - d.p_sim)
d["beyond"] = (d.b < d.null_q05) | (d.b > d.null_q95)
d = d.sort_values(["variant", "k"])
d[["variant", "k", "b", "se", "null_mean", "null_q05", "null_q95", "percentile", "beyond"]].to_csv(H / "event_study_bands.csv", index=False)

fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
for ax, (v, title) in zip(axes, FILLS.items()):
    x = d[d.variant == v]
    for part in (x[x.k < 0], x[x.k >= 0]):
        ax.fill_between(part.k, part.null_q05, part.null_q95, color=LIGHT, lw=0, zorder=1)
    ax.errorbar(x.k, x.b, yerr=1.96 * x.se, fmt="o", color=DARK, ms=3.6, lw=0.9, capsize=0, zorder=3)
    ax.axhline(0, color=MUTED, lw=0.6, zorder=0)
    ax.axvline(-1, color=MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
    ax.set_title(title, loc="left")
    ax.set_xticks([-5, -3, -1, 1, 3, 5])
    ax.set_xlabel("Years from the state's dated arrival")
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
axes[0].set_ylabel("Log rate ratio per SD")
fig.tight_layout()
fig.savefig(FIG / "harder_fig5_event_study.png", dpi=320)
print(d[["variant", "k", "b", "se", "null_q05", "null_q95", "percentile", "beyond"]].round(3).to_string(index=False))
