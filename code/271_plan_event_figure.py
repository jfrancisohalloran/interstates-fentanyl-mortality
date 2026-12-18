"""The main text's figure of the 1947 plan's event study at fentanyl's first appearance (code/268 with CLOCK=arr_p05): yearly
coefficients per SD of planned density, relative to the year before first appearance, with 95% intervals on the model's
standard errors, for the main controls and with the three groups held (named markets, 2010-2013 death rates, 1950 size and
growth). Greyscale, as code/216. No county counts are shown.
Usage (paper folder):  python3 -I code/271_plan_event_figure.py
Writes out/figures/harder_fig_plan_event.png.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

R = Path(__file__).resolve().parents[1]
H, FIG = R / "out" / "halfyear", R / "out" / "figures"
INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e4e3de", "#ffffff"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK, "axes.titlesize": 9,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURF, "axes.facecolor": SURF})
d = pd.read_csv(H / "plan_step_placebo_em_p05.csv")
d = d[d.row.str.contains("event year")].copy()
d["spec"] = d.row.str.extract(r"\(a\) (main|all three)")[0]
d["k"] = d.row.str.extract(r"event year (-?\d+)")[0].astype(int)
fig, ax = plt.subplots(figsize=(5.2, 3.0))
ax.axhline(0, color=MUTED, lw=0.8); ax.axvline(-0.5, color=MUTED, lw=0.8, ls="--")
for spec, off, mk, fc, lab in (("main", -0.12, "o", INK, "Main controls"),
                               ("all three", 0.12, "s", SURF, "Drug markets, earlier deaths and 1950 size held")):
    x = d[d.spec == spec].sort_values("k")
    x = pd.concat([x, pd.DataFrame({"k": [-1], "b": [0.0], "se": [0.0]})]).sort_values("k")
    ax.errorbar(x.k + off, x.b, yerr=1.96 * x.se, fmt=mk, ms=4.5, mfc=fc, mec=INK, ecolor=INK2, elinewidth=0.9, capsize=0, label=lab)
ax.set_xticks(range(-4, 6)); ax.set_xticklabels(["≤−4", "−3", "−2", "−1", "0", "1", "2", "3", "4", "≥5"])
ax.set_xlabel("Years from fentanyl's first appearance in the state")
ax.set_ylabel("Log rate ratio per SD of\ndensity of the 1947 plan's routes")
ax.grid(axis="y", color=GRID, lw=0.6)
# The legend sits above the axes.
leg = ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2, fontsize=7.5, borderaxespad=0, handletextpad=0.3, columnspacing=1.2)
fig.tight_layout(); FIG.mkdir(parents=True, exist_ok=True)
fig.canvas.draw()
lb, ab = leg.get_window_extent(), ax.get_window_extent()
assert lb.y0 >= ab.y1, "the legend overlaps the plot area"
fig.savefig(FIG / "harder_fig_plan_event.png", dpi=300)
print("wrote", FIG / "harder_fig_plan_event.png")
