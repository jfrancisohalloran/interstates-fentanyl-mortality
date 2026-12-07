"""Figures for the "harder, not sooner" draft (paper/MANUSCRIPT.md), from committed tables only. Static PNGs at 300 dpi in
out/figures/, in greyscale since 2026-11-12, with series told apart by line and marker as well as shade. No county counts are shown: take-off dates are
summarised by state, and everything else is a group rate or a model estimate.
  harder_fig1_timing_by_state.png     dated arrival and county take-off by state, and where the differences sit (127)
  harder_fig2_same_timing.png         fentanyl deaths in connected places against the rest, seven states (126's curves)
  harder_fig3_depth_estimates.png     interstate density and the placebo road across sources and specifications
  harder_fig4_positive_control.png    a head start where there was one: heroin in Kentucky; and injected head starts (126)
Usage (repo root):  python code/130_harder_figures.py
Before each figure is saved, check_legends measures whether any legend covers a marker, a line, a bar or any text. The run exits with an error if one does.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.collections
import matplotlib.pyplot as plt
import matplotlib.text
import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[1]
H, FIG = R / "out" / "halfyear", R / "out" / "figures"
INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e4e3de", "#ffffff"
DARK, MID, LIGHT = "#111111", "#7d7d7d", "#d0d0d0"  # greyscale since 2026-11-12


def series(col):
    """Line and marker for a series, so two series differ in more than shade: the dark one solid with filled circles, the grey one
    dashed with open squares."""
    return dict(color=col, ls="-", marker="o") if col == DARK else dict(color=col, ls=(0, (4, 2)), marker="s", mfc=SURF, mew=1.0)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.titlecolor": INK, "axes.titlesize": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURF, "axes.facecolor": SURF})
NAMES = {"TN": "Tennessee", "VA": "Virginia", "WI": "Wisconsin", "KY": "Kentucky", "MN": "Minnesota", "MD": "Maryland", "CT": "Connecticut (towns)"}
ST = {"TN": 47, "VA": 51, "WI": 55, "KY": 21, "MN": 27, "MD": 24, "CT": 9}
PROBLEMS = []


def _segment_hits(xy, inside):
    """True if any segment of the display-space polyline xy passes through the box that inside() tests."""
    t = np.linspace(0, 1, 200)[:, None]
    for p, q in zip(xy[:-1], xy[1:]):
        pts = p + t * (q - p)
        if inside(pts[:, 0], pts[:, 1]).any():
            return True
    return False


def check_legends(fig, name):
    """Record every legend in fig that covers a marker, a line, a bar or any text, measured on the drawn figure."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    px = fig.dpi / 72  # pixels per point
    texts = [t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    for ax in fig.axes:
        leg = ax.get_legend()
        if leg is None:
            continue
        x0, y0, x1, y1 = leg.get_window_extent(r).extents
        x0, y0, x1, y1 = x0 + 0.5 * px, y0 + 0.5 * px, x1 - 0.5 * px, y1 - 0.5 * px  # half a point's tolerance
        inside = lambda x, y: (x0 <= x) & (x <= x1) & (y0 <= y) & (y <= y1)
        hits = set()
        for a in fig.axes:
            for coll in a.collections:
                if isinstance(coll, matplotlib.collections.LineCollection):
                    if any(_segment_hits(coll.get_transform().transform(p.vertices), inside) for p in coll.get_paths()):
                        hits.add("a line")
                    continue
                offs = coll.get_offsets()
                if len(offs):
                    xy = coll.get_offset_transform().transform(offs)
                    s = coll.get_sizes()
                    rad = np.sqrt(np.broadcast_to(s if len(s) else [36.0], (len(xy),))) / 2 * px
                    near = np.hypot(xy[:, 0] - np.clip(xy[:, 0], x0, x1), xy[:, 1] - np.clip(xy[:, 1], y0, y1))
                    if (near < rad).any():
                        hits.add("a marker")
            for ln in a.lines:
                if _segment_hits(ln.get_transform().transform(ln.get_xydata()), inside):
                    hits.add("a line")
            for p in a.patches:
                bx0, by0, bx1, by1 = p.get_window_extent(r).extents
                if bx0 < x1 and bx1 > x0 and by0 < y1 and by1 > y0:
                    hits.add("a bar")
        own = set(leg.get_texts()) | {leg.get_title()}
        for t in texts:
            tx0, ty0, tx1, ty1 = t.get_window_extent(r).extents
            if t not in own and tx0 < x1 and tx1 > x0 and ty0 < y1 and ty1 > y0:
                hits.add(f"the text '{t.get_text()[:40]}'")
        if hits:
            PROBLEMS.append(f"{name}: the legend in '{ax.get_title(loc='left') or ax.get_title()}' covers {', '.join(sorted(hits))}")


def save(fig, name):
    check_legends(fig, name)
    fig.savefig(FIG / f"{name}.png", dpi=320)
    plt.close(fig)


def fig1():
    st = pd.read_csv(H / "timing_variance_states.csv"); st = st[(st.q == .25) & (st.n >= 3)].sort_values(["arrival", "T_median"], ascending=[False, False]).reset_index(drop=True)
    real = pd.read_csv(H / "timing_variance_real.csv"); ne = real[real.set == "WONDER nested"].set_index("q")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 7.0), width_ratios=[3.6, 1.15], constrained_layout=True)
    y = np.arange(len(st))
    a.hlines(y, st.T_q25, st.T_q75, color=DARK, lw=3.2, alpha=.35, zorder=2)
    a.plot(st.T_median, y, "o", color=DARK, ms=4.6, mec=SURF, mew=.6, zorder=3, label="County take-off, median and middle half")
    a.plot(st.arrival, y, "D", color=DARK, ms=4.2, mfc=SURF, mew=1.0, zorder=4, label="State's dated arrival (NFLIS 1%, half-year)")
    a.set_yticks(y); a.set_yticklabels([f"{s} ({int(n)})" for s, n in zip(st.state, st.n)], fontsize=7)
    a.set_xlim(2013.5, 2021.8); a.set_xlabel("Year"); a.grid(axis="x", color=GRID, lw=.6); a.set_axisbelow(True); a.tick_params(axis="y", length=0)
    a.set_ylim(-3.2, len(st) - .4); a.legend(loc="lower left", frameon=False, fontsize=7.5, labelcolor=INK)
    a.set_title("States ordered by dated arrival (timed counties)", loc="left")
    col = {"ss_division": (DARK, "Between Census divisions"), "ss_state_in_division": (MID, "Between states\nwithin a division"), "ss_within_state": (LIGHT, "Within states")}
    for x, q in enumerate((.25, .5)):
        bot = 0
        for k, (c, _) in col.items():
            v = ne.loc[q, k]; b.bar(x, v, bottom=bot, color=c, width=.74, edgecolor=SURF, lw=1.2)
            b.text(x, bot + v / 2, f"{v:.0%}", ha="center", va="center", fontsize=8, color=SURF if c != LIGHT else INK); bot += v
    b.set_xticks([0, 1]); b.set_xticklabels(["25% of\nown peak", "50% of\nown peak"]); b.set_ylim(0, 1); b.set_yticks([]); b.spines["left"].set_visible(False); b.tick_params(axis="x", length=0)
    b.set_title("Share of the variation", loc="left")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c, _ in col.values()]
    b.legend(handles, [t for _, t in col.values()], loc="upper center", bbox_to_anchor=(.5, -.09), frameon=False, fontsize=7.2, labelcolor=INK)
    save(fig, "harder_fig1_timing_by_state")


def fig2():
    c = pd.read_csv(H / "positive_control_curves.csv")
    c = c[(c.drug == "fentanyl") & (c.grouping == "adj") & c.source.isin(NAMES) & (c.year <= 2023)]
    st = pd.read_csv(H / "timing_variance_states.csv"); arr = st[st.q == .25].set_index("st").arrival
    fig, ax = plt.subplots(2, 4, figsize=(7.4, 3.9), constrained_layout=True)
    for x, s in zip(ax.flat, NAMES):
        d = c[c.source == s]
        for g, col in (("connected", DARK), ("rest", MID)):
            q = d[d.group == g].sort_values("year")
            x.plot(q.year + .5, q.rate, lw=1.6, ms=2.8, **series(col), label={"connected": "More interstate than size predicts", "rest": "Less"}[g])
        x.axvline(arr[ST[s]], color=INK2, lw=.8, ls=(0, (3, 3)))
        x.set_title(NAMES[s], loc="left", fontsize=8.5); x.set_xlim(2012, 2024.2); x.set_xticks([2014, 2019, 2024]); x.grid(axis="y", color=GRID, lw=.6); x.set_axisbelow(True); x.set_ylim(bottom=0)
    ax.flat[0].set_ylabel("Fentanyl deaths per 100,000"); ax.flat[4].set_ylabel("Fentanyl deaths per 100,000")
    k = ax.flat[7]; k.axis("off")
    k.legend(*ax.flat[0].get_legend_handles_labels(), loc="center", frameon=False, fontsize=7.5, labelcolor=INK, title="Places in the state\n(dashed: dated arrival)", title_fontsize=7.5)
    save(fig, "harder_fig2_same_timing")


def fig3():
    pt = pd.read_csv(R / "out" / "halfyear" / "paper_table1.csv").query("term == 'ip'").set_index("variant")
    mi = pd.read_csv(H / "table1_mi.csv").set_index("term").loc["ip"]
    # The imputed row's interval uses the estimate's spread across its own no-effect simulations (231's summary of 221), since the
    # combined standard error is too small: the mean SD over the four no-effect worlds, 0.047.
    sm = pd.read_csv(R / "out" / "review2" / "sim_mi_summary.csv")
    mi_sd = sm[(sm.model == "table1_mi") & (sm.stat == "ip") & sm.scenario.str.startswith("null")]["sd"].mean()
    # Since v64 (2026-12-05) the robustness rows are the censored-likelihood fits that Table 1 gives, at the 1%-persist date:
    # code/252, 255, 257, 258 and 259.
    C = "arr_p1_persist"
    em_ = pd.read_csv(H / "table1_rows_em.csv").query("clock == @C")
    E = lambda row, term="ip": em_[(em_.row == row) & (em_.term == term)].iloc[0]
    pr = pd.read_csv(H / "table1_prior_deaths_em.csv").query("clock == @C"); pr = pr[pr.row.str.startswith("year slopes")].iloc[0]
    ig = pd.read_csv(H / "table1_rows_em_index_growth.csv").query("clock == @C"); both = ig[ig.row == "ports of entry and suburbanization"].iloc[0]
    lg = pd.read_csv(H / "table1_lags_em.csv").query("clock == @C"); h3 = lg[lg.row == "censored likelihood, all lags, 2011-2024"].iloc[0]
    he = pd.read_csv(H / "table1_heroin_placebo_em.csv").query("clock == @C").iloc[0]
    lv = pd.read_csv(H / "unsup_late_levels.csv"); P = lambda s, c: lv[(lv.source == s) & (lv.controls == c)].iloc[0]
    cty, zipa = "pooled: counties and towns across a state", "pooled: ZIP areas within a county"
    rows = [("National county counts (CDC WONDER), after arrival", None, None, "h"),
            ("Suppressed counts at 5", pt.loc["main", "b"], pt.loc["main", "se"], DARK),
            ("Suppressed counts imputed", mi.b, mi_sd, DARK),
            ("Censored likelihood", E("main").b, E("main").se, DARK),
            ("With prior overdose, heroin and Rx deaths", pr.b, pr.se, DARK),
            ("With ports of entry and suburbanisation", both.b, both.se, DARK),
            ("With social, neighbour and road-time lags", h3.b, h3.se, DARK),
            ("Interstates, placebo road also in", E("with the placebo road").b, E("with the placebo road").se, DARK),
            ("Placebo road, interstates also in", E("with the placebo road", "hp").b, E("with the placebo road", "hp").se, MID),
            ("Heroin deaths without fentanyl (placebo outcome)", he.b, he.se, MID),
            ("Unsuppressed counties and towns, seven states, 2021-23", None, None, "h"),
            ("No controls", P(cty, "none").b, P(cty, "none").se, DARK),
            ("Prior drug deaths", P(cty, "prior").b, P(cty, "prior").se, DARK),
            ("Prior deaths and all controls", P(cty, "prior+more").b, P(cty, "prior+more").se, DARK),
            ("All controls, placebo road also in (six states)", P(cty, "prior+more+highway").b, P(cty, "prior+more+highway").se, DARK),
            ("Placebo road, interstates also in (six states)", P(cty, "prior+more+highway").b_highway, P(cty, "prior+more+highway").se_highway, MID),
            ("Unsuppressed ZIP areas within counties, 2021-23", None, None, "h"),
            ("Prior drug deaths", P(zipa, "prior").b, P(zipa, "prior").se, DARK),
            ("Prior deaths and distance from the centre", P(zipa, "prior+more").b, P(zipa, "prior+more").se, DARK)]
    fig, ax = plt.subplots(figsize=(7.2, 4.9), constrained_layout=True)
    n = len(rows); ys = np.arange(n)[::-1]
    ax.fill_betweenx([ys[1] - .42, ys[1] + .42], .050, .091, color=LIGHT, alpha=.8, lw=0, zorder=1)   # the no-effect simulation, this row's specification
    labs = []
    for y, (lab, b, se, col) in zip(ys, rows):
        labs.append(lab)
        if col == "h":
            continue
        ax.hlines(y, b - 1.96 * se, b + 1.96 * se, color=col, lw=1.8, zorder=3)
        if col == DARK:
            ax.plot(b, y, "o", color=col, ms=5, mec=SURF, mew=.6, zorder=4)
        else:
            ax.plot(b, y, "s", color=col, ms=5, mfc=SURF, mew=1.2, zorder=4)   # placebo rows: open squares
    ax.axvline(0, color=INK2, lw=.9)
    ax.set_yticks(ys); ax.set_yticklabels(labs, fontsize=7.6)
    for t, (_, _, _, col) in zip(ax.get_yticklabels(), rows):
        if col == "h":
            t.set_fontweight("bold"); t.set_color(INK)
    ax.tick_params(axis="y", length=0); ax.set_ylim(-.7, n - .3)
    ax.set_xlabel("Log rate ratio per SD, with 95% interval"); ax.grid(axis="x", color=GRID, lw=.6); ax.set_axisbelow(True)
    ax.text(.0705, ys[0] - .1, "grey: suppression alone,\nmean to 95th percentile", fontsize=6.6, color=INK2, ha="center", va="center")
    save(fig, "harder_fig3_depth_estimates")


def fig4():
    c = pd.read_csv(H / "positive_control_curves.csv")
    # the 500-draw run (2026-12-04) replaces the 60-draw file where it exists; the text's shares come from it
    sp = pd.read_csv(H / ("positive_control_spike_500.csv" if (H / "positive_control_spike_500.csv").exists() else "positive_control_spike.csv"))
    print("Figure 4 right panel:", int(sp.draws.iloc[0]), "draws")
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.75), constrained_layout=True)
    for a, drug, title, last in ((ax[0], "heroin to 2016", "Heroin in Kentucky, 2011-16", 2016), (ax[1], "fentanyl", "Fentanyl in Kentucky", 2023)):
        d = c[(c.drug == drug) & (c.source == "KY") & (c.grouping == "any") & (c.year <= last)]
        for g, col, lab in (("connected", DARK, "Any interstate"), ("rest", MID, "None")):
            q = d[d.group == g].set_index("year").rate; q = q.reindex(range(q.index.min(), q.index.max() + 1)) / q.max()   # Kentucky has no 2019-2020 table
            a.plot(q.index + .5, q, lw=1.6, ms=3.2, **series(col), label=lab)
        a.axhline(.25, color=MUTED, lw=.7, ls=(0, (2, 2))); a.set_title(title, loc="left"); a.set_ylim(0, 1.05); a.grid(axis="y", color=GRID, lw=.6); a.set_axisbelow(True)
    ax[0].set_ylabel("Death rate, own peak = 1"); ax[0].legend(frameon=False, fontsize=7.2, labelcolor=INK, loc="upper left")
    a = ax[2]
    for s, col, lab, off in (("counties and towns across a state", DARK, "Counties and towns", -.012), ("ZIP areas within a county", MID, "ZIP areas", .012)):
        q = sp[(sp.set == s) & (sp.grouping == "adj")].sort_values("spike")
        a.errorbar(q.spike + off, q.mean_est, yerr=[q.mean_est - q.est_lo, q.est_hi - q.mean_est], lw=1.6, ms=3.6, capsize=0, **series(col), label=lab)
    a.axhline(0, color=INK2, lw=.8); a.set_xlabel("Head start injected (years)"); a.set_ylabel("Head start estimated (years)"); a.set_title("Injected into fentanyl counts", loc="left"); a.set_xticks([0, .25, .5, 1]); a.grid(color=GRID, lw=.6); a.set_axisbelow(True)
    a.legend(frameon=False, fontsize=7.2, labelcolor=INK, loc="upper left")
    save(fig, "harder_fig4_positive_control")


if __name__ == "__main__":
    fig1(); fig3()
    if (H / "positive_control_curves.csv").exists():
        fig2(); fig4()
    if PROBLEMS:
        print("Legend overlaps:\n  " + "\n  ".join(PROBLEMS))
        sys.exit(1)
    print("no legend covers a marker, line, bar or text")
