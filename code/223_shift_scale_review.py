"""Two checks on 103's shift-and-scale fits, which this script runs unchanged by importing 103_unsup_shift_scale.py.

  corr OUT_CSV [NBOOT] [LAST]        For each source and grouping, 103's point fit and NBOOT resamples of places within each group
                                     (103's own resampling), saved draw by draw in OUT_CSV with "_draws" in its name; OUT_CSV holds the
                                     correlation of shift and log scale across the draws (Pearson and Spearman). A strong negative
                                     correlation means the data trade an earlier start against a smaller scale, so a shift near zero
                                     and a scale above one are not separately pinned down. LAST as in 103 (2019 drops the 2020-23 surge;
                                     run both 2019 and 2023).
  drop OUT_CSV [NPERM] [NBOOT] [LAST]  103's real fits with Wisconsin and Kentucky left out of the sources and of the set means (they hide
                                     counts of 1-4, at 2.5; Kentucky also lacks 2019-2020). Same output as 103's real mode.

The LAST=2019 fits themselves are 103's own mode: python3 -I code/103_unsup_shift_scale.py real OUT_CSV 499 199 2019.
Reads data/unsup/ (from 96_unsup_panels.py). Writes fits by group only, no counts.
Usage (paper folder):  python3 -I code/223_shift_scale_review.py corr out/halfyear/shift_scale_corr_2023.csv 199 2023
                       python3 -I code/223_shift_scale_review.py drop out/halfyear/unsup_shift_scale_no_wi_ky.csv 499 199
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("ss", ROOT / "code" / "103_unsup_shift_scale.py")
ss = importlib.util.module_from_spec(spec); spec.loader.exec_module(ss)
DROP = ("WI", "KY")


def corr(out, nboot, last):
    rng = np.random.default_rng(20261119)
    sh = ss.load_real(ss.shells(last))
    rows, draws = [], []
    for s, z in sh.items():
        for g, lab in z["labs"].items():
            sft, lsc = ss.one(z, lab)
            ic, ir = np.where(lab)[0], np.where(~lab)[0]
            bs = []
            for b in range(nboot):   # as in 103's real(): places resampled within each group
                idx = np.r_[rng.choice(ic, len(ic)), rng.choice(ir, len(ir))]
                zb = dict(z, Y=z["Y"][idx], E=z["E"][idx])
                bs.append(ss.one(zb, np.r_[np.ones(len(ic), bool), np.zeros(len(ir), bool)]))
                draws.append(dict(source=s, grouping=g, draw=b, shift=bs[-1][0], log_scale=bs[-1][1]))
            bs = np.array(bs)
            # draws at the grid's edge (+-3 years) are kept but counted, since they flatten the correlation
            edge = np.mean(np.abs(bs[:, 0]) >= 2.999)
            pr = np.corrcoef(bs[:, 0], bs[:, 1])[0, 1] if bs[:, 0].std() > 0 and bs[:, 1].std() > 0 else np.nan
            sp = pd.Series(bs[:, 0]).corr(pd.Series(bs[:, 1]), method="spearman")
            rows.append(dict(source=s, grouping=g, last_year=last, shift=sft, log_scale=lsc, n_conn=int(lab.sum()), n_rest=int((~lab).sum()),
                             draws=nboot, sd_shift=bs[:, 0].std(), sd_log_scale=bs[:, 1].std(), r_pearson=pr, r_spearman=sp, share_at_grid_edge=edge))
            print(f"{s:10s} {g:5s} shift {sft:+.2f} scale {np.exp(lsc):.2f} | r {pr:+.2f} (Spearman {sp:+.2f}), edge {edge:.2f}", flush=True)
    r = pd.DataFrame(rows)
    for name, srcs in ss.SETS.items():   # the set's mean over sources: correlation of the draw-by-draw means
        dd = pd.DataFrame(draws)
        for g in ("any", "adj", "adjc"):
            x = dd[dd.source.isin(srcs) & (dd.grouping == g)]
            if x.source.nunique() < 2:
                continue
            m = x.groupby("draw")[["shift", "log_scale"]].mean()
            rows.append(dict(source=f"mean: {name}", grouping=g, last_year=last, draws=len(m), sd_shift=m["shift"].std(ddof=0),
                             sd_log_scale=m.log_scale.std(ddof=0), r_pearson=m["shift"].corr(m.log_scale),
                             r_spearman=m["shift"].corr(m.log_scale, method="spearman"), sources=x.source.nunique()))
    pd.DataFrame(rows).to_csv(out, index=False)
    o = Path(out); pd.DataFrame(draws).to_csv(o.with_name(o.stem + "_draws" + o.suffix), index=False)
    print(pd.DataFrame(rows[len(r):]).round(3).to_string(index=False))


def drop(out, nperm, nboot, last):
    for s in DROP:
        ss.ANNUAL.pop(s)
    ss.SETS = {k: [s for s in v if s not in DROP] for k, v in ss.SETS.items()}
    ss.real(out, nperm, nboot, last)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "corr":
        corr(a[1], int(a[2]) if len(a) > 2 else 199, int(a[3]) if len(a) > 3 else 2023)
    elif a[0] == "drop":
        drop(a[1], int(a[2]) if len(a) > 2 else 499, int(a[3]) if len(a) > 3 else 199, int(a[4]) if len(a) > 4 else 2023)
    else:
        sys.exit(__doc__)
