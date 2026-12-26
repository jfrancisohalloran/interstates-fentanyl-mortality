"""The placebo-road test's simulation check: can Table 1 with both roads in tell depth on
interstates from depth on other limited-access highways (r = 0.70 across counties), under WONDER suppression and with
take-off two or three years after the dated arrival? Worlds from 80_validate_table1.R (model placebo: 123_placebo_table1.R
on each replicate): null2/null3 (no depth), deep2/deep3 (plateau 12% higher per SD of interstate density) and
deephw2/deephw3 (12% per SD of the other highways), 500 replicates each.
For each world: the mean and SD of the interstate and highway terms with both in; the share of replicates in which each
passes its null world's 95th percentile; the share in which the interstate term beats the highway term; and the share at
least as extreme as the real estimates (out/halfyear/placebo_table1.csv): interstate at or above the real value, highway
at or below it.
Writes out/halfyear/placebo_sim.csv.
Usage (repo root):  python -I code/125_placebo_sim.py data/sim_t1pl/res
"""
import glob
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
d = pd.concat([pd.read_csv(f, usecols=["model", "stat", "variant", "b", "se", "scenario", "rep"]) for f in glob.glob(f"{sys.argv[1]}/*.csv")])
d = d[(d.model == "placebo") & (d.variant == "both") & d.stat.isin(["ip", "hp"])]
w = d.pivot_table(index=["scenario", "rep"], columns="stat", values="b").reset_index()
real = pd.read_csv(ROOT / "out" / "halfyear" / "placebo_table1.csv").query("variant == 'both'").set_index("term").b
rows = []
for sc, g in w.groupby("scenario"):
    lag = sc[-1]; nul = w[w.scenario == f"null{lag}"]
    q_ip, q_hp = nul.ip.quantile(.95), nul.hp.quantile(.95)
    rows.append(dict(world=sc, reps=len(g), ip_mean=g.ip.mean(), ip_sd=g.ip.std(), hp_mean=g.hp.mean(), hp_sd=g.hp.std(),
                     ip_passes=(g.ip > q_ip).mean(), hp_passes=(g.hp > q_hp).mean(), ip_beats_hp=(g.ip > g.hp).mean(),
                     ip_passes_hp_fails=((g.ip > q_ip) & (g.hp <= q_hp)).mean(),
                     share_ip_ge_real=(g.ip >= real["ip"]).mean(), share_hp_le_real=(g.hp <= real["hp"]).mean(),
                     share_both_as_real=((g.ip >= real["ip"]) & (g.hp <= real["hp"])).mean(), null95_ip=q_ip, null95_hp=q_hp))
out = pd.DataFrame(rows)
out.to_csv(ROOT / "out" / "halfyear" / "placebo_sim.csv", index=False)
pd.set_option("display.width", 250)
print(f"real (both in): interstate {real['ip']:.3f}, highway {real['hp']:.3f}")
print(out.round(3).to_string(index=False))
