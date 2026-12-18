"""Buys whose price covers several deals, flagged for a check of the price models.

Raised in a check of sampled sales (sale 8 of the 27-sale check is one price for seven or more buys).
These buys stay in the main price models; this script
flags them so that code/159 can be rerun without them, and the Supplement reports that rerun.
Rule: the reading's quoted sentence for the sale gives one price for several deals ("in total", "a total
of", "totaling ... $", "over the course of", "altogether", "in all", "combined", "series of", "on N occasions",
"N controlled buys" and the like).
Writes 247's flags plus these, in the same DOJ_EXCLUDE form. The flag file holds release keys only.
Usage:  python -I code/249_doj_aggregate_flags.py PANEL_CSV READINGS_JSONL REPEAT_FLAGS_CSV OUT_FLAGS_CSV
"""
import json
import re
import sys

import pandas as pd

panelf, readingsf, repf, outf = sys.argv[1:5]
quote = {}
for line in open(readingsf, encoding="utf-8"):
    r = json.loads(line)
    for k, s in enumerate((r.get("out") or {}).get("sales") or []):
        quote[f"{r['custom_id']}#{k}"] = s.get("quote") or ""
N = r"(?:\d+|two|three|four|five|six|seven|eight|nine|ten|several|multiple|numerous)"
AGG = re.compile(r"\bin total\b|\ba total of\b|\btotal(?:ing|led)?\b.{0,40}\$|\bover the course of\b|\baltogether\b|\bin all\b|\bcombined\b|"
                 r"\bseries of\b|\bon " + N + r" (?:separate )?occasions\b|\b" + N +
                 r" (?:separate )?(?:controlled |undercover )?(?:buys|purchases|transactions|sales|deals)\b", re.I)
p = pd.read_csv(panelf, dtype={"loc_fips": str})
rep = pd.read_csv(repf)
p = p[~p.key.isin(set(rep.key))].copy()
p["several"] = p.key.map(quote).fillna("").str.contains(AGG)
pool = p[p.group.isin(["hub", "conn", "near", "far"]) & (p.year >= 2010) &
         p.drug.isin(["fentanyl", "heroin and fentanyl", "heroin", "methamphetamine", "cocaine", "crack cocaine"])]
print(f"distinct buys {len(p):,}; one price for several deals {int(p.several.sum())}; in the models' pool {int(pool.several.sum())} of "
      f"{len(pool)}; off the network {int((pool.several & pool.group.isin(['near', 'far'])).sum())}")
out = pd.concat([rep, p[p.several][["key", "tx"]].assign(bundle=0, duplicate=1)])
out.to_csv(outf, index=False)
print("flags written:", len(out))
