"""Repeated sales and offers that never took place, across the press-release price panel.

In a check of 27 sampled sales against their releases, sales 12
and 16 of the check are one sale told in a plea release and again in a sentencing release, and sale 24's own sentence says the
purchase "ended up not taking place". Both are rule questions for the whole panel, not only the 27.

Rules:
  Repeat: two panel sales from different releases with the same drug, quantity, unit, price and state, and either the same full date
    (YYYY-MM-DD) where both releases give one, or, where either lacks one, the same year and the same county. One copy is kept: the one
    whose place is most direct (stated for the sale, then for the dealing in general, then the seller's home), and on a tie the earliest
    release. The other copies are flagged. A sale told twice within one release, by the same test, is flagged the same way.
  Did not take place: the reading's quoted sentence for the sale says the deal did not happen ("not take place", "never took place",
    "did not take place", "not taking place", "fell through", "did not occur", "never occurred", "was not completed", "never completed").
  Agreed: the reading's deal field says agreed rather than completed; reported, and covered by 159's existing "completed only" spec.
Writes a flag file in 159's DOJ_EXCLUDE form (key, tx, bundle, duplicate), duplicate = 1 for a repeat or a sale that did not take
place, and prints counts. The flag file holds release keys only, no names; it stays among the downloaded sources beside the panel.
Usage:  python -I code/247_doj_repeats_offers.py PANEL_CSV READINGS_JSONL RELEASES_JSONL_GZ OUT_FLAGS_CSV
"""
import gzip
import json
import re
import sys

import pandas as pd

panelf, readingsf, relf, outf = sys.argv[1:5]
p = pd.read_csv(panelf, dtype={"fips": str, "loc_fips": str})
info = {}
for line in open(readingsf, encoding="utf-8"):
    r = json.loads(line)
    for k, s in enumerate((r.get("out") or {}).get("sales") or []):
        info[f"{r['custom_id']}#{k}"] = (s.get("date") or "", s.get("quote") or "", s.get("deal") or "")
p["date"] = p.key.map(lambda k: info.get(k, ("", "", ""))[0])
p["quote"] = p.key.map(lambda k: info.get(k, ("", "", ""))[1])
p["full_date"] = p.date.where(p.date.str.match(r"^\d{4}-\d{2}-\d{2}$"), "")
NOT = re.compile(r"not tak\w* place|never took place|did not take place|fell through|did not occur|never occurred|was not completed|never completed", re.I)
p["did_not_happen"] = p.quote.str.contains(NOT)
want = set(p.uuid)
rdate = {}
for line in gzip.open(relf, "rt", encoding="utf-8"):
    r = json.loads(line)
    if r["uuid"] in want:
        rdate[r["uuid"]] = int(r["date"] or 0)
p["rdate"] = p.uuid.map(rdate).fillna(0)
p["basis_rank"] = p.loc_source.map({"sale": 0, "dealing": 1, "residence": 2}).fillna(3)

core = ["drug", "quantity", "unit", "price_usd", "state"]
p["sig"] = p[core].apply(lambda r: "|".join(map(str, r.tolist())), axis=1)
flag = pd.Series(False, index=p.index)
first_of = {}
for _, g in p.groupby("sig"):
    if len(g) < 2:
        continue
    g = g.sort_values(["basis_rank", "rdate"])
    kept = []
    for i, r in g.iterrows():
        dup = None
        for j in kept:
            q = p.loc[j]
            same = (r.full_date and q.full_date and r.full_date == q.full_date) or \
                   ((not r.full_date or not q.full_date) and r.year == q.year and isinstance(r.loc_fips, str) and r.loc_fips == q.loc_fips)
            if same:
                dup = j
                break
        if dup is None:
            kept.append(i)
        else:
            flag[i] = True
            first_of[i] = dup
p["repeat"] = flag
p["repeat_across"] = [bool(f) and p.loc[first_of[i], "uuid"] != p.loc[i, "uuid"] if f else False for i, f in flag.items()]

used = p[p.group.isin(["hub", "conn", "near", "far"]) & (p.year >= 2010) &
         p.drug.isin(["fentanyl", "heroin and fentanyl", "heroin", "methamphetamine", "cocaine", "crack cocaine"])]
def line(x, label):
    print(f"{label}: sales {len(x):,}; repeats {int(x.repeat.sum())} ({int(x.repeat_across.sum())} across releases); "
          f"did not take place {int(x.did_not_happen.sum())}; agreed, not shown completed {int((x.deal == 'agreed').sum())}; "
          f"off the network among repeats {int((x.repeat & x.group.isin(['near', 'far'])).sum())}, "
          f"among did-not-happen {int((x.did_not_happen & x.group.isin(['near', 'far'])).sum())}")
line(p, "whole panel")
line(used, "placed trafficked-drug sales from 2010 (the price models' pool before their size rules)")
out = p[p.repeat | p.did_not_happen][["key", "tx"]].assign(bundle=0, duplicate=1)
out.to_csv(outf, index=False)
print("flagged for exclusion:", len(out))
