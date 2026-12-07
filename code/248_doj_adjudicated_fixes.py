"""Corrections to the press-release price panel from a check of 27 sampled sales against their releases.

Applied elsewhere: sales 12 and 16 counted once and sale 24 dropped (code/247's flags).
Applied here: under rule R3 ("the dealing in general" means the seller's own dealing area), sale 19 of the
27-sale check, which had been left unplaced, is placed in Silver Spring, MD (Montgomery County, 24031), on the basis
of the dealing in general. Its group comes from out/county_layer.csv. Under rule R4, sale 8 of the 27-sale check,
placed by the seller's home (North Providence, RI), is placed by the dealing in general instead, at the Pawtucket stash
house the release names. Both towns are in Providence County, so the county and every estimate are unchanged. Offers
stay in the price panel.
Writes a corrected copy of the panel; the original stays unchanged.
Usage:  python -I code/248_doj_adjudicated_fixes.py PANEL_CSV COUNTY_LAYER_CSV OUT_PANEL_CSV
"""
import sys

import pandas as pd

panelf, layf, outf = sys.argv[1:4]
FIXES = [dict(key="a718d6b9-8a8c-40fd-8e79-052eb94c4dc8#2", town="Silver Spring", state="MD", loc_fips="24031",
              loc_source="dealing", place_basis="stated for the deals generally",
              source="check of sampled sales, sale 19, rule R3, 2026-12-02"),
         dict(key="456ec1e1-421b-4a2c-bb4a-ce113e89f6c1#0", town="Pawtucket", state="RI", loc_fips="44007",
              loc_source="dealing", place_basis="stated for the deals generally",
              source="check of sampled sales, sale 8, rule R4, 2026-12-02")]
p = pd.read_csv(panelf, dtype={"fips": str, "loc_fips": str})
lay = pd.read_csv(layf, dtype={"fips": int})
lay["fips"] = lay.fips.map(lambda v: f"{v:05d}")
lay["group"] = lay[["hub", "conn", "near", "far"]].fillna(0).idxmax(axis=1)
grp = lay.set_index("fips").group
p["fix_source"] = ""
for f in FIXES:
    i = p.index[p.key == f["key"]]
    assert len(i) == 1, f["key"]
    i = i[0]
    print("before:", p.loc[i, ["town", "state", "loc_fips", "loc_source", "group"]].to_dict())
    for c in ("town", "state", "loc_fips", "loc_source", "place_basis"):
        p.loc[i, c] = f[c]
    p.loc[i, "group"] = grp[f["loc_fips"]]
    p.loc[i, "fix_source"] = f["source"]
    print("after: ", p.loc[i, ["town", "state", "loc_fips", "loc_source", "group"]].to_dict())
p.to_csv(outf, index=False)
print("corrections applied:", len(FIXES))
