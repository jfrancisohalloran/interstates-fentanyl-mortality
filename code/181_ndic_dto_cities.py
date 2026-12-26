"""H4, cartel territory (section 47), the cartel coding, part 2: Mexican cartels' presence before fentanyl,
from NDIC's Situation Report "Cities in Which Mexican DTOs Operate Within the United States" (April 11, 2008; 2008-S0787-005), Appendix B,
"U.S. Locations With a Reported Mexican DTO Presence and the Mexican Drug Cartel Affiliation": 195 cities in 49 states, each with the cartels
law enforcement reported there (Federation, the Sinaloa-led alliance; Gulf Coast; Juarez; Tijuana) or NA where no affiliation was identified.
The table is read from the report's HTML. Cities are placed in counties as 158 places towns: the Census 2023 Gazetteer's place (else county
subdivision) internal point, in the county that contains it; Connecticut's cities get their counties before 2022, which the frame uses,
and New York City is each of its five boroughs.
Then 180's county file is joined, and the moderators 174 reads are added.
Writes:
  CITIES_OUT  one row per city: state, city, affiliation (as printed), federation, gulf, juarez, tijuana, unidentified, fips, match.
  COUNTY_OUT  180's columns, plus dto_2008 (any listed city), fed_2008, gulf_2008, juarez_2008, tijuana_2008 (a city with that cartel) and
              cities_2008, for every county; 0 where no city is listed.
Usage (repo root):  python3 -E code/181_ndic_dto_cities.py APPENDB_HTM PLACE_LOOKUP_CSV DIVISIONS_CSV CITIES_OUT COUNTY_OUT
"""
import html
import re
import sys
from pathlib import Path

import pandas as pd

appb, lookup, divs, cities_out, county_out = sys.argv[1:6]
src = {}
exec(open(Path(__file__).with_name("158_doj_panel.py")).read().split("def lookup")[0], src)   # 158's name normaliser and state codes
norm, ABBR = src["norm"], src["ABBR"]
lk = pd.read_csv(lookup, dtype={"fips": str})
rank = {"place": 0, "alias": 1, "cousub": 2}
lk = lk[lk.kind.isin(rank)].assign(r=lambda d: d.kind.map(rank)).sort_values("r").drop_duplicates(["state", "key"])
where = lk.set_index(["state", "key"])[["fips", "kind"]]
# names the Gazetteer gives differently
ALIAS = {("TN", "nashville"): "nashvilledavidson", ("KY", "louisville"): "louisvillejefferson county", ("KY", "lexington"): "lexingtonfayette",
         ("GA", "augusta"): "augustarichmond county", ("GA", "athens"): "athensclarke county", ("HI", "honolulu"): "urban honolulu",
         ("ID", "boise"): "boise city", ("GA", "macon"): "maconbibb county", ("NY", "new york city"): "new york",
         ("CO", "greely"): "greeley", ("SC", "colombia"): "columbia", ("TX", "big springs"): "big spring"}   # the report's spellings
MANUAL = {("AZ", "sasabe"): "04019", ("CA", "otay mesa"): "06073", ("CA", "san ysidro"): "06073"}   # border places with no Census place:
                                                                                                # Pima County; San Diego's neighbourhoods
CT = {"hartford": "09003", "new haven": "09009", "bridgeport": "09001", "stamford": "09001", "waterbury": "09009", "norwalk": "09001",
      "danbury": "09001", "new britain": "09003", "meriden": "09009", "new london": "09011"}   # Connecticut's counties before 2022

t = open(appb, encoding="latin-1").read()
rows, st = [], None
for r in re.findall(r"<tr[^>]*>(.*?)</tr>", t, re.S | re.I):
    c = [re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", x))).strip() for x in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, re.S | re.I)]
    if len(c) == 1 and c[0] in ABBR:
        st = ABBR[c[0]]
    elif len(c) == 2 and c[0] != "City/State":
        rows.append(dict(state=st, city=c[0], affiliation=c[1]))
d = pd.DataFrame(rows)
for k, w in (("federation", "Federation"), ("gulf", "Gulf"), ("juarez", "Ju"), ("tijuana", "Tijuana")):
    d[k] = d.affiliation.str.contains(w).astype(int)
d["unidentified"] = (d.affiliation == "NA").astype(int)


def place(row):
    k = norm(row.city)
    if row.state == "CT" and k in CT:
        return CT[k], "Connecticut county before 2022"
    if (row.state, k) in MANUAL:
        return MANUAL[(row.state, k)], "by hand"
    for key in (ALIAS.get((row.state, k), k), k):
        if (row.state, key) in where.index:
            f, kind = where.loc[(row.state, key)]
            return f, kind
    return None, None


d[["fips", "match"]] = d.apply(lambda r: pd.Series(place(r)), axis=1)
nyc = (d.state == "NY") & d.city.str.lower().isin(["new york", "new york city"])      # the city, not the borough its internal point is in
d = pd.concat([d[~nyc], *[d[nyc].assign(fips=f, match="New York City, each borough") for f in ("36005", "36047", "36061", "36081", "36085")]],
              ignore_index=True)
miss = d[d.fips.isna()]
print(f"{(~d.duplicated(['state', 'city'])).sum()} cities in {d.state.nunique()} states; placed {d.fips.notna().sum()}; not placed: {miss[['state', 'city']].values.tolist()}")
print("cities by cartel:", d.drop_duplicates(["state", "city"])[["federation", "gulf", "juarez", "tijuana", "unidentified"]].sum().to_dict())
assert not (d.state == "CT").any() or d[d.state == "CT"].fips.str.startswith("090").all(), d[d.state == "CT"]
d.to_csv(cities_out, index=False)

g = d[d.fips.notna()].groupby("fips").agg(cities_2008=("city", "size"), fed_2008=("federation", "max"), gulf_2008=("gulf", "max"),
                                          juarez_2008=("juarez", "max"), tijuana_2008=("tijuana", "max"))
c = pd.read_csv(divs, dtype={"fips": str}).merge(g, on="fips", how="left")
c[g.columns] = c[g.columns].fillna(0).astype(int)
c["dto_2008"] = (c.cities_2008 > 0).astype(int)
c = c[["fips", "state", "county", "division", "division_rule", "dominant_cartel", "sinaloa_div", "map_class", "map_agree", "map_px",
       "dto_2008", "fed_2008", "gulf_2008", "juarez_2008", "tijuana_2008", "cities_2008"]]
c.to_csv(county_out, index=False)
print("counties with a listed city:", int(c.dto_2008.sum()), "| by cartel:", c[["fed_2008", "gulf_2008", "juarez_2008", "tijuana_2008"]].sum().to_dict())
print("Federation counties by division cartel:", c.groupby("dominant_cartel", dropna=False).fed_2008.agg(["sum", "size"]).to_dict("index"))
