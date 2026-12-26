#!/usr/bin/env bash
# Downloads the public inputs that need no sign-in, under the names by which the scripts read them.
# CDC WONDER and NFLIS's Public Data Query System have terms of use to accept, so they are not
# fetched here; README.txt gives the exact query settings.
# Usage: bash code/00_download.sh [DATA_DIR]   (default: data/raw)
set -euo pipefail
D="${1:-data/raw}"; mkdir -p "$D"; cd "$D"
# An address that fails stops the script and saves nothing. Files already fetched are skipped, so it can be run again.
get() { [ -s "$2" ] || curl -fsSL --retry 3 -o "$2" "$1"; }

# Census "USA Counties" compendium (2000 SF3 covariates), all files + dictionary
mkdir -p usac; B=https://www2.census.gov/library/publications/2011/compendia/usa-counties/excel
for f in $(curl -sSL "$B/" | grep -o 'href="[A-Za-z][A-Za-z0-9_]*\.xls"' | sed 's/href="//;s/"//'); do get "$B/$f" "usac/$f"; done

# USDA ERS codes
get "https://www.ers.usda.gov/media/5770/2003-rural-urban-continuum-codes.xls?v=35797" rucc2003.xls
get "https://www.ers.usda.gov/media/6177/2004-county-typology-codes.xls?v=30009" typology2004.xls

# CDC county opioid dispensing rates, 2009-2011 (archived pages)
for y in 2009 2010 2011; do get "https://archive.cdc.gov/www_cdc_gov/drugoverdose/rxrate-maps/county$y.html" "rx$y.html"; done

# NCHS model-based county drug poisoning mortality (smoothed), 2010-2021
get "https://data.cdc.gov/resource/rpvx-m2md.csv?\$limit=200000&\$where=year%20in('2014','2015','2016')" nchs_drug_county.csv
get "https://data.cdc.gov/resource/rpvx-m2md.csv?\$limit=200000&\$where=year%20between%20'2010'%20and%20'2021'" nchs_drug_county_all.csv

# Census geography
G=https://www2.census.gov/geo/tiger
get "$G/GENZ2015/shp/cb_2015_us_county_500k.zip" cb_2015_us_county_500k.zip
get "$G/GENZ2015/shp/cb_2015_us_county_20m.zip" cb_2015_us_county_20m.zip
get "$G/TIGER2015/RAILS/tl_2015_us_rails.zip" tl_2015_us_rails.zip
get https://www2.census.gov/geo/docs/reference/cenpop2010/county/CenPop2010_Mean_CO.txt cenpop2010.txt
get https://www2.census.gov/geo/docs/reference/ua/PctUrbanRural_County.txt pct_urban_county_2010.txt

# FHWA Freight Analysis Framework 4 network and 2012 assignment. The agency's own address, which follows id_/ below, returned an
# error in December 2026. These are the Internet Archive's copies, with the same SHA-1 checksums as the files used here.
mkdir -p faf4; W=https://web.archive.org/web; F=https://ops.fhwa.dot.gov/freight/freight_analysis/faf/faf4/netwkdbflow/network/esri
get "$W/20161102104205id_/$F/faf4_esri_arcgis.zip" faf4/faf4.zip
get "$W/20201019231401id_/$F/assignment_results.zip" faf4/assignment_results.zip
(cd faf4 && unzip -oq faf4.zip && unzip -oq assignment_results.zip -d assign)

# BTS border crossings: ports, Mexican-border personal vehicles and trains, 2013-15
get "https://data.bts.gov/resource/keg4-3bc2.csv?\$select=port_name,state,port_code,border,latitude,longitude&\$group=port_name,state,port_code,border,latitude,longitude&\$limit=5000" bts_ports.csv
[ -s bts_mex_vol.csv ] || curl -sSG -o bts_mex_vol.csv "https://data.bts.gov/resource/keg4-3bc2.csv" \
  --data-urlencode "\$select=port_name,port_code,measure,sum(value) as total" \
  --data-urlencode "\$where=border='US-Mexico Border' AND date between '2013-01-01T00:00:00' and '2015-12-31T00:00:00'" \
  --data-urlencode "\$group=port_name,port_code,measure" --data-urlencode "\$limit=5000"
[ -s bts_mex_rail.csv ] || curl -sSG -o bts_mex_rail.csv "https://data.bts.gov/resource/keg4-3bc2.csv" \
  --data-urlencode "\$select=port_name,port_code,measure,sum(value) as total" \
  --data-urlencode "\$where=border='US-Mexico Border' AND date between '2013-01-01T00:00:00' and '2015-12-31T00:00:00' AND measure in('Trains','Train Passengers','Rail Containers Loaded','Rail Containers Empty')" \
  --data-urlencode "\$group=port_name,port_code,measure" --data-urlencode "\$limit=5000"

# USACE principal ports
[ -s principal_ports.geojson ] || curl -sSG -o principal_ports.geojson \
  "https://services7.arcgis.com/n1YM8pTrFmm7L4hs/ArcGIS/rest/services/Principal_Ports/FeatureServer/0/query" \
  --data-urlencode "where=1=1" --data-urlencode "outFields=*" --data-urlencode "f=geojson"

# NFLIS FOIA state-year files (Zoorob 2019 replication; Harvard Dataverse) and the
# 2011-16 item/state-level files (doi:10.7910/DVN/B3GUAE)
mkdir -p nflis
get https://dataverse.harvard.edu/api/access/datafile/3426433 nflis/zoorob_repl.zip
(cd nflis && unzip -oqj zoorob_repl.zip nflis_dataverse/FOIA_StateLevelData_20112016.txt nflis_dataverse/fent2017nflis.csv nflis_dataverse/heroin2017nflis.csv)
get https://dataverse.harvard.edu/api/access/datafile/4163732 nflis/itemlevel.Rdata
get https://dataverse.harvard.edu/api/access/datafile/4163728 nflis/statelevel.Rdata

# Census County Business Patterns 2008, 2010, 2012
mkdir -p cbp; for y in 08 10 12; do get "https://www2.census.gov/programs-surveys/cbp/datasets/20$y/cbp${y}co.zip" "cbp/cbp${y}co.zip"; done

# Harmonized DMSP/VIIRS night lights, 2010-2012 (Li et al., figshare 9828827)
mkdir -p ntl
get https://ndownloader.figshare.com/files/17626022 ntl/ntl_2010.tif
get https://ndownloader.figshare.com/files/17626025 ntl/ntl_2011.tif
get https://ndownloader.figshare.com/files/17626031 ntl/ntl_2012.tif

# 1947 Interstate Highway Plan (Brinkman and Lin; NBER highway data page)
mkdir -p hwy1947; get https://www.nber.org/data/transportation/HighwayData/1947-Interstate-Highway-Plan.zip hwy1947/plan1947.zip
(cd hwy1947 && unzip -oq plan1947.zip -x '__MACOSX/*')

# Meta Social Connectedness Index, US county pairs (Humanitarian Data Exchange)
mkdir -p sci; get "https://data.humdata.org/dataset/e9988552-74e4-4ff4-943f-c782ac8bca87/resource/97dc352f-c9c5-47d6-a6ef-88709e14006c/download/us_counties.csv" sci/us_counties.csv

# Census 2015 Gazetteer of places (geocodes the NDIC market cities, section 23)
mkdir -p gazetteer; get https://www2.census.gov/geo/docs/maps-data/data/gazetteer/2015_Gazetteer/2015_Gaz_place_national.zip gazetteer/2015_Gaz_place_national.zip && (cd gazetteer && unzip -oq 2015_Gaz_place_national.zip)

# These sources have their own scripts: 51_pull_census.py (it needs a Census Bureau API key),
#   52_pull_people_flows.py, 53_pull_freight.py and 54_pull_health.py.
# State series for checking the arrival dates (section 28):
#   python -I code/61_pull_pa_psp.py, 62_pull_virginia.py and 63_pull_florida_me.py

echo "Public downloads complete in $D. The FRA rail network is fetched by code/12_get_rail.py;"
echo "The CDC WONDER and NFLIS tables have to be requested on their own pages (README.txt)."
