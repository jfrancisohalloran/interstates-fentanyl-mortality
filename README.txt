CODE FOR "FENTANYL'S ARRIVAL ALONG THE INTERSTATES: THE TIMING AND LEVEL OF COUNTY DEATH RATES, 2010-2024"

Version 6, 23 December 2026. It adds three scripts and one input (steps 12 and 13 below). code/280_county_race.py gives each
county's shares of Black and of Hispanic residents in 2010, out/county_race_2010.csv. code/281_plan_drug_test_race.R tests
whether fentanyl deaths rose more on the 1947 plan's routes than deaths from other drugs, and adds the two shares to the
national models. code/282_dea_heroin_price_plan.py compares heroin's price and purity on those routes in DEA's purchases.
code/107_unsup_late_levels.py gains an option, COUNTY_RACE, that adds the two shares to the six states' models; without it
its results are unchanged. One comment in code/277_plan_refit_weighted.R is corrected: the national model already weights
counties by population, so that script's weighted row weights them a second time. No other script changed.
Version 5, of 22 December 2026, added three scripts that reproduce the estimates on the 1947 plan's routes from separate
code (code/277 to code/279; step 11 below). Version 4, of 18 December 2026, gave plain names to files and folders that
earlier versions named after working folders and labels, and changed no calculation. The model inputs have been in
data/mechanism_inputs/ since then.
The further checks on Table 1's model are code/83_table1_extensions.R, with the outputs extension_models.csv and
extension_tests.csv, and code/224_timing_review.py writes out/halfyear/timing_variants.csv. code/140_supply_replication.R reads
its sources from data/raw/ under the names listed below; in versions 1 to 3 it stopped at its first lines, because the public
copy named their folder through a variable it never set. code/57_mech_inputs.py reads data/raw/arcos_county_year.csv, and
code/160_ohio_prices.py looks for data/osam_region_prices.csv when no file is named. code/130_harder_figures.py and
code/215_re_pooling.py each read one input from out/halfyear/, like the other outputs. The cluster job files name their output
folder, job and log plainly. Comments changed in 85 scripts. They no longer cite planning documents, drafts or question labels,
and they state each prediction, reading rule and option without the dates and order in which these were written down. Some
opening descriptions that earlier versions had cut short are given in full. Version 3, of 17 December 2026, differed from
version 2 only in the comments of 21 scripts, which describe their data sources instead of naming working folders. Version 2
differed from version 1 of 6 December 2026 only in code/271_plan_event_figure.py, which places Figure 3's legend above the
plot.

WHAT THIS ARCHIVE HOLDS

This archive holds the code behind the numbers of the article and its supplement, and the small derived inputs that hold no
death counts and no names. Each script's opening comment says what it does, what it reads and how to run it. The code is
released under the MIT licence in LICENSE, and MANIFEST.sha256 gives a SHA-256 checksum for every other file.

The archive holds none of the CDC WONDER death counts. WONDER's data-use terms prohibit publishing counts of one to nine deaths,
so each user pulls the county files from WONDER, as the next section says. The structured readings of the Justice Department's
press releases and the price panel built from them are not included because they name defendants. The states' and medical
examiners' unsuppressed series, Indiana's laboratory file and DEA's STRIDE purchases are public and are obtained from their
publishers, as the scripts that read them say in their headers.

SOFTWARE

R 4.5 with data.table and fixest, and mgcv for some timing scripts. Python 3.13 with pandas, numpy, scipy, statsmodels and
matplotlib. The scripts were run with python3.13 -I, which ignores user-installed packages. The zero-effect simulations, the
timing simulators and the spread simulations took hours on a computing cluster; the commands below run on a laptop. The four
.slurm files are the cluster jobs for the imputation simulations and the shift-and-scale checks the supplement cites; they
assume a SLURM cluster with the archive copied to $WORK/run.

In the comments, section numbers and labels such as 39d name steps of the analysis in the order it was carried out. The
article and its supplement describe each test in full.

THE CDC WONDER FILES

Open https://wonder.cdc.gov and accept the data-use terms. Every file is a county-by-year table: group by County, then Year;
underlying cause of death Drug/Alcohol Induced Causes D1 to D4 (X40-X44, X60-X64, X85, Y10-Y14); Show Totals off; Show Zero
Values on; Show Suppressed Values on. Save each as a tab-separated file with the columns fips, year, deaths and population,
where fips is the five-digit county code and suppressed cells read "Suppressed". The article's files were retrieved between
27 October and 6 December 2026.

Put these in data/mechanism_inputs/:
  wonder_mcd_synth_t404.tsv         Multiple Cause of Death 1999-2020, years 2010-2020, multiple cause T40.4
  wonder_sr_synth_2018_2024.tsv     Multiple Cause of Death 2018-2024, Single Race, years 2018-2024, multiple cause T40.4
  wonder_mcd_heroin_t401.tsv        as the first, multiple cause T40.1
  wonder_sr_heroin_2018_2024.tsv    as the second, multiple cause T40.1
  wonder_mcd_heroin_and_fent_t401_x_t404.tsv and wonder_sr_heroin_and_fent_2018_2024.tsv
                                    as the two above, with T40.1 in the first box and T40.4 in the "and" box
  wonder_mcd_rx_t402_t403.tsv       as the first, multiple cause T40.2 or T40.3
  wonder_mcd_stim_t436.tsv          Multiple Cause of Death 1999-2020, years 2010-2017, multiple cause T43.6
  wonder_sr_stim_2018_2024.tsv      Multiple Cause of Death 2018-2024, Single Race, years 2018-2024, multiple cause T43.6

Put this in data/:
  wonder_ucd_od_county_year.tsv     Underlying Cause of Death 1999-2020, years 2010-2020, no multiple-cause restriction

code/273_clean_wonder_stim.py shows how WONDER's exports become these files; the same steps serve for every file.

THE DERIVED INPUTS

data/mechanism_inputs/frame.csv holds one row per county with the covariates the models use: state, urban-rural category, the
economic distress index of 2000, log prescribing, interstate density, courier employment, night-time lights, urban share and
population density. data/mechanism_inputs/test1_county.csv, county_roads.csv, county_volume.csv, mail_facilities.csv and
neighbours_queen.csv hold the road, freight, postal and adjacency measures built from Census, National Highway Planning
Network, Freight Analysis Framework and TIGER files by code/01_build_county.py to code/04_simple_measures.py,
code/31_mail_facilities.py and code/131_county_volume.py. county_layer.csv groups counties by named drug market, interstate
and distance to an interstate, from the National Drug Intelligence Center's 2007 market analyses. frame_covariates.csv holds
each county's white population and urban share by year.

data/mechanism_inputs/arrival_halfyear.csv gives each state's fentanyl arrival date from the National Forensic Laboratory
Information System's public query system, pulled on 29 October 2026: the first half-year in which fentanyl made 1% of the
top-50 drug reports and stayed there the next half-year (arr_p1_persist), and the first half-year it appeared (arr_p05).
arrival_dqs.csv gives annual dates. NFLIS revises its data, so a fresh pull will differ slightly.

out/plan1947.csv is each county's kilometres and density of the 1947 national interstate plan, from code/40_plan1947.py.
data/pop1950/cencounts.csv is the Census Bureau's county populations of 1900 to 1990, compiled by Richard L. Forstall, as
the NBER distributes it at https://data.nber.org/census/population/cencounts/ with its notes. data/spread/ holds the county
attributes and the county-to-county road travel-time matrix (T.bin) the timing and spread scripts read, and the Census 2010
county centres of population. data/index/index_2010.csv holds the economic distress index built from the 2000 census and from
the 2008-2012 American Community Survey. data/heroin_market_state.csv marks the white-powder and black-tar heroin states.
out/county_race_2010.csv holds each county's shares of non-Hispanic Black and of Hispanic residents in July 2010, which
code/280_county_race.py takes from the Census Bureau's population estimates, file cc-est2019-alldata.csv at
https://www2.census.gov/programs-surveys/popest/datasets/2010-2019/counties/asrh/.

RUN ORDER

Run every command from the archive's top folder. Outputs go to out/halfyear and out/supply; create them first with
mkdir -p out/halfyear out/supply out/figures. Each step stands alone unless it says otherwise.

1. The national model with suppressed counts set to fixed values, seconds:
     ARRIVAL_CLOCK=halfyear Rscript code/77_table1.R data/mechanism_inputs out/halfyear/paper_table1.csv
2. The national model by the censored likelihood, where the gradient opens, and Table 1's rows, minutes:
     Rscript code/250_gradient_timing_em.R data/mechanism_inputs out/halfyear/gradient_timing_em.csv
     Rscript code/252_table1_rows_em.R data/mechanism_inputs out/halfyear/table1_rows_em.csv
   Their bootstrap takes about an hour for 120 resamples:
     Rscript code/251_gradient_timing_boot.R data/mechanism_inputs arr_p05 120 out/halfyear/gradient_timing_boot_p05.csv
3. The national model with suppressed counts imputed, tens of minutes:
     ARRIVAL_CLOCK=halfyear Rscript code/84_table1_mi.R data/mechanism_inputs out/halfyear/table1_mi.csv
4. Lags of other places' deaths and the heroin placebo. The lags need Meta's county-pair Social Connectedness Index file
   (https://data.humdata.org/dataset/social-connectedness-index, CC0):
     Rscript code/258_table1_lags_em.R data/mechanism_inputs data/spread <path to us_counties.csv> data/spread/cenpop2010.txt out/halfyear/table1_lags_em.csv
     Rscript code/259_heroin_placebo_em.R data/mechanism_inputs out/halfyear/table1_heroin_placebo_em.csv
     TABLE1_OUTCOME=heroin_nofent ARRIVAL_CLOCK=halfyear Rscript code/77_table1.R data/mechanism_inputs out/halfyear/paper_table1_heroin_nofent.csv
5. Truck traffic:
     ARRIVAL_CLOCK=halfyear Rscript code/132_volume_table1.R data/mechanism_inputs out/halfyear/volume_table1.csv
6. Timing, within-state slopes and size, and timing with 1950 county size and on the 1947 plan, seconds each:
     python3.13 -I code/127_timing_variance.py real out/halfyear
     python3.13 -I code/260_timing_pop1950.py data/pop1950/cencounts.csv out/halfyear/timing_pop1950.csv
     python3.13 -I code/261_timing_pop1950_split.py data/pop1950/cencounts.csv out/halfyear/timing_pop1950_split.csv
     python3.13 -I code/262_timing_plan1947.py data/pop1950/cencounts.csv out/halfyear/timing_plan1947.csv
7. The 1947 plan's national height, event study and heroin placebo, about 15 minutes each:
     A="data/mechanism_inputs data/wonder_ucd_od_county_year.tsv out/plan1947.csv out/county_layer.csv data/pop1950/cencounts.csv"
     Rscript code/263_plan_height_em.R $A out/halfyear/plan_height_em.csv
     CLOCK=arr_p05 Rscript code/263_plan_height_em.R $A out/halfyear/plan_height_em_p05.csv
     Rscript code/268_plan_step_placebo_em.R $A out/halfyear/plan_step_placebo_em.csv
     CLOCK=arr_p05 Rscript code/268_plan_step_placebo_em.R $A out/halfyear/plan_step_placebo_em_p05.csv
     python3.13 -I code/271_plan_event_figure.py
8. Psychostimulant deaths on the 1947 plan, and the year profiles of both drugs:
     CLOCK=arr_p05 OUTCOME_MCD=wonder_mcd_stim_t436.tsv OUTCOME_SR=wonder_sr_stim_2018_2024.tsv Rscript code/263_plan_height_em.R $A out/halfyear/plan_height_em_stim_p05.csv
     OUTCOME_MCD=wonder_mcd_stim_t436.tsv OUTCOME_SR=wonder_sr_stim_2018_2024.tsv Rscript code/263_plan_height_em.R $A out/halfyear/plan_height_em_stim.csv
     OUTCOME_MCD=wonder_mcd_synth_t404.tsv OUTCOME_SR=wonder_sr_synth_2018_2024.tsv Rscript code/274_plan_year_profile.R $A out/halfyear/plan_year_profile.csv fentanyl
     OUTCOME_MCD=wonder_mcd_stim_t436.tsv OUTCOME_SR=wonder_sr_stim_2018_2024.tsv Rscript code/274_plan_year_profile.R $A out/halfyear/plan_year_profile.csv psychostimulants
   code/274 appends to its output, so delete the output before the first of the two runs.
9. The same estimates on zero-effect worlds. The worlds come from code/80_validate_table1.R with its seeds; code/266 fits
   the plan's height on each and code/270 summarises them. These take hours.
10. The figures, from the outputs above: python3.13 -I code/130_harder_figures.py
   For the imputed estimate's interval it reads out/halfyear/sim_mi_summary.csv, which code/231_sim_mi_summary.py writes from
   the simulations of code/221_sim_imputed.slurm.
11. The estimates on the 1947 plan's routes from separate code, with their own data assembly and estimation, about 5 minutes
   each: fentanyl deaths, also with a second weighting by population; heroin deaths without fentanyl; and psychostimulant
   deaths:
     Rscript code/277_plan_refit_weighted.R rows out/halfyear/plan_refit_weighted.csv
     Rscript code/278_refit_other_drugs.R heroin out/halfyear/refit_heroin_plan.csv
     Rscript code/278_refit_other_drugs.R stim out/halfyear/refit_stim_plan.csv
   code/279_refit_price_plan.py does the same for the prices, in Python, and adds three stress tests. It reads the price
   panel, which this archive does not include, and takes data/mechanism_inputs/frame_covariates.csv as its COUNTIES_CSV.
12. Fentanyl against the other drugs on the 1947 plan's routes, with every state left out in turn. The first three commands
   take about 8 minutes each:
     Rscript code/281_plan_drug_test_race.R states fent out/halfyear/plan_states_fent.csv
     Rscript code/281_plan_drug_test_race.R states stim out/halfyear/plan_states_stim.csv
     Rscript code/281_plan_drug_test_race.R states heroin out/halfyear/plan_states_heroin.csv
     Rscript code/281_plan_drug_test_race.R difference out/halfyear/plan_states_fent.csv out/halfyear/plan_states_stim.csv out/halfyear/plan_states_heroin.csv out/halfyear/plan_drug_difference.csv
13. Racial composition held constant, in the national models, about 5 minutes, and in six states' unsuppressed counts,
    seconds:
     Rscript code/281_plan_drug_test_race.R race out/county_race_2010.csv out/halfyear/race_control.csv
     COUNTY_RACE=out/county_race_2010.csv python3.13 -I code/107_unsup_late_levels.py
   The second reads the states' files, as the next paragraph says. To build the two shares again:
     python3.13 -I code/280_county_race.py cc-est2019-alldata.csv data/mechanism_inputs/frame.csv out/county_race_2010.csv
   code/282_dea_heroin_price_plan.py reads the panel of DEA's purchases that code/245_stride_panel.py writes, which this
   archive does not include.

The unsuppressed state and medical-examiner tests (code/96, 98, 102 to 107, 112, 117, 165, 215, 225, 267 and 269), the
Indiana laboratory clock (code/237), the record-level timing (code/93 and 94) and the price tests (code/158, 159, 189, 226,
245 to 249, 272, 279 and 282) read files obtained from their publishers. Each names its inputs in its opening comment.

code/140_supply_replication.R reads Indiana's laboratory file in data/raw/in_isp_lab/, the panels data/unsup/places.csv and
in_lab.csv that code/96_unsup_panels.py builds, and the inputs in data/mechanism_inputs/. It reads its other sources from
data/raw/, or from the folder SUPPLY_RAW names, under these names:
  wisconsin_drug_cases.csv              county, year, drug and count of drug types identified, by the year the case closed,
                                        2016-2025, from the Wisconsin State Crime Laboratories' Drug Case Dashboard
  pennsylvania_opioid_seizures.csv      Opioid Seizures and Arrests by county and quarter, Pennsylvania State Police, as Open
                                        Data PA exports dataset wmgc-6qvd
  virginia_seized_drugs.csv             district, year, substance, count, population and rate of submissions by court
                                        district, from the Virginia Department of Forensic Science's Seized Drug Dashboard
  virginia_court_districts.csv          district and fips: the localities in each of Virginia's 32 court districts
  pennsylvania_nflis_exhibits_2017.csv  fips, fentanyl_frs_exhibits_2017 and heroin_exhibits_2017, read off the county maps of
                                        DEA Philadelphia's Opioid Threat in Pennsylvania (2018)
  pennsylvania_odin_overdoses.csv       the Overdose Information Network's table of overdose victims, Open Data PA dataset
                                        hbkk-dwy3, as the Internet Archive kept it on 2 November 2024
  nibrs_county_year_drug.csv            optional: fips, year, suspected_drug_code and incidents of drug seizures from the
                                        FBI's NIBRS files; the NIBRS part runs only when this file is there
code/160_ohio_prices.py reads data/osam_region_prices.csv unless another file is named: street prices by region, drug, unit and
report from the Ohio Substance Abuse Monitoring Network's reports, with the columns report, region, drug, unit, grams,
usd_per_g_low, usd_per_g_high and flag. The archive does not include that file.

FILES

code/      the analysis scripts, numbered roughly in the order they were written
data/      the derived inputs described above
out/       the 1947 plan's county measure and the county groups
LICENSE    the MIT licence
MANIFEST.sha256  a checksum for every other file
