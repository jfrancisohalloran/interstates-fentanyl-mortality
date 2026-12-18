CODE FOR "FENTANYL'S ARRIVAL ALONG THE INTERSTATES: THE TIMING AND LEVEL OF COUNTY DEATH RATES, 2010-2024"

Version 3, 17 December 2026. It differs from version 2 only in the comments of 21 scripts, which now describe their data
sources instead of naming working folders; code/200_cv_poisoning_check.py has a new opening comment that lists its inputs. No
code changed. Version 2 differed from version 1 of 6 December 2026 only in code/271_plan_event_figure.py, which places
Figure 3's legend above the plot.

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

Put these in data/swan_mech/:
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

data/swan_mech/frame.csv holds one row per county with the covariates the models use: state, urban-rural category, the
economic distress index of 2000, log prescribing, interstate density, courier employment, night-time lights, urban share and
population density. data/swan_mech/test1_county.csv, county_roads.csv, county_volume.csv, mail_facilities.csv and
neighbours_queen.csv hold the road, freight, postal and adjacency measures built from Census, National Highway Planning
Network, Freight Analysis Framework and TIGER files by code/01_build_county.py to code/04_simple_measures.py,
code/31_mail_facilities.py and code/131_county_volume.py. county_layer.csv groups counties by named drug market, interstate
and distance to an interstate, from the National Drug Intelligence Center's 2007 market analyses. frame_covariates.csv holds
each county's white population and urban share by year.

data/swan_mech/arrival_halfyear.csv gives each state's fentanyl arrival date from the National Forensic Laboratory Information
System's public query system, pulled on 29 October 2026: the first half-year in which fentanyl made 1% of the top-50 drug
reports and stayed there the next half-year (arr_p1_persist), and the first half-year it appeared (arr_p05). arrival_dqs.csv
gives annual dates. NFLIS revises its data, so a fresh pull will differ slightly.

out/plan1947.csv is each county's kilometres and density of the 1947 national interstate plan, from code/40_plan1947.py.
data/pop1950/cencounts.csv is the Census Bureau's county populations of 1900 to 1990, compiled by Richard L. Forstall, as
the NBER distributes it at https://data.nber.org/census/population/cencounts/ with its notes. data/spread/ holds the county
attributes and the county-to-county road travel-time matrix (T.bin) the timing and spread scripts read, and the Census 2010
county centres of population. data/index/index_2010.csv holds the economic distress index built from the 2000 census and from
the 2008-2012 American Community Survey. data/heroin_market_state.csv marks the white-powder and black-tar heroin states.

RUN ORDER

Run every command from the archive's top folder. Outputs go to out/halfyear and out/supply; create them first with
mkdir -p out/halfyear out/supply out/figures. Each step stands alone unless it says otherwise.

1. The national model with suppressed counts set to fixed values, seconds:
     ARRIVAL_CLOCK=halfyear Rscript code/77_table1.R data/swan_mech out/halfyear/paper_table1.csv
2. The national model by the censored likelihood, where the gradient opens, and Table 1's rows, minutes:
     Rscript code/250_gradient_timing_em.R data/swan_mech out/halfyear/gradient_timing_em.csv
     Rscript code/252_table1_rows_em.R data/swan_mech out/halfyear/table1_rows_em.csv
   Their bootstrap takes about an hour for 120 resamples:
     Rscript code/251_gradient_timing_boot.R data/swan_mech arr_p05 120 out/halfyear/gradient_timing_boot_p05.csv
3. The national model with suppressed counts imputed, tens of minutes:
     ARRIVAL_CLOCK=halfyear Rscript code/84_table1_mi.R data/swan_mech out/halfyear/table1_mi.csv
4. Lags of other places' deaths and the heroin placebo. The lags need Meta's county-pair Social Connectedness Index file
   (https://data.humdata.org/dataset/social-connectedness-index, CC0):
     Rscript code/258_table1_lags_em.R data/swan_mech data/spread <path to us_counties.csv> data/spread/cenpop2010.txt out/halfyear/table1_lags_em.csv
     Rscript code/259_heroin_placebo_em.R data/swan_mech out/halfyear/table1_heroin_placebo_em.csv
     TABLE1_OUTCOME=heroin_nofent ARRIVAL_CLOCK=halfyear Rscript code/77_table1.R data/swan_mech out/halfyear/paper_table1_heroin_nofent.csv
5. Truck traffic:
     ARRIVAL_CLOCK=halfyear Rscript code/132_volume_table1.R data/swan_mech out/halfyear/volume_table1.csv
6. Timing, within-state slopes and size, and timing with 1950 county size and on the 1947 plan, seconds each:
     python3.13 -I code/127_timing_variance.py real out/halfyear
     python3.13 -I code/260_timing_pop1950.py data/pop1950/cencounts.csv out/halfyear/timing_pop1950.csv
     python3.13 -I code/261_timing_pop1950_split.py data/pop1950/cencounts.csv out/halfyear/timing_pop1950_split.csv
     python3.13 -I code/262_timing_plan1947.py data/pop1950/cencounts.csv out/halfyear/timing_plan1947.csv
7. The 1947 plan's national height, event study and heroin placebo, about 15 minutes each:
     A="data/swan_mech data/wonder_ucd_od_county_year.tsv out/plan1947.csv out/county_layer.csv data/pop1950/cencounts.csv"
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

The unsuppressed state and medical-examiner tests (code/96, 98, 102 to 107, 112, 117, 165, 215, 225, 267 and 269), the
Indiana laboratory clock (code/237), the record-level timing (code/93 and 94) and the price tests (code/158, 159, 189, 226,
245 to 249 and 272) read files obtained from their publishers. Each names its inputs in its opening comment.

FILES

code/      the analysis scripts, numbered roughly in the order they were written
data/      the derived inputs described above
out/       the 1947 plan's county measure and the county groups
LICENSE    the MIT licence
MANIFEST.sha256  a checksum for every other file
