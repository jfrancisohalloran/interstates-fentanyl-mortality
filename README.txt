CODE FOR "FENTANYL'S ARRIVAL ALONG THE INTERSTATES: THE TIMING AND LEVEL OF COUNTY DEATH RATES, 2010-2024"

Version 8, 28 December 2026. It corrects the standard errors of the models of unsuppressed counts and of laboratory and seizure
records, and it adds one script. The article's conclusions do not change. No other calculation has changed since version 7.

The models of single places in one period now have robust standard errors corrected for small samples (HC1): the variance is
multiplied by n / (n - k), for n places and k columns. The scripts asked for HC1 until version 7, but statsmodels 0.14 and 0.15
return the uncorrected errors, HC0, for these models under either name. Version 7 named them HC0, and this version applies the
factor itself, in the function hc1 of code/103_unsup_shift_scale.py and in the function robust of code/140_supply_replication.R.
Models whose errors are clustered had a correction of their own already and are unchanged.

The scripts concerned are code/107, 134, 139, 165, 175, 215, 267, 269 and 291, with code/103 and code/140 (steps 10, 13 and 21,
and the tests on unsuppressed counts after step 26). The estimates of single places keep their values and have larger errors, by
1% to 9% in most states and by 7% to 36% in Maryland, which has 24 counties. Pooled estimates move a little, because the errors
set the weight of each place in the pool:

                                                        version 7           version 8
  seven states, no controls                             +0.229 (SE 0.030)   +0.227 (SE 0.031)
  seven states, all controls                            +0.053 (SE 0.022)   +0.055 (SE 0.024)
  ZIP areas, prior deaths and distance                  +0.073 (SE 0.035)   +0.075 (SE 0.036)
  six states on the 1947 plan's routes, all controls    +0.044 (SE 0.022)   +0.045 (SE 0.024)

The last of these no longer differs from zero at the 5% level. code/291 no longer writes the columns b_corrected and se_corrected,
because its other columns hold the corrected values now. code/124 keeps the uncorrected errors for the slopes that it gives with
the argument slopes; the article does not print them.

The added script, code/292_doj_gun_flags.py, marks the press-release sales whose price is printed in a sentence that names a gun
or ammunition. code/159, 189, 226, 272 and 279 leave them out of the price models. The script reads the releases' texts and the
structured readings, which this archive does not include.

WHAT THIS ARCHIVE HOLDS

This archive holds the code behind the numbers of the article and its supplement, and the small derived inputs that hold no
death counts and no names. Each script's opening comment says what it does, what it reads and how to run it. The code is
released under the MIT licence in LICENSE, and MANIFEST.sha256 gives a SHA-256 checksum for every other file.

The archive leaves out the following:
  - The CDC WONDER death counts. WONDER's data-use terms prohibit publishing counts of one to nine deaths, so each user pulls
    the files from WONDER, as the next section but one says.
  - The structured readings of the Justice Department's press releases, and the price panel built from them, because they name
    defendants. The script that extracts the sales from the releases, and the pages of the hand checks, are available from the
    author on request.
  - The panel of state policies that code/57, code/58 and code/59 read. The section on the raw files describes it.
  - The report HIDTA Director Rating of Drug Threats, 2018 through 2025, by the National Emerging Threats Initiative. HIDTA stands
    for High Intensity Drug Trafficking Areas. code/46 reads the report's maps for code/49. The author holds the report as a file
    and knows no public address for it.
  - The scripts of analyses that neither the article nor its supplement reports.

The states' and medical examiners' unsuppressed series, Indiana's laboratory file and DEA's STRIDE purchases are public and are
obtained from their publishers, as the scripts that read them say in their headers.

SOFTWARE

Steps 1 to 21 need R 4.5 with data.table and fixest, and Python 3.13 with pandas, numpy, scipy, statsmodels and matplotlib.
code/arrival_halfyear.R also needs mgcv. If the changepoint package is installed too, that script adds the date of Zoorob et al.,
which is one of the seven dates that code/250 compares and is already in data/mechanism_inputs/arrival_halfyear.csv. code/26, 39 and
59 fit Bayesian models with brms, through rstan or cmdstanr.

The scripts that fetch files, or that build inputs from maps and documents, also need some of these Python packages: requests,
geopandas, pyogrio, shapely, pyproj, rasterio, numba, Pillow, openpyxl, xlrd, pypdf, pdfplumber, PyMuPDF and python-docx. Those that
read maps with geopandas are code/01, 02, 04, 24, 40, 44, 46, 47, 62, 67, 93, 96, 122, 124, 158, 177 and 180; code/29 needs pyogrio.
code/46 reads pages that the pdftoppm program of poppler has rendered, and code/172 uses its pdftotext.

The scripts were run with python3.13 -I, which ignores user-installed packages. The zero-effect simulations, the timing
simulators and the spread simulations took hours on a computing cluster; the commands of steps 1 to 21 run on a laptop.

In the comments, section numbers and labels such as 39d name steps of the analysis in the order it was carried out. The article
and its supplement describe each test in full. In the usage lines, "repo root" and "paper folder" both mean the archive's top
folder.

THE CDC WONDER FILES

Open https://wonder.cdc.gov and accept the data-use terms. Every county file is a county-by-year table: group by County, then
Year; underlying cause of death Drug/Alcohol Induced Causes D1 to D4 (X40-X44, X60-X64, X85, Y10-Y14); Show Totals off; Show Zero
Values on; Show Suppressed Values on. Save each as a tab-separated file with the columns fips, year, deaths and population,
where fips is the five-digit county code and suppressed cells read "Suppressed". code/273_clean_wonder_stim.py shows how WONDER's
exports become these files; the same steps serve for every file. The article's files were retrieved between 27 October and
6 December 2026.

The files whose names begin wonder_mcd_ come from Multiple Cause of Death 1999-2020, years 2010-2020. Those whose names begin
wonder_sr_ come from Multiple Cause of Death 2018-2024, Single Race, years 2018-2024. The list gives the multiple cause of each
pair. Where it gives two, the first goes in the first box and the second in the "and" box.

  T40.4 (synthetic opioids)              wonder_mcd_synth_t404.tsv, wonder_sr_synth_2018_2024.tsv
  T40.1 (heroin)                         wonder_mcd_heroin_t401.tsv, wonder_sr_heroin_2018_2024.tsv
  T40.1, and T40.4                       wonder_mcd_heroin_and_fent_t401_x_t404.tsv, wonder_sr_heroin_and_fent_2018_2024.tsv
  T40.2 or T40.3 (prescription opioids)  wonder_mcd_rx_t402_t403.tsv, wonder_sr_rx_2018_2024.tsv
  T40.2 or T40.3, and T40.4              wonder_mcd_rx_and_fent_t402t403_x_t404.tsv, wonder_sr_rx_and_fent_2018_2024.tsv
  T43.6 (psychostimulants)               wonder_mcd_stim_t436.tsv (2010-2017 is enough), wonder_sr_stim_2018_2024.tsv
  T43.6, and T40.4                       wonder_mcd_stim_and_fent_t436_x_t404.tsv, wonder_sr_stim_and_fent_2018_2024.tsv
  T40.5 (cocaine)                        wonder_mcd_cocaine_t405.tsv, wonder_sr_cocaine_2018_2024.tsv
  T40.5, and T40.4                       wonder_mcd_cocaine_and_fent_t405_x_t404.tsv, wonder_sr_cocaine_and_fent_2018_2024.tsv
  T50.9 (other and unspecified drugs)    wonder_mcd_unspec_t509.tsv, wonder_sr_unspec_t509_2018_2024.tsv
  any of T36.0 to T50.8 (named drugs)    wonder_mcd_named_t36_t508.tsv, wonder_sr_named_t36_t508_2018_2024.tsv
  none (every overdose death)            wonder_ucd_od_county_year.tsv, from Underlying Cause of Death 1999-2020, years 2010-2020,
                                         and wonder_sr_od_2018_2024.tsv

Steps 16 and 17 also need two state tables of deaths with T40.4: the same underlying causes, group by State, then Year. Save them
with the columns state (its name and code, as in "Ohio (39)"), year and deaths:

  wonder_t404_state_year_1999_2020.tsv   Multiple Cause of Death 1999-2020, all years
  wonder_t404_state_year_2018_2024.tsv   Provisional Mortality Statistics, 2018 through Last Week, by state of residence, years
                                         2018-2024

Save every file in data/. The scripts look for them there, in data/mechanism_inputs/ and, in the older analyses, in out/, so copy
them:
     mkdir -p out/halfyear out/supply out/figures out/longer_climb out/without_mail out/robust out/brms out/net out/mas
     cp data/wonder_*.tsv data/mechanism_inputs/
     cp data/wonder_*.tsv out/
Steps 1 to 3 need only the first pair. No WONDER file may be passed on, and nor may an output that holds counts from one.

THE DERIVED INPUTS

data/mechanism_inputs/frame.csv holds one row per county with the covariates the models use: state, urban-rural category, the
economic distress index of 2000, log prescribing, interstate density, courier employment, night-time lights, urban share and
population density. data/mechanism_inputs/test1_county.csv, county_roads.csv, county_volume.csv, mail_facilities.csv and
neighbours_queen.csv hold the road, freight, postal and adjacency measures built from Census, National Highway Planning
Network, Freight Analysis Framework and TIGER files by code/01_build_county.py to code/04_simple_measures.py,
code/31_mail_facilities.py and code/131_county_volume.py. county_layer.csv groups counties by named drug market, interstate
and distance to an interstate, from the National Drug Intelligence Center's 2007 market analyses. frame_covariates.csv holds
each county's white population and urban share by year.

data/nflis/ holds counts of drug reports by state from the public query system of DEA's National Forensic Laboratory Information
System (https://www.nflis.deadiversion.usdoj.gov/, which asks for a free sign-in), from its Base Drugs List, by submission date,
for all locations. fentanyl_state_halfyear.csv has the reports in the category "Fentanyl and Fentanyl-related" and those of
substances named fentanyl. top50_state_halfyear.csv has the reports of the 50 drugs that top50_list_2011_2024.csv names, which
make up 94.0% of all reports in 2011-2024. Both cover January 2011 to June 2026 and were pulled on 29 October 2026.
fentanyl_state_year_2011_2024.csv and top50_state_year_2011_2024.csv hold the same two queries by year, run on 27 October 2026,
for code/34. NFLIS revises its data, so a fresh pull will differ slightly, and the yearly counts differ in a few states from the
sums of the half-years.

data/mechanism_inputs/arrival_halfyear.csv gives each state's fentanyl arrival date, which step 14 computes from those counts: the
first half-year in which fentanyl made 1% of the top-50 drug reports and stayed there the next half-year (arr_p1_persist), and the
first half-year it appeared, at 0.5% (arr_p05). arrival_halfyear_draws.csv holds 2,000 resampled dates for each state under each
rule, which code/88 reads. arrival_dqs.csv gives the annual dates of code/34. Most scripts that use the half-year dates check that
the file is the one in this archive and stop if it is not; code/77, 82 and 89 take other dates from a file named in ARRIVAL_FILE.

data/ndic/ndic_markets.csv lists the 120 mentions of a drug-market city in the National Drug Intelligence Center's Drug Market
Analyses, 104 of them in the 2007 round and the rest in the reports of 2008 and 2009 for regions whose 2007 report was missing or
named none, with each report's address and sentence. code/47 places the cities in counties. data/heroin_market_state.csv marks the
white-powder and black-tar heroin states.

out/plan1947.csv is each county's kilometres and density of the 1947 national interstate plan, from code/40_plan1947.py.
data/pop1950/cencounts.csv is the Census Bureau's county populations of 1900 to 1990, compiled by Richard L. Forstall, as
the NBER distributes it at https://data.nber.org/census/population/cencounts/ with its notes. data/spread/ holds the county
attributes and the county-to-county road travel-time matrix (T.bin) the timing and spread scripts read, and the Census 2010
county centres of population. data/index/index_2010.csv holds the economic distress index built from the 2000 census and from
the 2008-2012 American Community Survey. out/county_race_2010.csv holds each county's shares of non-Hispanic Black and of
Hispanic residents in July 2010, which code/280_county_race.py takes from the Census Bureau's population estimates, file
cc-est2019-alldata.csv at https://www2.census.gov/programs-surveys/popest/datasets/2010-2019/counties/asrh/.
data/county_cbsa.csv gives each metropolitan county's area in the delineation of March 2020, from the NBER's crosswalk at
https://data.nber.org/cbsa-csa-fips-county-crosswalk/2020/cbsa2fipsxw_2020.csv, retrieved on 9 November 2026.

out/placebo_counties.csv lists the counties on two roads that gained interstate signs without new pavement, I-840 in Tennessee and
I-41 in Wisconsin, with the year. code/32 uses them as a placebo for new interstate links. out/halfyear/section32_sim_summary.csv
and out/halfyear/sim_mi_summary.csv summarise the zero-effect simulations of code/80 and code/221, which take hours on a cluster,
so that Figures 1 and 2 can be drawn without them. out/place_centres.csv gives the centres of Connecticut's towns and of the ZIP
areas of Cook, San Diego and Milwaukee counties, which code/289 computes from the Census Bureau's boundary files.

RUN ORDER

Run every command from the archive's top folder. Outputs go to out/, out/halfyear and out/supply; the mkdir command above creates
the folders. Each step stands alone unless it says otherwise. The running times are approximate, and most were measured on one
processor of a computing cluster.

1. The national model with suppressed counts set to fixed values, seconds:
     ARRIVAL_CLOCK=halfyear Rscript code/77_table1.R data/mechanism_inputs out/halfyear/paper_table1.csv
2. The national model by the censored likelihood, where the gradient opens, and Table 1's rows, about 10 minutes each:
     Rscript code/250_gradient_timing_em.R data/mechanism_inputs out/halfyear/gradient_timing_em.csv
     Rscript code/252_table1_rows_em.R data/mechanism_inputs out/halfyear/table1_rows_em.csv
   Their bootstrap takes a little over two hours for 120 resamples. The header of code/251 says how to split it over several
   runs:
     Rscript code/251_gradient_timing_boot.R data/mechanism_inputs arr_p05 120 out/halfyear/gradient_timing_boot_p05.csv
3. The national model with suppressed counts imputed, under a minute:
     ARRIVAL_CLOCK=halfyear Rscript code/84_table1_mi.R data/mechanism_inputs out/halfyear/table1_mi.csv
4. Lags of other places' deaths and the heroin placebo, up to 4 minutes each. The lags need Meta's county-pair Social
   Connectedness Index file (https://data.humdata.org/dataset/social-connectedness-index, CC0), which code/00_download.sh saves
   as named here:
     Rscript code/258_table1_lags_em.R data/mechanism_inputs data/spread data/raw/sci/us_counties.csv data/spread/cenpop2010.txt out/halfyear/table1_lags_em.csv
     Rscript code/259_heroin_placebo_em.R data/mechanism_inputs out/halfyear/table1_heroin_placebo_em.csv
     TABLE1_OUTCOME=heroin_nofent ARRIVAL_CLOCK=halfyear Rscript code/77_table1.R data/mechanism_inputs out/halfyear/paper_table1_heroin_nofent.csv
5. Truck traffic, with prescription-opioid deaths as a placebo, a minute:
     RX_DIR=data ARRIVAL_CLOCK=halfyear Rscript code/132_volume_table1.R data/mechanism_inputs out/halfyear/volume_table1.csv
6. Timing, within-state slopes and size, and timing with 1950 county size and on the 1947 plan, seconds each:
     python3.13 -I code/127_timing_variance.py real out/halfyear
     python3.13 -I code/260_timing_pop1950.py data/pop1950/cencounts.csv out/halfyear/timing_pop1950.csv
     python3.13 -I code/261_timing_pop1950_split.py data/pop1950/cencounts.csv out/halfyear/timing_pop1950_split.csv
     python3.13 -I code/262_timing_plan1947.py data/pop1950/cencounts.csv out/halfyear/timing_plan1947.csv
7. The 1947 plan's national height, event study and heroin placebo, 10 to 16 minutes each:
     A=(data/mechanism_inputs data/wonder_ucd_od_county_year.tsv out/plan1947.csv out/county_layer.csv data/pop1950/cencounts.csv)
     Rscript code/263_plan_height_em.R "${A[@]}" out/halfyear/plan_height_em.csv
     CLOCK=arr_p05 Rscript code/263_plan_height_em.R "${A[@]}" out/halfyear/plan_height_em_p05.csv
     Rscript code/268_plan_step_placebo_em.R "${A[@]}" out/halfyear/plan_step_placebo_em.csv
     CLOCK=arr_p05 Rscript code/268_plan_step_placebo_em.R "${A[@]}" out/halfyear/plan_step_placebo_em_p05.csv
8. Psychostimulant deaths on the 1947 plan, and the year profiles of both drugs, with step 7's A, 4 to 11 minutes each:
     CLOCK=arr_p05 OUTCOME_MCD=wonder_mcd_stim_t436.tsv OUTCOME_SR=wonder_sr_stim_2018_2024.tsv Rscript code/263_plan_height_em.R "${A[@]}" out/halfyear/plan_height_em_stim_p05.csv
     OUTCOME_MCD=wonder_mcd_stim_t436.tsv OUTCOME_SR=wonder_sr_stim_2018_2024.tsv Rscript code/263_plan_height_em.R "${A[@]}" out/halfyear/plan_height_em_stim.csv
     OUTCOME_MCD=wonder_mcd_synth_t404.tsv OUTCOME_SR=wonder_sr_synth_2018_2024.tsv Rscript code/274_plan_year_profile.R "${A[@]}" out/halfyear/plan_year_profile.csv fentanyl
     OUTCOME_MCD=wonder_mcd_stim_t436.tsv OUTCOME_SR=wonder_sr_stim_2018_2024.tsv Rscript code/274_plan_year_profile.R "${A[@]}" out/halfyear/plan_year_profile.csv psychostimulants
   code/274 appends to its output, so delete the output before the first of the two runs.
9. The same estimates on zero-effect worlds. The worlds come from code/80_validate_table1.R with its seeds; code/266 fits
   the plan's height on each and code/270 summarises them. These take hours.
10. The figures. Figure 3 is the 1947 plan's event study and reads step 7's last output:
     python3.13 -I code/271_plan_event_figure.py
   Figure 2 is the event study by interstate density:
     ARRIVAL_CLOCK=halfyear Rscript code/82_event_study.R data/mechanism_inputs out/halfyear
     python3.13 -I code/216_event_study_figure.py
   Figures 1, 4, 5 and 6 come from code/130, which reads the outputs of steps 1 to 4 and 6 and those of the five commands before it
   here. The second of the five reads out/county_analysis.csv, which step 23 builds. The last three read the unsuppressed counts that
   step 26 describes. The two runs of code/126 take one to two hours each; a number added as the last argument sets how many
   processors they use:
     Rscript code/255_table1_prior_deaths_em.R data/mechanism_inputs data/wonder_ucd_od_county_year.tsv out/halfyear/table1_prior_deaths_em.csv
     Rscript code/257_table1_rows_em_index_growth.R data/mechanism_inputs data/index/index_2010.csv out/county_analysis.csv out/halfyear/table1_rows_em_index_growth.csv
     python3.13 -I code/126_positive_control.py real out/halfyear/positive_control.csv 999 199
     python3.13 -I code/126_positive_control.py spike out/halfyear/positive_control_spike_500.csv 500 199
     python3.13 -I code/107_unsup_late_levels.py
     python3.13 -I code/130_harder_figures.py
11. The estimates on the 1947 plan's routes from separate code, with their own data assembly and estimation, 6 to 16 minutes
   each: fentanyl deaths, also with a second weighting by population; heroin deaths without fentanyl; and psychostimulant
   deaths:
     Rscript code/277_plan_refit_weighted.R rows out/halfyear/plan_refit_weighted.csv
     Rscript code/278_refit_other_drugs.R heroin out/halfyear/refit_heroin_plan.csv
     Rscript code/278_refit_other_drugs.R stim out/halfyear/refit_stim_plan.csv
   code/279_refit_price_plan.py does the same for the prices, in Python, and adds three stress tests. It reads the price
   panel, which this archive does not include, and takes data/mechanism_inputs/frame_covariates.csv as its COUNTIES_CSV.
12. Fentanyl against the other drugs on the 1947 plan's routes, with every state left out in turn. The first two commands take
   about 45 minutes each and the third an hour and three quarters. The header of code/281 says how to split them over several
   runs:
     Rscript code/281_plan_drug_test_race.R states fent out/halfyear/plan_states_fent.csv
     Rscript code/281_plan_drug_test_race.R states stim out/halfyear/plan_states_stim.csv
     Rscript code/281_plan_drug_test_race.R states heroin out/halfyear/plan_states_heroin.csv
     Rscript code/281_plan_drug_test_race.R difference out/halfyear/plan_states_fent.csv out/halfyear/plan_states_stim.csv out/halfyear/plan_states_heroin.csv out/halfyear/plan_drug_difference.csv
13. Racial composition held constant, in the national models, about 14 minutes, and in six states' unsuppressed counts,
    seconds:
     Rscript code/281_plan_drug_test_race.R race out/county_race_2010.csv out/halfyear/race_control.csv
     COUNTY_RACE=out/county_race_2010.csv python3.13 -I code/107_unsup_late_levels.py
   The second reads the states' files, as step 26 says. To build the two shares again:
     python3.13 -I code/280_county_race.py cc-est2019-alldata.csv data/mechanism_inputs/frame.csv out/county_race_2010.csv
   code/282_dea_heroin_price_plan.py reads the panel of DEA's purchases that code/245_stride_panel.py writes, which this
   archive does not include.
14. Fentanyl's arrival dates (Table S45), from NFLIS's counts, seconds. The second command writes arrival_halfyear.csv, the dates
   of every rule tried and the 2,000 resampled dates to out/:
     Rscript code/nflis_halfyear_series.R data/nflis out/nflis_halfyear.csv
     Rscript code/arrival_halfyear.R out/nflis_halfyear.csv out
15. The arrival dates again with other drugs' reports held at earlier levels, seconds:
     python3.13 -I code/283_arrival_dates_other_drugs.py data/nflis out/arrival_dates_other_drugs.csv
16. Whether the counts drawn for suppressed cells rise after arrival as the true averages do. The first command averages step 3's
   draws by state and year, under a minute; the second takes seconds:
     MI_CELLS=out/mi_hidden_cells.csv ARRIVAL_CLOCK=halfyear Rscript code/84_table1_mi.R data/mechanism_inputs out/table1_mi_cells.csv
     python3.13 -I code/284_imputed_vs_true_average.py out/mi_hidden_cells.csv data/mechanism_inputs out/imputed_vs_true_average.csv
17. How much of the timing leads a longer climb in more distressed counties produces by itself, and whether the start itself is
   earlier. The simulation takes 15 to 30 minutes at each of its four settings, or about a third of that with WORKERS=4 set as
   well, which gives the same file. The other commands take seconds:
     export OMP_NUM_THREADS=1
     python3.13 -I code/285_longer_climb_by_distress.py growth data/mechanism_inputs out/longer_climb/growth.csv
     python3.13 -I code/285_longer_climb_by_distress.py noise
     python3.13 -I code/285_longer_climb_by_distress.py sim 2 20 10000 out/longer_climb/growth.csv out/longer_climb/lag2_k20.csv
     python3.13 -I code/285_longer_climb_by_distress.py sim 2 150 10000 out/longer_climb/growth.csv out/longer_climb/lag2_k150.csv
     python3.13 -I code/285_longer_climb_by_distress.py sim 3 20 10000 out/longer_climb/growth.csv out/longer_climb/lag3_k20.csv
     python3.13 -I code/285_longer_climb_by_distress.py sim 3 150 10000 out/longer_climb/growth.csv out/longer_climb/lag3_k150.csv
     python3.13 -I code/285_longer_climb_by_distress.py summary out/longer_climb/lag2_k20.csv out/longer_climb/lag2_k150.csv out/longer_climb/lag3_k20.csv out/longer_climb/lag3_k150.csv
   For a quicker look, put 400 in place of 10000, about two minutes a setting. In the rows of kind "regression", the columns
   same_start and left then come within 0.01 years of the article's, and the shares in as_large within 6 percentage points. The
   rows of kind "start" can move by 0.1 years or more with other random numbers at that size.
18. North Carolina's incomplete count of 2023, filled in three ways, about 2 minutes in all:
     Rscript code/286_north_carolina_2023.R none rise out/north_carolina_2023_rise.csv
     Rscript code/286_north_carolina_2023.R none even out/north_carolina_2023_even.csv
     Rscript code/286_north_carolina_2023.R none levels out/north_carolina_2023_levels.csv
     OMP_NUM_THREADS=1 python3.13 -I code/287_north_carolina_2023_timing.py out/north_carolina_2023_timing.csv
19. The national estimates without closeness to an international mail facility and courier employment, about 15 minutes in all:
     Rscript code/288_without_mail_terms.R em arr_p1_persist out/without_mail/em_1pct.csv
     Rscript code/288_without_mail_terms.R em arr_p05 out/without_mail/em_first.csv
     Rscript code/288_without_mail_terms.R mi with out/without_mail/mi_with.csv
     Rscript code/288_without_mail_terms.R mi without out/without_mail/mi_without.csv
     Rscript code/288_without_mail_terms.R fills - out/without_mail/fills.csv
     Rscript code/288_without_mail_terms.R plan t05 out/without_mail/plan_first.csv
     Rscript code/288_without_mail_terms.R plan t1 out/without_mail/plan_1pct.csv
     Rscript code/288_without_mail_terms.R overlap - out/without_mail/overlap.csv
20. Adjacent counties on two sides of a state line, seconds:
     python3.13 -I code/240_border_pairs.py out/halfyear/border_pairs.csv data/county_cbsa.csv
21. The unsuppressed counts on the 1947 plan's routes, the pools in which states are free to differ, and the errors that nearby places
   may share. These commands read the states' files, as step 26 says. code/289 also reads two of the boundary files that step 22
   names, and its output is in this archive already. code/290 takes about 15 minutes. It writes a row for each county that rests on
   WONDER's counts, so its output may not be passed on. code/291 also reads the outputs of step 12's first three commands and, where
   they are there, those of the zero-effect simulations. The other commands take seconds:
     python3.13 -I code/107_unsup_late_levels.py
     INDEX_2010=data/index/index_2010.csv python3.13 -I code/107_unsup_late_levels.py
     LATE_YEARS=2021,2022 python3.13 -I code/107_unsup_late_levels.py
     PLAN_1947=data/pop1950/cencounts.csv python3.13 -I code/107_unsup_late_levels.py
     python3.13 -I code/267_plan_fentanyl_specific.py data/pop1950/cencounts.csv
     python3.13 -I code/269_plan_by_drug.py data/pop1950/cencounts.csv
     python3.13 -I code/215_re_pooling.py
     python3.13 -I code/225_unsup_change.py
     python3.13 -I code/289_place_centres.py data/unsup/places.csv data/raw/geo_me/tl_2020_09_cousub.zip data/raw/geo_me/cb_2020_us_zcta520_500k.zip out/place_centres.csv
     Rscript code/290_county_contributions.R none all out/shared_errors
     python3.13 -I code/291_shared_errors.py out/shared_errors data/spread/cenpop2010.txt data/pop1950/cencounts.csv

THE OLDER ANALYSES

Tables S2 to S15 of the supplement report the older analyses, and these scripts give their results:
  S2   code/32 and 34, with 29, 30 and 33      S9   code/65 and 67 to 69; 66 for its note
  S3   code/35 and 36                          S10  code/70 and 71
  S4   code/38 and 39, with 26 and 37          S11  code/77 to 81
  S5   code/43 to 45                           S12  code/68 to 71, 80 and 82 to 87
  S6   code/46 to 49, with 20                  S13  code/233 and 235, simulations only
  S7   code/57 and 58; 59 for its note         S14  code/58, 68, 71, 77, 80 to 84, 87 and 88
  S8   code/60, with 62 and 63; 61 and 64      S15  code/77, 80 and 89 to 94
       for its note
The later tables name their scripts in their last columns.

Run these steps in a second copy of the archive, because code/57 and code/67 replace files in data/mechanism_inputs/ and
data/spread/ with rebuilt ones.

22. The raw files. The first command fetches the files that need no sign-in, about 2 GB. It stops at an address that fails and
   skips the files it already has, so save that file by hand under the name the script gives it, and run the command again. The
   freight network comes from the Internet Archive, because the agency's own address returned an error in December 2026. The other
   commands fetch the rest and write to data/raw/. code/51 and code/86 need a Census Bureau API key, which is free, in the
   environment variable CENSUS_API_KEY:
     bash code/00_download.sh data/raw
     python3.13 -I code/12_get_rail.py data/raw/narn_rail.csv
     python3.13 -I code/51_pull_census.py
     python3.13 -I code/52_pull_people_flows.py
     python3.13 -I code/53_pull_freight.py
     python3.13 -I code/54_pull_health.py
     python3.13 -I code/61_pull_pa_psp.py
     python3.13 -I code/62_pull_virginia.py
     python3.13 -I code/63_pull_florida_me.py
     python3.13 -I code/86_pull_dec_pop.py
   Three files of boundaries and roads come from the Census Bureau, at https://www2.census.gov/geo/tiger/ and then:
       data/raw/tl_2015_us_primaryroads.zip            TIGER2015/PRIMARYROADS/tl_2015_us_primaryroads.zip
       data/raw/geo_me/tl_2020_09_cousub.zip           TIGER2020/COUSUB/tl_2020_09_cousub.zip
       data/raw/geo_me/cb_2020_us_zcta520_500k.zip     GENZ2020/shp/cb_2020_us_zcta520_500k.zip
   One file has to be put together by hand, data/raw/state_policy/state_policy_year.csv, for code/57 to code/59. It has a row for
   each of the 50 states and DC and each year from 2010 to 2024, with the columns state (its abbreviation), year, medicaid_exp,
   pdmp_mandate, nal_any, gsl_immunity and bup_pa_removed: 1 where the policy was in effect on 1 July, 0 where it was not, and blank
   where the source ends earlier. A second column for each, with _filled added to its name, carries the last known value forward.
   medicaid_exp is the expansion of Medicaid, from KFF's table of each state's expansion date. pdmp_mandate (prescribers must
   query the state's prescription database), nal_any (a law on access to naloxone) and gsl_immunity (a Good Samaritan law with
   immunity for possession) come from the public pages of the Prescription Drug Abuse Policy System (https://pdaps.org).
   bup_pa_removed says whether Medicaid dropped prior authorisation for a preferred buprenorphine and naloxone product, from the
   author's reading of the states' Medicaid documents. The article's sources were retrieved on 28 October 2026.
23. The county measures and the analysis frame. The fourth command runs 50 tasks one after another, an hour or more in all:
     cp data/heroin_market_state.csv out/
     python3.13 -I code/01_build_county.py data/raw out
     python3.13 -I code/02_build_graph.py data/raw out
     for i in $(seq 0 49); do python3.13 -I code/03_network.py out/graph.npz out/net $i 50; done
     python3.13 -I code/06_merge.py out/net out/graph.npz out/network.npz
     python3.13 -I code/04_simple_measures.py data/raw out
     python3.13 -I code/05_models.py out
     Rscript code/07_nflis_state_year.R data/raw/nflis out/nflis_state_year.csv
     Rscript code/08_panel.R out data/raw
     Rscript code/11_arrival_interactions.R out
     python3.13 -I code/13_rail_network.py data/raw/narn_rail.csv out/county_base.csv data/raw/cenpop2010.txt data/raw/bts_ports.csv data/raw/bts_mex_rail.csv out/rail_measures.csv
     python3.13 -I code/16_cbp_measures.py data/raw/cbp out/county_base.csv out/cbp_transport.csv
     python3.13 -I code/20_market_access.py out
     python3.13 -I code/24_urban_measures.py data/raw out
     Rscript code/21_frame.R out
     python3.13 -I code/31_mail_facilities.py out
     Rscript code/34_arrival_dqs.R out data/nflis
     python3.13 -I code/40_plan1947.py data/raw out
     python3.13 -I code/44_dhe_corridors.py data/raw out
     python3.13 -I code/47_ndic_hubs.py data/raw out data/ndic/ndic_markets.csv
     python3.13 -I code/137_county_layer.py
24. Tables S2 to S6. The second command runs 90 tasks one after another, about an hour in all, and code/26 and code/39 take hours.
   Table S6's row on threat maps comes from code/46 and code/49, which need the directors' report:
     python3.13 -I code/29_link_scenarios.py data/raw out
     for i in $(seq 0 89); do python3.13 -I code/30_ma_scenarios.py out/graph.npz out/link_scenarios.json out/mas $i 15; done
     python3.13 -I code/33_ma_scenarios_merge.py out/mas out
     Rscript code/32_switchers.R out
     python3.13 -I code/35_regional_exposure.py out
     Rscript code/36_regional_models.R out
     Rscript code/26_brms_mlm.R out/frame.csv out/brms
     Rscript code/37_brms_summary.R out
     Rscript code/39_brms_moderator.R out/frame.csv data/heroin_market_state.csv out/brms
     Rscript code/38_moderator_fe.R out
     Rscript code/42_sci_spillover.R out data/raw/sci/us_counties.csv
     Rscript code/43_placebo_rx_nofent.R out
     Rscript code/45_corridor_models.R out
     Rscript code/48_hub_models.R out
     Rscript code/22_censored_mi.R out 20 5
25. Tables S7 to S12. code/59 and code/70 take hours, and code/79 simulates 40 replicates of each scenario:
     python3.13 -I code/57_mech_inputs.py
     Rscript code/58_mech_models.R data/mechanism_inputs out
     Rscript code/59_brms_policy.R out/frame.csv out/arrival_dqs.csv data/raw/state_policy/state_policy_year.csv out/brms
     Rscript code/60_channel_timing.R data/mechanism_inputs out
     python3.13 -I code/64_arrival_validation.py
     Rscript code/65_model_residuals.R data/mechanism_inputs data/residuals_main.csv
     python3.13 -I code/66_network_clustering.py data/residuals_main.csv
     python3.13 -I code/67_spread_inputs.py
     python3.13 -I code/85_onsets.py data/mechanism_inputs data/spread data/mechanism_inputs/arrival_dqs.csv data/spread
     Rscript code/68_network_race.R data/spread data/mechanism_inputs data/raw/sci/us_counties.csv out
     python3.13 -I code/69_effective_distance.py
     python3.13 -I code/70_spread_followups.py
     Rscript code/71_race_by_market.R data/spread data/mechanism_inputs data/raw/sci/us_counties.csv data/heroin_market_state.csv out
     Rscript code/77_table1.R data/mechanism_inputs out/paper_table1.csv
     Rscript code/78_generalization.R data data/mechanism_inputs data/spread data/heroin_market_state.csv out
     Rscript code/79_validate_generalization.R data/mechanism_inputs data/spread data/heroin_market_state.csv data/sim_generalization 40 4
     Rscript code/82_event_study.R data/mechanism_inputs out
     Rscript code/83_table1_extensions.R data/mechanism_inputs data/spread data/raw/sci/us_counties.csv data/raw/cenpop2010.txt out/plan1947.csv data/raw/census_dec/county_pop_2000_2010.csv out
     Rscript code/84_table1_mi.R data/mechanism_inputs out/table1_mi.csv 20 5
   Table S12 repeats four of them with onset years that do not depend on a county's size:
     ONSET_RULE=robust Rscript code/68_network_race.R data/spread data/mechanism_inputs data/raw/sci/us_counties.csv out/robust
     ONSET_RULE=robust SPREAD_OUT=out/robust python3.13 -I code/69_effective_distance.py
     ONSET_RULE=robust SPREAD_OUT=out/robust python3.13 -I code/70_spread_followups.py
     ONSET_RULE=robust Rscript code/71_race_by_market.R data/spread data/mechanism_inputs data/raw/sci/us_counties.csv data/heroin_market_state.csv out/robust
   Its simulations come from code/80_validate_table1.R, and code/81 and code/87 summarise them.
26. Tables S14 and S15, and the tests on unsuppressed counts. Table S14 repeats step 25's code/58 (with T as its third argument), 68,
   71, 77, 82, 83 and 84 with ARRIVAL_CLOCK=halfyear set and out/halfyear as the folder for the outputs. Table S15 adds the
   others:
     Rscript code/88_clock_uncertainty.R data/mechanism_inputs code out/halfyear 50
     ARRIVAL_CLOCK=halfyear Rscript code/89_early_warning.R data/mechanism_inputs out/halfyear/early_warning.csv
     ARRIVAL_CLOCK=halfyear Rscript code/91_virginia_ocme.R data/mechanism_inputs data/raw/va_ocme/va_ocme_fentanyl_locality_year.csv out/halfyear/virginia_ocme.csv 999
     python3.13 -I code/92_pull_me_pop.py
     python3.13 -I code/93_me_panel.py
     python3.13 -I code/94_me_timing.py real out/halfyear/me_timing.csv 9999
   The tests on unsuppressed counts read data/unsup/, which code/96 puts together from the files of the states and the medical
   examiners. code/62 fetches Virginia's, code/101 Kentucky's, code/108 Wisconsin's, and code/95 those of Nashville and of Cuyahoga,
   Pima and Milwaukee counties. The others are saved under data/raw/ with these names:
       me_ct/ct_accidental_drug_deaths_2012_2024.csv      https://data.ct.gov, dataset rybz-nyjw
       me_cook/cook_me_opioid_cases.csv                   https://datacatalog.cookcountyil.gov, dataset cjeq-bs86, the cases marked as
                                                          related to opioids
       me_sandiego/sandiego_me_drug_deaths.csv            https://data.sandiegocounty.gov, dataset jkvb-n4p7, the deaths whose manner is
                                                          "Drug - Medication - Alcohol"
       me_santaclara/scc_me_j8j2-ged9.csv                 https://data.sccgov.org, dataset j8j2-ged9
       me_marion/MarionCounty_2010-2017_DrugOverdoseDeaths-Toxicology_data.csv     https://doi.org/10.7912/D2XQ09
       me_allegheny/allegheny_fatal_accidental_overdoses.csv      https://data.wprdc.org, Allegheny County Fatal Accidental Overdoses
       me_allegheny_archive/fatal-accident-od-yearly-2008-2017.zip      the same dataset's yearly files of 2008-2017
       in_isp_lab/drug_submissions_to_indiana_state_police_laboratories.csv      https://hub.mph.in.gov, Drug Submissions to Indiana
                                                          State Police Laboratories
       state_od/tn/FatalOD-Downloadable-Data.xlsx         https://www.tn.gov/content/dam/tn/health/xlsx/FatalOD-Downloadable-Data.xlsx
       state_od/nc/NCInjuryDataDL_overdose.csv
                             https://dashboards.ncdhhs.gov/t/DPH/views/injury_indicator_db/NCInjuryDataDL.csv?Topic=Overdose
       state_od/ny/ny_opioid_deaths_county_sn5m-dv52.csv  https://health.data.ny.gov, dataset sn5m-dv52
       state_od/pa/pa_od_deaths_county_azzc-q64m.csv      https://data.pa.gov, dataset azzc-q64m
   code/102 reads the published tables of Massachusetts, Minnesota, Maryland and Ohio and names each file. Their addresses begin as
   follows, and none of these folders opens by itself:
       Maryland         https://health.maryland.gov/vsa/Documents/Overdose/ and then the file's name
       Minnesota        https://www.health.state.mn.us/communities/opioids/documents/ and then the file's name without _wb and the
                        digits after it
       Massachusetts    https://www.mass.gov/doc/ and then, for example,
                        opioid-related-overdose-deaths-by-city-or-town-december-2023/download
       Ohio, to 2017    https://www.odh.ohio.gov/-/media/ODH/ASSETS/Files/health/injury-prevention/ and then the file's name, with
                        doverdose18/ before that of the 2017 report
       Ohio, 2023       https://content.govdelivery.com/attachments/OHIOGOVERNOR/2024/10/30/file_attachments/3052169/ and then the
                        file's name
   The Internet Archive (https://web.archive.org) holds the older editions, Ohio's among them. The digits after _wb in
   Minnesota's names are the time of the Archive's copy. The files were retrieved on 30 and 31 October 2026. The sites of
   Massachusetts and Tennessee refuse requests from scripts, so open their addresses in a browser.

The unsuppressed state and medical-examiner tests (code/96, 98, 102 to 107, 112, 117, 126, 165, 215, 225, 267, 269, 289 and
291), the Indiana laboratory clock (code/237), the record-level timing (code/93 and 94) and the price tests (code/158, 159, 189, 226,
245 to 249, 272, 279, 282 and 292) read files obtained from their publishers. Each names its inputs in its opening comment.
code/134, 139, 165 and 175 also read the freight measures from out/, so copy them there first. code/177 writes the file that
code/175 takes as its first argument:
     cp data/mechanism_inputs/county_volume.csv out/

code/140_supply_replication.R reads Indiana's laboratory file in data/raw/in_isp_lab/, the panels data/unsup/places.csv and
in_lab.csv that code/96_unsup_panels.py builds, and the inputs in data/mechanism_inputs/. It reads its other sources from
data/raw/, or from the folder SUPPLY_RAW names, under these names:
  wisconsin_drug_cases.csv              county, year, drug and count of drug types identified, by the year the case closed,
                                        2016-2025, from the Wisconsin State Crime Laboratories' Drug Case Dashboard, by code/142
  pennsylvania_opioid_seizures.csv      Opioid Seizures and Arrests by county and quarter, Pennsylvania State Police, as Open
                                        Data PA exports dataset wmgc-6qvd
  virginia_seized_drugs.csv             district, year, substance, count, population and rate of submissions by court
                                        district, from the Virginia Department of Forensic Science's Seized Drug Dashboard, by
                                        code/142
  virginia_court_districts.csv          district and fips: the localities in each of Virginia's 32 court districts
  pennsylvania_nflis_exhibits_2017.csv  fips, fentanyl_frs_exhibits_2017 and heroin_exhibits_2017, read off the county maps of
                                        DEA Philadelphia's Opioid Threat in Pennsylvania (2018)
  pennsylvania_odin_overdoses.csv       the Overdose Information Network's table of overdose victims, Open Data PA dataset
                                        hbkk-dwy3, as the Internet Archive kept it on 2 November 2024
  nibrs_county_year_drug.csv            optional: fips, year, suspected_drug_code and incidents of drug seizures from the
                                        FBI's NIBRS files, by code/141; the NIBRS part runs only when this file is there
code/160_ohio_prices.py reads data/osam_region_prices.csv unless another file is named: street prices by region, drug, unit and
report from the Ohio Substance Abuse Monitoring Network's reports, with the columns report, region, drug, unit, grams,
usd_per_g_low, usd_per_g_high and flag. The archive does not include that file.

THE CLUSTER JOBS

The four .slurm files are the cluster jobs for the imputation simulations and the shift-and-scale checks the supplement cites.
They assume a SLURM cluster with R 4.5 as a module, the R packages in $WORK/Rlib45, and a folder $WORK/run, from which they are
submitted.
  - code/221, 236 and 238 look in $WORK/run for the scripts themselves (code/77, 80, 84 and 220), for heroin_market_state.csv and
    for a folder mech that holds the files of data/mechanism_inputs. code/221 writes the urban gradient that the other two read, so
    it runs first. The part of code/238 on the real counts also reads state_totals_t404.csv: the columns st, year, lo and hi, where
    lo and hi are the state's deaths with T40.4, or 1 and 9 where WONDER suppresses them.
  - code/230 looks in $WORK/run for the archive's code/ and data/ folders, with data/unsup/ in place, and for a Python environment in
    venv with scipy 1.8 or later.

EARLIER VERSIONS

Version 7, 25 December 2026, added 69 scripts and 12 inputs and corrected three faults in the earlier scripts. The article's
conclusions did not change.

The first fault was in the models with lags of other places' deaths, code/258 (step 4) and code/83 (steps 25 and 26). One of their
four lags averages the death rates of the counties within 300 km, weighted by inverse distance, and it should leave out the county
itself. Rounding put some counties about ten centimetres from themselves, so nearly all of their average was their own rate of the
year before. Both scripts have set each county's weight on itself to zero since then. With all four lags, the interstate estimate
in code/258 is +0.057 (SE 0.019) at the 1% date and +0.109 (SE 0.019) at the 0.5% date. Earlier versions gave +0.054 to +0.056 at
the first date and +0.108 to +0.110 at the second, depending on the computer.

The second fault was in the models that treat a suppressed count as lying between 1 and 9 (the censored likelihood). They are
fitted in rounds, and a fit ended when its main coefficient moved by less than 0.00001 between two rounds, or by less than 0.0001
in some scripts. A coefficient also moves that little where it turns, before the fit has settled. The fits have since ended when
it moves by less than 0.00000001, or after 3,000 rounds. This concerns code/251 to code/255, 257 to 259, 263, 266, 268, 274, 277,
278 and 281. Each estimate that the article or its supplement prints moves by less than 0.001. One that neither prints, in
plan_height_em_stim.csv (step 8), moves by 0.008. In the zero-effect simulations (step 9), the estimate of a single simulation
moves by up to 0.016. The fits take longer than before.

The third fault was in the models of unsuppressed counts on the 1947 plan's routes, code/107 with PLAN_1947 set, code/267 and
code/269 (step 21). They held population now, population in 1950 and growth between the two, in logarithms, although any two of
the three give the third. The redundant column left the estimates of single states alone but moved some of their standard errors,
and with them some of the pooled estimates. The scripts have since left growth out as a column of its own, and it is still held
constant. In version 7 the six states' estimate stayed at +0.044 (SE 0.022), and the largest change was in cocaine's, +0.041 (SE
0.075) in place of +0.036 (SE 0.083). code/175 had the same fault in six models that neither the article nor its supplement
prints. In Kentucky and Maryland one county alone had the Sinaloa Federation in 2008, so the Federation's presence and its product
with interstate density repeat each other. The script has left those models out since then.

Nine of the scripts it added hold checks that the article and its supplement gained after version 6 (code/283 to code/291, steps
15 to 19 and 21 above). The other 60 are older. Results in the article or its supplement rest on them, and earlier versions of
this archive left them out. Among them are:
  - code/16_cbp_measures.py, which builds courier employment, one of the controls in the national models;
  - code/nflis_halfyear_series.R and code/arrival_halfyear.R, which date fentanyl's arrival in each state (step 14);
  - the scripts behind Tables S2 to S15 of the supplement, and those that build their inputs (steps 22 to 26);
  - code/00_download.sh, which fetches the public files that need no sign-in.

The 12 inputs it added are the counts of drug reports by state from which the arrival dates come (five files), the resampled
arrival dates, each county's metropolitan area, the counties of a placebo test, the drug-market cities that government reports
name, summaries of two sets of simulations that Figures 1 and 2 read, and the centres of the towns and ZIP areas in step 21.

code/215_re_pooling.py has also pooled the estimates on the 1947 plan's routes with states free to differ since then, and code/270
has read the real estimates from the outputs of step 7. code/57_mech_inputs.py has read the pill shipments from data/raw/arcos/,
where code/54_pull_health.py writes them. Only comments or labels changed in code/80, 89, 102, 130, 177, 221, 239 and 240.

Version 6, 23 December 2026, added three scripts and one input (steps 12 and 13). code/280_county_race.py gives each
county's shares of Black and of Hispanic residents in 2010, out/county_race_2010.csv. code/281_plan_drug_test_race.R tests
whether fentanyl deaths rose more on the 1947 plan's routes than deaths from other drugs, and adds the two shares to the
national models. code/282_dea_heroin_price_plan.py compares heroin's price and purity on those routes in DEA's purchases.
code/107_unsup_late_levels.py gained an option, COUNTY_RACE, that adds the two shares to the six states' models; without it
its results are unchanged. One comment in code/277_plan_refit_weighted.R was corrected: the national model already weights
counties by population, so that script's weighted row weights them a second time. No other script changed.

Version 5, 22 December 2026, added three scripts that reproduce the estimates on the 1947 plan's routes from separate
code (code/277 to code/279; step 11).

Version 4, 18 December 2026, gave plain names to files and folders that earlier versions named after working folders and labels,
and changed no calculation. The model inputs have been in data/mechanism_inputs/ since then. The further checks on Table 1's
model are code/83_table1_extensions.R, with the outputs extension_models.csv and extension_tests.csv, and
code/224_timing_review.py writes out/halfyear/timing_variants.csv. code/140_supply_replication.R reads its sources from data/raw/
under the names listed above; in versions 1 to 3 it stopped at its first lines, because the public copy named their folder
through a variable it never set. code/160_ohio_prices.py looks for data/osam_region_prices.csv when no file is named.
code/130_harder_figures.py and code/215_re_pooling.py each read one input from out/halfyear/, like the other outputs. The cluster
job files name their output folder, job and log plainly. Comments changed in 85 scripts. They no longer cite planning documents,
drafts or question labels, and they state each prediction, reading rule and option without the dates and order in which these were
written down. Some opening descriptions that earlier versions had cut short are given in full.

Version 3, 17 December 2026, differed from version 2 only in the comments of 21 scripts, which describe their data sources instead
of naming working folders. Version 2 differed from version 1, 6 December 2026, only in code/271_plan_event_figure.py, which places
Figure 3's legend above the plot.

FILES

code/      the analysis scripts, numbered roughly in the order they were written
data/      the derived inputs described above
out/       the 1947 plan's county measure, the county groups, the two race shares, the placebo counties, the centres of towns and ZIP
           areas and the two summaries of simulations
LICENSE    the MIT licence
MANIFEST.sha256  a checksum for every other file
