# Table 1 and section 26's onset tests (T1, T2) under WONDER suppression: a simulation check with a known truth.
# Each replicate writes synthetic fentanyl (T40.4) WONDER files on real county populations, covariates and section 14
# arrival dates, then runs 77_table1.R and 58_mech_models.R (test T) on them unchanged, with fixest's threads set to
# the SLURM allocation.
# Truth, per county: deaths stay at a low base until a local take-off d years after the state's arrival year
# (d = 1 + N(0, 1.2)), then rise along a logistic curve (scale 0.8 years) to a plateau of 14 per 100,000 in
# white-powder states and 6 in black-tar states, times state, county, trend and overdispersion terms and a common
# factor for 2020-2024 (1.4, 1.6, 1.65, 1.65, 1.1). Counts of 1-9 are written as "Suppressed".
# Scenarios: null (no connectivity in anything); lead (take-off 0.5 years earlier per SD of interstate density);
# deep (plateau 12% higher per SD of interstate density); size (take-off 0.5 years earlier per SD of log population);
# both (section 34: deep, and the connected counties' heroin deaths rise with their fentanyl deaths, by the same 12% per
# SD on fentanyl's timing: "connected counties simply use more"); null0 and nullm1 (section 34: null, with take-off
# centred at the dated arrival and a year before it, instead of a year after). Also, since section 35's
# audit found real take-offs two to three years after the dated arrival: later (take-off 0.5 years later per SD of
# interstate density, the mirror of lead), and null, lead, deep and later with take-off centred two or three years
# after the dated arrival (suffix 2 or 3: null2, lead3, ...). They are appended to SC, so the other scenarios' seeds
# are unchanged, and run only when T1SIM_SCEN names them. For test 1: const
# (urban confounding: the plateau 12% higher per SD of interstate density, of mail access and of broadband, all years)
# and eras (two eras of supply: 12% per SD of mail access and of broadband through 2017, of interstate density from 2018),
# each with take-off a year, two or three years after the date (const, const2, const3, eras, eras2, eras3); model eras
# runs 115_eras.R. For the placebo-road test: deephw (the plateau 12% higher per SD of the density of
# limited-access highways that are not interstates, county_roads.csv's highway from 122_county_roads.py; deephw2 and
# deephw3 with take-off two or three years after the date); model placebo runs 123_placebo_table1.R. For checks 3 and 4: deeptr
# (the plateau 12% higher per SD of truck traffic, county_volume.csv's tv from 131_county_volume.py) and deepout (12% higher per SD of closeness to an
# interstate, among counties with none), each also with take-off two or three years after the date; model volume runs 132_volume_table1.R.
# For the layer test: deephub (the plateau 20% higher in named drug-market counties, county_layer.csv's hub from 137) and deepstep (20%
# higher in every county with an interstate or a hub), each also two or three years after the date; model layer runs 138_layer_test.R.
# For section 47b: deepsin, the organizational rival's world (the plateau 12% higher per SD of interstate density only in
# Sinaloa territory, S from the T1SIM_CARTEL file's sinaloa_div; elsewhere no depth); model cartel runs 174_cartel_test.R.
# Heroin (T40.1, section 34), drawn after fentanyl so each scenario's fentanyl files are unchanged replicate for
# replicate: a national curve (H_T) rising to about 4.9 per 100,000 in 2016-2017, 2.5 times higher in white-powder
# states, with a 95% fall centred 4 years after the county's own fentanyl take-off; the same county, state, trend and
# overdispersion terms as fentanyl, plus county noise (SD 1: heroin deaths are more concentrated); 1-9 suppressed
# likewise. Calibrated to NCHS national rates (about 1.0 in 2010, 4.9 in 2016, 4.1 in 2020, 0.7 in 2024); the share of
# county-years suppressed is within 0.03 of the real extract's from 2014 on, and up to 0.09 higher in 2010-2012.
# A share of heroin deaths also involves fentanyl, rising to 85% a year ahead of the county's take-off (about 37% of
# heroin deaths nationally in 2016 and 75% in 2021); T40.1 AND T40.4 is written as its own pair of files, suppressed
# separately, and those deaths carry fentanyl's extra depth in "deep" and "both".
# Criterion: a real estimate is beyond the suppression artifact if it exceeds the 95th percentile
# of its null distribution (Table 1 main: interstate +0.120, mail +0.074, courier +0.057; T1: +0.166).
# Usage (one SLURM array task): Rscript 80_validate_table1.R MECH_DIR CODE_DIR OUT_DIR HEROIN_MARKET_CSV TASK NTASKS REPS
#   TASK runs every NTASKS-th of the REPS x scenarios replicates; each replicate's statistics go to OUT_DIR/res (resumable).
#   T1SIM_PAR replicates run at once within a task, each with SLURM_CPUS_PER_TASK / T1SIM_PAR fixest threads.
#   T1SIM_MODELS picks the scripts run on each replicate: table1 (77), mech_T (58 test T), event (82), spread (85, then
#   68 and 69 in fast mode under both onset rules: section 32's null-world check), table1_heroin (77 on the heroin files),
#   table1_heroin_nofent (77 on heroin without fentanyl: the heroin files minus the heroin-and-fentanyl pair)
#   early (89, which on the half-year clock sees the arrival dates with 2A's dating error, A + SD x t(4), while the
#   deaths follow the dates themselves), virginia (91 on Virginia's counties with their counts unsuppressed, as the
#   OCME's are), eras (115), placebo (123), volume (132), layer (138) and cartel (174, with T1SIM_CARTEL naming the county cartel file,
#   for section 47); default the first two.
#   T1SIM_SCEN restricts the scenarios; T1SIM_SPREAD (counties.csv, T.bin), T1SIM_SCI and T1SIM_PY serve the spread model.
#   T1SIM_KEEP=1 keeps each replicate's files (for testing).
# For the imputed estimator and for urban confounding (scenarios and seeds unchanged):
#   model mi runs 84_table1_mi.R on each replicate, with T1SIM_MI_M kept imputations (default 10) after T1SIM_MI_BURN rounds
#   (default 3), so the imputed estimator gets its own no-effect distribution;
#   scenarios nullurb, nullurb2 and nullurb3 (appended, so the others' seeds are unchanged) are null worlds in which the true
#   plateau rises with night lights, urban share, population density and log population, by the coefficients in the file
#   T1SIM_URB (term, b; written by 220_urban_gradient.R from real 2021-23 levels with no interstate term). Connectivity has no
#   effect in them. Without T1SIM_URB these scenarios stop.
# For exact counts (scenarios and seeds unchanged):
#   T1SIM_EXACT=1 writes every count as it is, with nothing suppressed, as the restricted files are. The draws are the same as
#   without it, replicate for replicate. Model nvss runs 233_nvss_checks.R, which needs exact counts.
# For the state totals (scenarios and seeds unchanged): model mic runs 84_table1_mi.R with
#   MI_TOTALS, each round's draws tied to the replicate's state totals, which are written beside its files as state_totals.csv.
suppressMessages(library(data.table))
a <- commandArgs(TRUE); I <- normalizePath(a[1]); CD <- normalizePath(a[2]); O <- a[3]; HM <- a[4]
TASK <- as.integer(a[5]); NT <- as.integer(a[6]); REPS <- as.integer(a[7])
PAR <- as.integer(Sys.getenv("T1SIM_PAR", "1"))
MODELS <- strsplit(Sys.getenv("T1SIM_MODELS", "table1,mech_T"), "[,+]")[[1]]   # also: event (82_event_study.R)
SC <- c("null", "lead", "deep", "size", "both", "null0", "nullm1",
        "later", "null2", "null3", "lead2", "lead3", "deep2", "deep3", "later2", "later3",
        "const", "const2", "const3", "eras", "eras2", "eras3", "deephw", "deephw2", "deephw3",
        "deeptr", "deeptr2", "deeptr3", "deepout", "deepout2", "deepout3", "deephub", "deephub2", "deephub3", "deepstep", "deepstep2", "deepstep3", "deepsin", "nullurb", "nullurb2", "nullurb3"); SEED <- 20261041L
SCN <- strsplit(Sys.getenv("T1SIM_SCEN", paste(SC[1:7], collapse = ",")), "[,+]")[[1]]
SPD <- Sys.getenv("T1SIM_SPREAD", "spread"); SCI <- Sys.getenv("T1SIM_SCI", "sci/us_counties.csv"); PY <- Sys.getenv("T1SIM_PY", "python3")
NTH <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")) %/% PAR)
dir.create(file.path(O, "res"), recursive = TRUE, showWarnings = FALSE)
M_T <- c(rep(1, 10), 1.4, 1.6, 1.65, 1.65, 1.1)   # common factor, 2010-2024
H_T <- c(.2, .29, .39, .55, .69, .84, 1, 1.06, 1.1, 1.12, 1.12, 1.05, .9, .75, .6)   # heroin before fentanyl displaces it, relative to 2016
HW <- c(3.5, 1.4)   # heroin deaths per 100,000 in 2016 without fentanyl: white-powder and black-tar states

cty <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, interstate)])
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"   # half-year arrival dates (arr_p1_persist)
arr_read <- function(I, keep_state = FALSE) {
  a <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, state, arrival = arr_share1)]
  if (HY) { hf <- file.path(I, "arrival_halfyear.csv")
    stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
    h <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist, sd = arr_p1_persist_sd)]
    if (nzchar(Sys.getenv("ARRIVAL_DROP_SD"))) h <- h[sd <= 1]   # sensitivity: drop the six states with SD above a year
    a <- merge(a[, .(st, state)], h[, .(st, arrival)], by = "st") }
  if (keep_state) a else a[, .(st, arrival)] }
cty <- merge(cty, arr_read(I), by = "st")
cty <- merge(cty, fread(HM)[, .(st, white)], by = "st", all.x = TRUE)
rp <- function(f, yrs) { x <- fread(file.path(I, f), colClasses = c(fips = "integer", population = "character"))
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), pop = suppressWarnings(as.numeric(population)))] }
POP <- rbind(rp("wonder_mcd_synth_t404.tsv", 2010:2017), rp("wonder_sr_synth_2018_2024.tsv", 2018:2024))[!is.na(pop) & pop > 0]
cty <- merge(cty, POP[year == 2013, .(fips, zpop = as.numeric(scale(log(pop))))], by = "fips")
EXACT <- nzchar(Sys.getenv("T1SIM_EXACT"))   # no suppression
hid <- function(v) if (EXACT) as.character(v) else fifelse(v >= 1 & v <= 9, "Suppressed", as.character(v))
UG <- 0   # nullurb: the true plateau's urban gradient
if (any(grepl("^nullurb", SCN))) {
  uc <- fread(Sys.getenv("T1SIM_URB"))[, setNames(b, term)]
  stopifnot(all(c("ntl", "urban", "density", "zpop") %in% names(uc)))
  uf <- unique(fread(file.path(I, "frame.csv"))[, .(fips, ntl, urban, density)])
  cty <- merge(cty, uf, by = "fips", all.x = TRUE)
  cty[, ug := uc[["ntl"]] * fcoalesce(ntl, 0) + uc[["urban"]] * fcoalesce(urban, 0) + uc[["density"]] * fcoalesce(density, 0) + uc[["zpop"]] * zpop]
  cty[, ug := ug - mean(ug)]   # centred, so the national level is unchanged
} else cty[, ug := 0]
if (file.exists(file.path(I, "test1_county.csv"))) {   # test 1's mail and broadband, SD units, matched without reordering
  t1 <- fread(file.path(I, "test1_county.csv"))[, .(fips, mz = as.numeric(scale(mail)), bz = as.numeric(scale(bb_acs)))]
  cty[, `:=`(mz = fcoalesce(t1$mz[match(fips, t1$fips)], 0), bz = fcoalesce(t1$bz[match(fips, t1$fips)], 0))]
} else cty[, `:=`(mz = 0, bz = 0)]
if (file.exists(file.path(I, "county_roads.csv"))) {   # the placebo road, SD units, matched without reordering
  cr <- fread(file.path(I, "county_roads.csv")); cty[, highway := fcoalesce(cr$highway[match(fips, cr$fips)], min(cr$highway))]
} else cty[, highway := 0]
if (file.exists(file.path(I, "county_volume.csv"))) {   # checks 3 and 4: truck traffic, and closeness among counties with no interstate
  cvv <- fread(file.path(I, "county_volume.csv")); cty[, `:=`(truckz = fcoalesce(cvv$tv[match(fips, cvv$fips)], 0), nearz = fcoalesce(cvv$near[match(fips, cvv$fips)], 0))]
} else cty[, `:=`(truckz = 0, nearz = 0)]
if (file.exists(file.path(I, "county_layer.csv"))) {   # the layer test: named drug-market counties, and any interstate or hub
  cll <- fread(file.path(I, "county_layer.csv")); cty[, `:=`(hubd = fcoalesce(cll$hub[match(fips, cll$fips)], 0L), stepd = fcoalesce(cll$hub[match(fips, cll$fips)] + cll$conn[match(fips, cll$fips)], 0L))]
} else cty[, `:=`(hubd = 0, stepd = 0)]
if (nzchar(Sys.getenv("T1SIM_CARTEL"))) {   # section 47b: Sinaloa territory for the rival's world
  ck <- fread(Sys.getenv("T1SIM_CARTEL")); cty[, sind := fcoalesce(as.numeric(ck$sinaloa_div[match(fips, as.integer(ck$fips))]), 1)]
} else cty[, sind := 1]
POP <- merge(POP, cty, by = "fips")
cat("simulation frame:", nrow(cty), "counties,", nrow(POP), "county-years; states without a market type:", cty[is.na(white), uniqueN(st)], "\n")

gen <- function(sc, seed, dir) {
  set.seed(seed); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (f in c("frame.csv", "mail_facilities.csv", "arrival_dqs.csv", "arrival_halfyear.csv", "mech_county.csv", "mech_dose.csv",
              "test1_county.csv", "nflis_analog_state_year.csv", "county_roads.csv", "county_volume.csv", "county_layer.csv"))
    if (file.exists(file.path(I, f))) file.symlink(file.path(I, f), file.path(dir, f))
  sts <- as.character(unique(cty$st)); us <- setNames(rnorm(length(sts), 0, .3), sts)
  n <- nrow(cty); ai <- rnorm(n, 0, .5)
  wd <- sub("[23]$", "", sc); sh <- if (grepl("[23]$", sc)) as.numeric(substring(sc, nchar(sc))) - 1 else 0   # world; years later than 1
  cv <- cty[, .(fips, d = 1 + sh + rnorm(n, 0, 1.2) - (wd == "lead") * .5 * interstate + (wd == "later") * .5 * interstate - (wd == "size") * .5 * zpop - (sc == "null0") - 2 * (sc == "nullm1"),
                lp = log(fifelse(is.na(white) | white == 1, 14, 6)) + us[as.character(st)] + ai + (wd %in% c("deep", "both")) * .12 * interstate + (wd == "deephw") * .12 * highway + (wd == "deeptr") * .12 * truckz + (wd == "deepout") * .12 * nearz + (wd == "deephub") * log(1.2) * hubd + (wd == "deepstep") * log(1.2) * stepd + (wd == "deepsin") * .12 * interstate * sind + (wd == "nullurb") * ug,
                lb = log(.8) + .5 * ai + rnorm(n, 0, .3), b = rnorm(n, 0, .03))]
  x <- merge(POP, cv, by = "fips"); t <- x$year
  ef <- if (wd == "const") exp(.12 * (x$interstate + x$mz + x$bz)) else if (wd == "eras")
    exp(.12 * ((t <= 2017) * (x$mz + x$bz) + (t >= 2018) * x$interstate)) else 1   # test 1's worlds
  r <- (exp(x$lb) + exp(x$lp) * ef * M_T[t - 2009] * plogis((t - x$arrival - x$d) / .8)) * exp(x$b * (t - 2017))
  y <- rpois(nrow(x), x$pop / 1e5 * r * rgamma(nrow(x), 5, 5))
  x[, deaths := hid(y)]
  w <- function(f, yrs, v = "deaths") fwrite(x[year %in% yrs, .(fips = sprintf("%05d", fips), year, deaths = get(v), population = pop)],
                                             file.path(dir, f), sep = "\t")
  w("wonder_mcd_synth_t404.tsv", 2010:2017); w("wonder_sr_synth_2018_2024.tsv", 2018:2024)
  fwrite(x[st == 51, .(fips, year, period = "full year", fentanyl_deaths = y[x$st == 51])], file.path(dir, "va_raw.csv"))   # for 91
  if ("mic" %in% MODELS)   # the state totals WONDER would publish: exact, or bounds of 1 and 9 where the state's own total is 1-9
    fwrite(data.table(st = x$st, year = x$year, y = y)[, .(tot = sum(y)), by = .(st, year)][, .(st, year, lo = fifelse(tot >= 1 & tot <= 9, 1, tot),
                                                                                             hi = fifelse(tot >= 1 & tot <= 9, 9, tot))], file.path(dir, "state_totals.csv"))
  x[, lh := log(fifelse(is.na(white) | white == 1, HW[1], HW[2])) + us[as.character(st)] + (ai + rnorm(n, 0, 1))[match(fips, cty$fips)]]
  L <- plogis((t - x$arrival - x$d) / .8); ez <- exp(.12 * x$interstate * L)   # the county's take-off; fentanyl's extra depth
  rh <- exp(x$lh) * H_T[t - 2009] * (1 - .95 * plogis(t - x$arrival - x$d - 4)) * exp(x$b * (t - 2017))
  sh <- .85 * plogis((t - x$arrival - x$d + 1) / .8)                          # share also involving fentanyl
  ho <- rh * (1 - sh) * (if (wd == "both") ez else 1)                          # heroin without fentanyl
  hf <- rh * sh * (if (wd %in% c("deep", "both")) ez else 1)                   # heroin with fentanyl
  yh <- rpois(nrow(x), x$pop / 1e5 * (ho + hf) * rgamma(nrow(x), 5, 5))
  yhf <- rbinom(nrow(x), yh, hf / (ho + hf))
  x[, `:=`(hdeaths = hid(yh), hfdeaths = hid(yhf))]
  w("wonder_mcd_heroin_t401.tsv", 2010:2017, "hdeaths"); w("wonder_sr_heroin_2018_2024.tsv", 2018:2024, "hdeaths")
  w("wonder_mcd_heroin_and_fent_t401_x_t404.tsv", 2010:2017, "hfdeaths"); w("wonder_sr_heroin_and_fent_2018_2024.tsv", 2018:2024, "hfdeaths")
  if (HY) fwrite(fread(file.path(I, "arrival_halfyear.csv"))[, .(st_fips, arr_p1_persist = arr_p1_persist + fcoalesce(arr_p1_persist_sd, 0) * rt(.N, 4))],
                 file.path(dir, "arrival_seen.csv"))   # the dates 89 sees
  nr <- function(v, yr) sum(v[t == yr]) / sum(x$pop[t == yr]) * 1e5
  data.table(supp = mean(x$deaths == "Suppressed"), rate_2016 = nr(y, 2016), rate_2022 = nr(y, 2022), h_supp = mean(x$hdeaths == "Suppressed"),
             h_rate_2010 = nr(yh, 2010), h_rate_2016 = nr(yh, 2016), h_rate_2020 = nr(yh, 2020), h_rate_2024 = nr(yh, 2024),
             h_fent_2016 = sum(yhf[t == 2016]) / sum(yh[t == 2016]), h_fent_2021 = sum(yhf[t == 2021]) / sum(yh[t == 2021])) }

run <- function(script, args, env = character(0)) {   # the script unchanged, with its command-line arguments and fixest's threads set here
  ex <- sprintf('suppressMessages(library(fixest)); setFixest_nthreads(%s); commandArgs <- function(trailingOnly = FALSE) c(%s); source("%s")',
                NTH, paste(sprintf("'%s'", args), collapse = ", "), file.path(CD, script))
  system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(ex)), stdout = TRUE, stderr = TRUE,
          env = c(sprintf("SLURM_CPUS_PER_TASK=%d", NTH), env)) }   # 58 sets its own threads from this

one <- function(sc, rep) {
  id <- sprintf("%s_%03d", sc, rep); rf <- file.path(O, "res", paste0(id, ".csv")); if (file.exists(rf)) return(invisible())
  dir <- file.path(O, "w", id); t0 <- Sys.time(); g <- gen(sc, SEED + 1000L * match(sc, SC) + rep, dir)
  l1 <- l2 <- l3 <- character(0); t1 <- t2 <- t3 <- NULL
  if ("table1" %in% MODELS) { l1 <- run("77_table1.R", c(dir, file.path(dir, "t1.csv")))
    t1 <- tryCatch(fread(file.path(dir, "t1.csv"))[, .(model = "table1", stat = term, variant, b, se, p)], error = function(e) NULL) }
  if ("mech_T" %in% MODELS) { l2 <- run("58_mech_models.R", c(dir, file.path(dir, "out"), "T"))
    t2 <- tryCatch(fread(file.path(dir, "out", "mech_tests_T.csv"))[, .(model = "mech_T", stat, variant, b, se, p = p_one_sided)], error = function(e) NULL) }
  if ("event" %in% MODELS) { l3 <- run("82_event_study.R", c(dir, file.path(dir, "es")))
    t3 <- tryCatch(rbind(
      fread(file.path(dir, "es", "event_study_summary.csv"))[, .(model = "event", stat = paste(exposure, stat), variant, b, se, p = pnorm(-z))],
      fread(file.path(dir, "es", "event_study.csv"))[grepl("interstate", term), .(model = "event_bins", stat = term, variant, b, se, p)]),
      error = function(e) NULL) }
  t4 <- NULL; l4 <- character(0)
  if ("spread" %in% MODELS) { sd <- file.path(dir, "spread"); dir.create(sd)
    for (f in c("counties.csv", "T.bin")) file.symlink(normalizePath(file.path(SPD, f)), file.path(sd, f))
    for (f in c("commute_shares.csv", "migration_shares.csv")) file.symlink(file.path(I, f), file.path(dir, f))
    l4 <- system2(PY, c("-I", file.path(CD, "85_onsets.py"), dir, sd, file.path(I, "arrival_dqs.csv"), sd), stdout = TRUE, stderr = TRUE)
    for (rule in c("standard", "robust")) { ev <- c(sprintf("ONSET_RULE=%s", rule), "SPREAD_FAST=1")
      on <- file.path(dir, paste0("N_", rule)); oe <- file.path(dir, paste0("E_", rule))
      l4 <- c(l4, run("68_network_race.R", c(sd, dir, normalizePath(SCI), on), ev))
      l4 <- c(l4, system2(PY, c("-I", file.path(CD, "69_effective_distance.py")), stdout = TRUE, stderr = TRUE,
                          env = c(ev, sprintf("SPREAD_DIR=%s", sd), sprintf("SPREAD_OUT=%s", oe))))
      t4 <- rbind(t4, tryCatch(fread(file.path(on, "spread_N_tests.csv"))[, .(model = paste0("spread_N_", rule), stat, variant, b, se, p = p_one_sided)],
                               error = function(e) NULL),
                  tryCatch(fread(file.path(oe, "spread_E_tests.csv"))[, .(model = paste0("spread_E_", rule), stat, variant, b = value, se = NA_real_,
                                                                         p = if ("p_one_sided" %in% names(.SD)) p_one_sided else NA_real_,
                                                                         extra = if ("seed_region" %in% names(.SD)) as.character(seed_region) else NA_character_)],
                           error = function(e) NULL), fill = TRUE) } }
  t5 <- t6 <- NULL; l5 <- l6 <- character(0)
  if ("table1_heroin" %in% MODELS) { l5 <- run("77_table1.R", c(dir, file.path(dir, "t1h.csv")), "TABLE1_OUTCOME=heroin")
    t5 <- tryCatch(fread(file.path(dir, "t1h.csv"))[, .(model = "table1_heroin", stat = term, variant, b, se, p)], error = function(e) NULL) }
  if ("early" %in% MODELS) { l6 <- run("89_early_warning.R", c(dir, file.path(dir, "ew.csv")), if (HY) paste0("ARRIVAL_FILE=", file.path(dir, "arrival_seen.csv")))
    t6 <- tryCatch(melt(fread(file.path(dir, "ew.csv"))[, n_states := as.numeric(n_states)], id.vars = "variant", variable.name = "stat",
                        value.name = "b", variable.factor = FALSE)[, .(model = "early", stat, variant, b)], error = function(e) NULL) }
  t7 <- NULL; l7 <- character(0)
  if ("virginia" %in% MODELS) { l7 <- run("91_virginia_ocme.R", c(dir, file.path(dir, "va_raw.csv"), file.path(dir, "va.csv"), "0"))
    t7 <- tryCatch(fread(file.path(dir, "va.csv"))[, .(model = "virginia", stat = term, variant, b, se, p)], error = function(e) NULL) }
  t8 <- NULL; l8 <- character(0)
  if ("table1_heroin_nofent" %in% MODELS) { l8 <- run("77_table1.R", c(dir, file.path(dir, "t1hn.csv")), "TABLE1_OUTCOME=heroin_nofent")
    t8 <- tryCatch(fread(file.path(dir, "t1hn.csv"))[, .(model = "table1_heroin_nofent", stat = term, variant, b, se, p)], error = function(e) NULL) }
  t9 <- NULL; l9 <- character(0)
  if ("eras" %in% MODELS) { l9 <- run("115_eras.R", c(dir, file.path(dir, "eras.csv")))
    t9 <- tryCatch(fread(file.path(dir, "eras.csv"))[, .(model = "eras", stat = term, variant, b, se, p = pnorm(-z))], error = function(e) NULL) }
  t10 <- NULL; l10 <- character(0)
  if ("placebo" %in% MODELS) { l10 <- run("123_placebo_table1.R", c(dir, file.path(dir, "placebo.csv")))
    t10 <- tryCatch(fread(file.path(dir, "placebo.csv"))[, .(model = "placebo", stat = term, variant, b, se, p = pnorm(-z))], error = function(e) NULL) }
  t11 <- NULL; l11 <- character(0)
  if ("volume" %in% MODELS) { l11 <- run("132_volume_table1.R", c(dir, file.path(dir, "volume.csv")), "VOL_SIM=1")
    t11 <- tryCatch(fread(file.path(dir, "volume.csv"))[, .(model = "volume", stat = paste(spec, term), variant = as.character(fill), b, se, p = pnorm(-z))], error = function(e) NULL) }
  t12 <- NULL; l12 <- character(0)
  if ("layer" %in% MODELS) { l12 <- run("138_layer_test.R", c(dir, file.path(I, "wonder_ucd_od_county_year.tsv"), file.path(dir, "layer.csv")), "LAYER_SIM=1")
    t12 <- tryCatch(fread(file.path(dir, "layer.csv"))[, .(model = "layer", stat = paste(design, size, term), variant = as.character(fill), b, se, p = pnorm(-z))], error = function(e) NULL) }
  t14 <- NULL; l14 <- character(0)
  if ("mi" %in% MODELS) { l14 <- run("84_table1_mi.R", c(dir, file.path(dir, "t1mi.csv"), Sys.getenv("T1SIM_MI_M", "10"), Sys.getenv("T1SIM_MI_BURN", "3")))
    t14 <- tryCatch(fread(file.path(dir, "t1mi.csv"))[, .(model = "table1_mi", stat = term, variant, b, se, p)], error = function(e) NULL) }
  for (dw in c("beta", "pboot", "pbootw")) if (paste0("mi_", dw) %in% MODELS) {   # 84 with a draw of the parameters each round
    of <- file.path(dir, paste0("t1mi_", dw, ".csv"))
    l14 <- c(l14, run("84_table1_mi.R", c(dir, of, Sys.getenv("T1SIM_MI_M", "10"), Sys.getenv("T1SIM_MI_BURN", "3")), paste0("MI_DRAW=", dw)))
    t14 <- rbind(t14, tryCatch(fread(of)[, .(model = paste0("table1_mi_", dw), stat = term, variant, b, se, p)], error = function(e) NULL)) }
  if ("mic" %in% MODELS) {  # 84 with each round's draws tied to the state totals
    of <- file.path(dir, "t1mic.csv")
    l14 <- c(l14, run("84_table1_mi.R", c(dir, of, Sys.getenv("T1SIM_MI_M", "10"), Sys.getenv("T1SIM_MI_BURN", "3")), paste0("MI_TOTALS=", file.path(dir, "state_totals.csv"))))
    t14 <- rbind(t14, tryCatch(fread(of)[, .(model = "table1_mi_totals", stat = term, variant, b, se, p)], error = function(e) NULL)) }
  t13 <- NULL; l13 <- character(0)
  if ("cartel" %in% MODELS) { l13 <- run("174_cartel_test.R", c(dir, Sys.getenv("T1SIM_CARTEL"), file.path(dir, "cartel.csv")), "CARTEL_SIM=1")
    t13 <- tryCatch(fread(file.path(dir, "cartel.csv"))[, .(model = "cartel", stat = paste(sample, spec, term), variant = as.character(fill), b, se, p = pnorm(-z))], error = function(e) NULL) }
  t15 <- NULL; l15 <- character(0)
  if ("nvss" %in% MODELS) { l15 <- run("233_nvss_checks.R", c(dir, file.path(dir, "nvss.csv")))
    t15 <- tryCatch(fread(file.path(dir, "nvss.csv"))[, .(model = "nvss", stat, variant, b, se, p, n)], error = function(e) NULL) }
  r <- rbindlist(list(t1, t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15), fill = TRUE)   # NULL-safe: an empty table if every script failed
  if (is.null(r) || !nrow(r)) r <- data.table(model = "error", stat = paste(tail(c(l1, l2, l3, l4, l5, l6, l7, l8, l9, l10, l11, l12, l13, l14, l15), 6), collapse = " | "))
  r[, `:=`(scenario = sc, rep = rep)][, (names(g)) := g][, secs := as.numeric(difftime(Sys.time(), t0, units = "secs"))]
  fwrite(r, rf); if (!nzchar(Sys.getenv("T1SIM_KEEP"))) unlink(dir, recursive = TRUE); cat(id, round(r$secs[1]), "s\n") }

jobs <- CJ(rep = seq_len(REPS), sc = SC[SC %in% SCN], sorted = FALSE)[order(rep)]   # scenarios interleaved
my <- jobs[(seq_len(.N) - 1L) %% NT == TASK]
invisible(parallel::mclapply(seq_len(nrow(my)), function(k) one(my$sc[k], my$rep[k]), mc.cores = PAR, mc.preschedule = FALSE))
