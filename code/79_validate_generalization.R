# Section 31's design check: size and power of G1, G2 and the checks
# (78_generalization.R) on simulated WONDER extracts with a known truth. Each replicate writes the ten files in WONDER's
# format and runs 78 on them (GEN_FAST=1: the primary variants only). Outcomes are synthetic, on real county
# populations (the population column of the fentanyl extracts) and covariates. National rates are the approximate
# published NCHS figures in NAT (78 takes its weights from the same table), never the stimulant or cocaine extracts.
# Counts of 1-9 are written as "Suppressed".
# A county's curve is the national curve shifted in time (years ahead), times state, county, trend and noise terms:
#   stimulant deaths: region (West 2 ahead ... Northeast 2 behind) plus the scenario's shift; cocaine: none;
#   fentanyl (T40.4) and fentanyl co-involvement: region (Northeast 1 ahead ... West 3 behind) + 0.4 x interstate.
# Co-involvement adds deaths, or under displacement (_disp) takes a share of the deaths the drug would have caused
# anyway (cocaine's share rises earlier and higher, as in NAT).
# Scenarios:
#   null_flat       no interstate pattern in anything, fentanyl included
#   null            stimulants: none; fentanyl and co-involvement arrive first in connected counties
#   null_disp       as null, with displacement
#   connected       stimulant deaths 0.6 years ahead per SD of interstate density
#   connected_disp  as connected, with displacement
#   remote          0.6 years behind per SD of interstate density
#   size            0.6 years ahead per SD of log population
#   arrival         discrete arrival instead of a shifted curve: a county's methamphetamine deaths ramp up from a
#                   legacy level after its own arrival year (West 2011, Midwest 2013, South 2014, Northeast 2016; county
#                   SD 1.5 years; 0.6 years earlier per SD of interstate density)
# Writes OUT_DIR/generalization_sim_raw.csv (every replicate) and generalization_sim.csv (rejection rates).
# Usage: Rscript 79_validate_generalization.R MECH_DIR SPREAD_DIR HEROIN_MARKET_CSV OUT_DIR [REPS] [WORKERS] [SCENARIOS]
#   GEN_KEEP=1 keeps each replicate's files (OUT_DIR/w/SCENARIO-NUMBER_REP) for inspection.
suppressMessages({library(data.table); library(parallel)})
a <- commandArgs(TRUE); I <- a[1]; S <- a[2]; HM <- a[3]; O <- a[4]
REPS <- if (length(a) > 4) as.integer(a[5]) else 40L; W <- if (length(a) > 5) as.integer(a[6]) else 4L
ALL <- c("null_flat", "null", "null_disp", "connected", "connected_disp", "remote", "size", "arrival")
SC <- if (length(a) > 6) strsplit(a[7], ",")[[1]] else ALL
RS <- file.path(R.home("bin"), "Rscript"); R78 <- normalizePath("code/78_generalization.R")
dir.create(file.path(O, "w"), showWarnings = FALSE, recursive = TRUE)
SEED <- 20261034L

YRS <- 2010:2024
NAT <- data.table(year = YRS,   # deaths per 100,000 and shares with fentanyl; approximate NCHS figures, as in 78
  stim = c(.5, .6, .8, 1, 1.3, 1.8, 2.4, 3.2, 3.9, 5, 7.5, 10, 10.4, 10.5, 8.4),
  stim_fs = c(.02, .02, .02, .02, .04, .08, .15, .25, .33, .42, .52, .58, .6, .6, .58),
  coc = c(1.3, 1.4, 1.4, 1.6, 1.7, 2.1, 3.3, 4.3, 4.5, 4.9, 6, 7.3, 8.2, 8.6, 6.5),
  coc_fs = c(.03, .03, .03, .03, .08, .18, .35, .45, .55, .6, .7, .7, .7, .7, .7),
  fent = c(1, .8, .8, 1, 1.8, 3.1, 6.2, 9, 9.9, 11.4, 17.8, 21.8, 22.7, 22.5, 14))
curve <- function(v) approxfun(YRS, log(v), rule = 2); share <- function(v) approxfun(YRS, v, rule = 2)
L_SNF <- curve(NAT$stim * (1 - NAT$stim_fs)); L_SF <- curve(NAT$stim * NAT$stim_fs); L_ST <- curve(NAT$stim); S_S <- share(NAT$stim_fs)
L_CNF <- curve(NAT$coc * (1 - NAT$coc_fs)); L_CF <- curve(NAT$coc * NAT$coc_fs); L_CT <- curve(NAT$coc); S_C <- share(NAT$coc_fs)
L_FEN <- curve(NAT$fent)
SH_NF <- c(West = 2, Midwest = 0, South = -.5, Northeast = -2)
SH_F <- c(West = -3, Midwest = .5, South = 0, Northeast = 1)
A_REG <- c(West = 2011, Midwest = 2013, South = 2014, Northeast = 2016)

cty <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, interstate)])
cty <- merge(cty, fread(file.path(S, "counties.csv"))[, .(fips, region, pop2013)], by = "fips")
cty[, zpop := as.numeric(scale(log(pop2013)))]
rp <- function(f, yrs) { x <- fread(file.path(I, f), colClasses = c(fips = "integer", population = "character"))
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), pop = suppressWarnings(as.numeric(population)))] }
POP <- rbind(rp("wonder_mcd_synth_t404.tsv", 2010:2017), rp("wonder_sr_synth_2018_2024.tsv", 2018:2024))
POP <- merge(POP[!is.na(pop) & pop > 0], cty, by = "fips")
cat("simulation frame:", uniqueN(POP$fips), "counties,", nrow(POP), "county-years\n")

gen <- function(sc, seed, dir) {
  set.seed(seed); dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  disp <- grepl("_disp$", sc); sc0 <- sub("_disp$", "", sc)
  sts <- as.character(sort(unique(cty$st))); re <- function() setNames(rnorm(length(sts), 0, .3), sts)
  us <- re(); uf <- re(); uc <- re(); ucf <- re(); ufe <- re()
  n <- nrow(cty); z1 <- rnorm(n)
  lead <- switch(sc0, connected = .6 * cty$interstate, remote = -.6 * cty$interstate, size = .6 * cty$zpop, rep(0, n))
  cv <- cty[, .(fips, a_s = .5 * z1, a_f = .5 * (.5 * z1 + sqrt(.75) * rnorm(n)), a_c = .5 * (.5 * z1 + sqrt(.75) * rnorm(n)),
                a_fe = .5 * rnorm(n), b_s = rnorm(n, 0, .03), b_c = rnorm(n, 0, .03), sh_s = SH_NF[region] + lead,
                sh_f = SH_F[region] + (sc != "null_flat") * .4 * interstate,
                arr = A_REG[region] + rnorm(n, 0, 1.5) - (sc == "arrival") * .6 * interstate)]
  d <- merge(POP, cv, by = "fips"); s <- as.character(d$st); e <- d$pop / 1e5; N <- nrow(d); t <- d$year
  fr <- function() rgamma(N, 5, 5)   # county-year overdispersion
  ms <- us[s] + .4 * (d$region == "West") + d$a_s + d$b_s * (t - 2017) - .2
  mc <- uc[s] + d$a_c + d$b_c * (t - 2017) - .2
  ls <- if (sc == "arrival") log(.5) + log1p(7 * plogis((t - d$arr) / .8)) else if (disp) L_ST(t + d$sh_s) else L_SNF(t + d$sh_s)
  if (disp) {
    y_s <- rpois(N, e * exp(ls + ms) * fr()); y_sf <- rbinom(N, y_s, S_S(t + d$sh_f)); y_snf <- y_s - y_sf
    y_c <- rpois(N, e * exp(L_CT(t) + mc) * fr()); y_cf <- rbinom(N, y_c, S_C(t + d$sh_f)); y_cnf <- y_c - y_cf
  } else {
    y_snf <- rpois(N, e * exp(ls + ms) * fr()); y_sf <- rpois(N, e * exp(L_SF(t + d$sh_f) + uf[s] + d$a_f - .2) * fr())
    y_cnf <- rpois(N, e * exp(L_CNF(t) + mc) * fr()); y_cf <- rpois(N, e * exp(L_CF(t + d$sh_f) + ucf[s] + d$a_c - .2) * fr())
  }
  y_fe <- rpois(N, e * exp(L_FEN(t + d$sh_f) + ufe[s] + d$a_fe - .2) * fr())
  cell <- function(y) fifelse(y >= 1 & y <= 9, "Suppressed", as.character(y))
  d[, `:=`(s_tot = cell(y_snf + y_sf), s_and = cell(y_sf), c_tot = cell(y_cnf + y_cf), c_and = cell(y_cf), fe = cell(y_fe))]
  out <- function(col, f, yrs) fwrite(d[year %in% yrs, .(fips = sprintf("%05d", fips), year, deaths = get(col), population = pop)],
                                      file.path(dir, f), sep = "\t")
  F <- c(s_tot = "stim_t436", s_and = "stim_and_fent_t436_x_t404", c_tot = "cocaine_t405", c_and = "cocaine_and_fent_t405_x_t404", fe = "synth_t404")
  G <- c(s_tot = "stim_2018_2024", s_and = "stim_and_fent_2018_2024", c_tot = "cocaine_2018_2024", c_and = "cocaine_and_fent_2018_2024", fe = "synth_2018_2024")
  for (k in names(F)) { out(k, sprintf("wonder_mcd_%s.tsv", F[[k]]), 2010:2017); out(k, sprintf("wonder_sr_%s.tsv", G[[k]]), 2018:2024) }
  invisible(d[, .(supp_stim = mean(s_tot == "Suppressed"), supp_and = mean(s_and == "Suppressed"))]) }

one <- function(job) {   # each replicate's statistics go to OUT_DIR/res, so a stopped run keeps (and resumes) its work
  id <- sprintf("%d_%03d", match(job$sc, ALL), job$rep); rf <- file.path(O, "res", paste0(id, ".csv"))
  if (file.exists(rf)) return(invisible(NULL))
  dir <- file.path(O, "w", id)   # short names: Windows path limit
  sup <- gen(job$sc, job$seed, file.path(dir, "in"))
  t0 <- Sys.time()
  log <- system2(RS, c(shQuote(R78), shQuote(file.path(dir, "in")), shQuote(I), shQuote(S), shQuote(HM), shQuote(file.path(dir, "out"))),
                 stdout = TRUE, stderr = TRUE)
  r <- tryCatch(fread(file.path(dir, "out", "generalization_tests.csv")), error = function(e) NULL)
  if (!nzchar(Sys.getenv("GEN_KEEP"))) unlink(dir, recursive = TRUE)
  if (is.null(r)) r <- data.table(error = paste(tail(log, 6), collapse = " | "))
  r[, `:=`(scenario = job$sc, rep = job$rep, secs = as.numeric(difftime(Sys.time(), t0, units = "secs")),
           supp_stim = sup$supp_stim, supp_and = sup$supp_and)]
  fwrite(r, rf); invisible(NULL) }

jobs <- unlist(lapply(SC, function(sc) lapply(seq_len(REPS), function(r) list(sc = sc, rep = r, seed = SEED + 1000L * match(sc, ALL) + r))), recursive = FALSE)
jobs <- jobs[order(sapply(jobs, `[[`, "rep"))]   # interleave the scenarios, so a partial run covers all of them
dir.create(file.path(O, "res"), showWarnings = FALSE)
Sys.setenv(GEN_FAST = "1", GEN_THREADS = "2")
if (W > 1) {
  cl <- makePSOCKcluster(W); on.exit(stopCluster(cl))
  clusterExport(cl, c("O", "I", "S", "HM", "RS", "R78", "ALL", "YRS", "L_SNF", "L_SF", "L_ST", "S_S", "L_CNF", "L_CF", "L_CT", "S_C",
                      "L_FEN", "SH_NF", "SH_F", "A_REG", "cty", "POP", "gen"))
  clusterEvalQ(cl, { suppressMessages(library(data.table)); Sys.setenv(GEN_FAST = "1", GEN_THREADS = "2") })
  invisible(parLapplyLB(cl, jobs, one, chunk.size = 1))
} else invisible(lapply(jobs, one))
res <- rbindlist(lapply(list.files(file.path(O, "res"), full.names = TRUE), fread), fill = TRUE)
fwrite(res, file.path(O, "generalization_sim_raw.csv"))
if ("error" %in% names(res)) { cat("failed replicates:", res[!is.na(error), .N], "\n"); print(res[!is.na(error), .(scenario, rep, error)][1:3]) }
ok <- if ("error" %in% names(res)) res[is.na(error)] else res
sm <- ok[, .(reps = .N, mean_b = mean(b), sd_b = sd(b), mean_se = mean(se), reject_5pct = mean(p_one_sided < .05),
             reject_two_sided = mean(p_two_sided < .05), mean_events = mean(events)), by = .(stat, variant, scenario)]
# the decision rules, per replicate: G2 counts only with G1 and a non-significant cocaine slope
pv <- function(r, st, v, col = "p_one_sided") r[stat == st & variant == v][[col]]
dec <- ok[, { g1 <- pv(.SD, "G1 lead slope, stimulants without fentanyl", "mid") < .05
  g2 <- g1 & pv(.SD, "G2 lead slope, stimulants minus cocaine (both without fentanyl)", "mid") < .05 &
    pv(.SD, "G2 condition: lead slope, cocaine without fentanyl (two-sided)", "mid", "p_two_sided") >= .05
  cf <- pv(.SD, "Check: lead slope, stimulants with fentanyl", "fill5") < .05
  of <- pv(.SD, "Onset check: interstate and the fentanyl onset hazard", "robust") < .05
  .(G1 = g1, G2 = g2, check_F = cf, onset_check = of, G1_G2_check = g1 & g2 & cf) }, by = .(scenario, rep)]
dsm <- dec[, c(.(reps = .N), lapply(.SD, mean)), by = scenario, .SDcols = c("G1", "G2", "check_F", "onset_check", "G1_G2_check")]
ds <- melt(dsm, id.vars = c("scenario", "reps"), variable.name = "stat", value.name = "reject_5pct")
sm <- rbind(sm, ds[, `:=`(stat = paste("Decision:", stat), variant = "decision")], fill = TRUE)
fwrite(sm, file.path(O, "generalization_sim.csv"))
cat("\nseconds per replicate (78):", round(mean(ok$secs)), "\n")
print(dcast(sm[!grepl("Descriptive|mail|courier", stat)], stat + variant ~ scenario, value.var = "reject_5pct"), digits = 2, nrows = 200)
print(dcast(sm[grepl("condition", stat)], stat + variant ~ scenario, value.var = "reject_two_sided"), digits = 2)
