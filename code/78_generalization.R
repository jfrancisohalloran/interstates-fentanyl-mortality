# Section 31 tests: is "connected first" general to the P2P methamphetamine surge? Outcomes are WONDER drug-poisoning deaths
# without fentanyl: STIM_NF = T43.6 - (T43.6 AND T40.4); COC_NF = T40.5 - (T40.5 AND T40.4) (placebo); check: STIM_F = T43.6
# AND T40.4 (suppressed = 5); onset check: fentanyl (T40.4) deaths. Suppressed cells (1-9) become intervals by section 21's
# rules (43_placebo_rx_nofent.R); fills: midpoint (main), lower and upper bounds. Event study: Poisson, log-population offset,
# county + state x year + urban-rural x year FE, year slopes on controls D (C as a sensitivity), interstate, mail and courier
# density each x year (2010 reference), SEs clustered by state. STIM_NF and COC_NF are fitted as one stacked model with every
# FE, slope and exposure term specific to the outcome (its stimulant part is identical to a stimulant-only fit; the stacking
# gives the covariance across outcomes). Lead slope L: if connected counties run L years ahead on the national curve, the
# interstate x year terms follow beta_t = c + L * g_t, where g_t is the national log growth of the outcome (centred difference,
# one-sided at the ends, 2010 = 0 among the betas). L is the OLS slope of the 15 betas on g_t: a fixed linear combination of
# the terms, with g_t from the approximate published national rates in NAT, fixed before estimation. G1 L(STIM_NF) > 0. G2
# L(STIM_NF) - L(COC_NF) > 0, with the stimulant weights for both, counted only if G1 holds and L(COC_NF) is not significant
# (two-sided). Check: L(STIM_F) > 0, with its own weights. Onset check (section 26's T1 under a size-robust rule): interstate
# raises the yearly hazard of fentanyl onset, the first year from 2014 with a shown count and a lower-bound rate >= 10 per
# 100,000; 2013 population >= 20,000; counties meeting the rule in 2010-2013 dropped; cloglog with state + year FE, T1's
# covariates, log 2013 population and the 2010-2012 lower-bound rate. The simulation check found no valid onset test with power
# for stimulant deaths, so their onset hazard (the same rule at 5 per 100,000) is a further check; the T1-like rule
# (lower-bound rate only, no floor) is kept for comparison. Primary rows are flagged in OUT_DIR/generalization_tests.csv; the
# rest are sensitivities and further checks. DATA_DIR holds the ten WONDER files (79_validate_generalization.R writes simulated
# ones in the same format). GEN_FAST=1 fits only what the simulation check needs; GEN_THREADS sets fixest's threads.
# Usage: Rscript 78_generalization.R DATA_DIR MECH_DIR SPREAD_DIR HEROIN_MARKET_CSV OUT_DIR
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); DD <- a[1]; I <- a[2]; S <- a[3]; HM <- a[4]; O <- a[5]
FAST <- nzchar(Sys.getenv("GEN_FAST"))
if (nzchar(Sys.getenv("GEN_THREADS"))) setFixest_nthreads(as.integer(Sys.getenv("GEN_THREADS")))
dir.create(O, showWarnings = FALSE, recursive = TRUE)

base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(S, "counties.csv"))[, .(fips, pop2013, lpop = log(pop2013))], by = "fips")
base[, band := cut(pop2013, c(0, 2e4, 5e4, 1e5, 2e5, Inf), right = FALSE, labels = FALSE)]
hm <- fread(HM)
rd <- function(file, yrs) {
  x <- fread(file.path(DD, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), deaths, wpop = suppressWarnings(as.numeric(population)))] }
both <- function(f1, f2) rbind(rd(f1, 2010:2017), rd(f2, 2018:2024))
lo <- function(d) fifelse(d == "Suppressed", 1, suppressWarnings(as.numeric(d)))
hi <- function(d) fifelse(d == "Suppressed", 9, suppressWarnings(as.numeric(d)))
nf <- function(tot, and) {   # section 21's interval rules
  x <- merge(tot[, .(fips, year, wpop, r = deaths)], and[, .(fips, year, q = deaths)], by = c("fips", "year"))
  x[, `:=`(r_lo = lo(r), r_hi = hi(r), q_lo = lo(q), q_hi = hi(q))]
  x[, `:=`(nf_lo = pmax(0, r_lo - pmin(q_hi, r_hi)), nf_hi = pmax(0, r_hi - q_lo))]
  x[r_lo == r_hi & q_lo == q_hi, nf_lo := r_lo - q_lo]
  x[, nf_mid := (nf_lo + nf_hi) / 2]
  x[, .(fips, year, wpop, nf_lo, nf_mid, nf_hi, shown = r != "Suppressed",
        and_fill5 = fifelse(q == "Suppressed", 5, suppressWarnings(as.numeric(q))))] }
prep <- function(x) { x <- merge(x, base, by = "fips")[wpop > 0]
  x[, `:=`(sy = paste(st, year), uy = paste(urbrur, year))]; x }
stim <- prep(nf(both("wonder_mcd_stim_t436.tsv", "wonder_sr_stim_2018_2024.tsv"),
                both("wonder_mcd_stim_and_fent_t436_x_t404.tsv", "wonder_sr_stim_and_fent_2018_2024.tsv")))
coc <- prep(nf(both("wonder_mcd_cocaine_t405.tsv", "wonder_sr_cocaine_2018_2024.tsv"),
               both("wonder_mcd_cocaine_and_fent_t405_x_t404.tsv", "wonder_sr_cocaine_and_fent_2018_2024.tsv")))
fen <- prep(both("wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv")[, .(fips, year, wpop, nf_lo = lo(deaths), shown = deaths != "Suppressed")])
cat("county-years: stimulants", nrow(stim), "| cocaine", nrow(coc), "| fentanyl", nrow(fen), "| counties", uniqueN(stim$fips), "\n")

# Lead weights --------------------------------------------------------------------------------------------------
NAT <- data.table(year = 2010:2024,   # deaths per 100,000 and shares with fentanyl; approximate NCHS figures
  stim = c(.5, .6, .8, 1, 1.3, 1.8, 2.4, 3.2, 3.9, 5, 7.5, 10, 10.4, 10.5, 8.4),
  stim_fs = c(.02, .02, .02, .02, .04, .08, .15, .25, .33, .42, .52, .58, .6, .6, .58),
  coc = c(1.3, 1.4, 1.4, 1.6, 1.7, 2.1, 3.3, 4.3, 4.5, 4.9, 6, 7.3, 8.2, 8.6, 6.5),
  coc_fs = c(.03, .03, .03, .03, .08, .18, .35, .45, .55, .6, .7, .7, .7, .7, .7),
  fent = c(1, .8, .8, 1, 1.8, 3.1, 6.2, 9, 9.9, 11.4, 17.8, 21.8, 22.7, 22.5, 14))
gcen <- function(v) { ln <- log(v); k <- length(ln); c(ln[2] - ln[1], (ln[3:k] - ln[1:(k - 2)]) / 2, ln[k] - ln[k - 1]) }
lead_w <- function(v, yrs, var = "interstate", prefix = "") { x <- gcen(v) - mean(gcen(v))
  setNames(x[-1] / sum(x^2), sprintf("%s%s_%d", prefix, var, yrs[-1])) }
NF <- NAT[, stim * (1 - stim_fs)]; SF <- NAT[, stim * stim_fs]
W <- list(nf = lead_w(NF, 2010:2024), f = lead_w(SF, 2010:2024), nf19 = lead_w(NF[1:10], 2010:2019))
cat("lead weights (interstate x year), stimulants without fentanyl:\n"); print(round(W$nf, 3))
YR <- 2011:2024; PRE <- 2011:2013; POST <- 2016:2024
delta_w <- function(v, post = POST, pre = PRE, prefix = "") {   # descriptive Delta: post mean - pre mean (2010 = 0)
  w <- setNames(numeric(0), character(0))
  for (y in post) w[sprintf("%s%s_%d", prefix, v, y)] <- 1 / length(post)
  for (y in pre) w[sprintf("%s%s_%d", prefix, v, y)] <- -1 / (length(pre) + 1)
  w }
rw <- function(w, from, to) setNames(w, sub(from, to, names(w), fixed = TRUE))   # same weights, other term names

SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]",
        P = "year[econ_distress, rx_log, ntl, urban, density, lpop]")
CTL <- "D"
FILL <- c(mid = "nf_mid", lo = "nf_lo", hi = "nf_hi")
terms <- function(d) { for (v in c("interstate", "mail_near", "courier")) for (y in YR) d[, (sprintf("%s_%d", v, y)) := get(v) * (year == y)]; d }
stim <- terms(stim); coc <- terms(coc)
TT <- c(sprintf("interstate_%d", YR), sprintf("mail_near_%d", YR), sprintf("courier_%d", YR)); RHS <- paste(TT, collapse = " + ")
M_ <- list(); S_ <- list()
add <- function(m, test, vn) { ct <- coeftable(m)
  M_[[length(M_) + 1]] <<- data.table(test = test, variant = vn, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m)) }
lstat <- function(label, vn, m, w, dir = "+", events = NA_integer_, reg = FALSE) {
  k <- length(w); w <- w[names(w) %in% names(coef(m))]
  if (reg && length(w) < k) stop("a primary statistic lost a term (collinear): ", label)
  b <- sum(w * coef(m)[names(w)]); s <- sqrt(drop(t(w) %*% vcov(m)[names(w), names(w)] %*% w))
  S_[[length(S_) + 1]] <<- data.table(stat = label, variant = vn, primary = reg, b = b, se = s,
    p_one_sided = if (dir == "0") NA_real_ else pnorm(b / s, lower.tail = dir == "-"), p_two_sided = 2 * pnorm(-abs(b / s)),
    predicted = dir, n = nobs(m), events = events, k = k, k_used = length(w)) }
fitd <- function(d, y, ctl) fepois(as.formula(paste(y, "~", RHS, "| fips + sy + uy +", SL[[ctl]])), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)

# G1 and G2: stacked event study -------------------------------------------------------------------------------
st2 <- rbind(copy(stim)[, oc := "stim"], copy(coc)[, oc := "coc"], fill = TRUE)
for (v in TT) { set(st2, j = paste0("s_", v), value = st2[[v]] * (st2$oc == "stim")); set(st2, j = paste0("c_", v), value = st2[[v]] * (st2$oc == "coc")) }
st2[, (TT) := NULL]
RHS2 <- paste(c(paste0("s_", TT), paste0("c_", TT)), collapse = " + ")
fit2 <- function(d, y, ctl) fepois(as.formula(paste0(y, " ~ ", RHS2, " | fips^oc + sy^oc + uy^oc + oc^", SL[[ctl]])), d,
                                   offset = ~log(wpop), cluster = ~st, notes = FALSE)
g12 <- function(m, vn, w, reg) {
  ws <- rw(w, "interstate", "s_interstate"); wc <- rw(w, "interstate", "c_interstate")
  lstat("G1 lead slope, stimulants without fentanyl", vn, m, ws, reg = reg)
  lstat("G2 lead slope, stimulants minus cocaine (both without fentanyl)", vn, m, c(ws, -wc), reg = reg)
  lstat("G2 condition: lead slope, cocaine without fentanyl (two-sided)", vn, m, wc, dir = "0", reg = reg) }
VARS <- list(mid = list(y = "nf_mid", ctl = CTL), lo = list(y = "nf_lo", ctl = CTL), hi = list(y = "nf_hi", ctl = CTL))
if (!FAST) VARS <- c(VARS, list(controls_C = list(y = "nf_mid", ctl = "C"), controls_P = list(y = "nf_mid", ctl = "P")))
for (vn in names(VARS)) { v <- VARS[[vn]]; m <- fit2(st2, v$y, v$ctl); add(m, "stacked", vn); g12(m, vn, W$nf, reg = vn == "mid")
  lstat("Descriptive: Delta, stimulants without fentanyl", vn, m, delta_w("interstate", prefix = "s_"))
  if (vn == "mid") { lstat("Descriptive: Delta, cocaine without fentanyl", vn, m, delta_w("interstate", prefix = "c_"))
    lstat("mail lead slope, stimulants", vn, m, rw(W$nf, "interstate", "s_mail_near"))
    lstat("courier lead slope, stimulants", vn, m, rw(W$nf, "interstate", "s_courier")) } }
if (!FAST) { m <- fit2(st2[year <= 2019], "nf_mid", CTL); add(m, "stacked", "to2019"); g12(m, "to2019", W$nf19, reg = FALSE) }
rm(st2); invisible(gc())

# Check: stimulant deaths with fentanyl -------------------------------------------------------------------------
m <- fitd(stim, "and_fill5", CTL); add(m, "STIM_F (check)", "fill5")
lstat("Check: lead slope, stimulants with fentanyl", "fill5", m, W$f, reg = TRUE)

# Onset hazards -------------------------------------------------------------------------------------------------
# robust: first year with a shown count, >= 2 deaths (lower bound) and a lower-bound rate >= th per 100,000, among
#   counties with pop2013 >= 20,000; covariates add log 2013 population and the 2010-2012 lower-bound rate.
# bands: robust, with population band x year FE in place of log population.
# t1like: section 26's T1 rule in calendar time: lower-bound rate >= th only, no floor, T1's covariates.
# All: onset in 2010-2013 is left-censored and the county dropped; at risk 2014 until onset.
onset <- function(d, th, robust) {
  x <- d[pop2013 >= if (robust) 2e4 else 0, .(fips, year, ok = (!robust | (shown & nf_lo >= 2)) & nf_lo / wpop * 1e5 >= th)]
  on <- x[ok == TRUE, .(onset = min(year)), by = fips]
  bl <- d[year <= 2012, .(base_lo = log1p(mean(nf_lo / wpop * 1e5))), by = fips]
  x <- merge(x, on, by = "fips", all.x = TRUE)[is.na(onset) | onset >= 2014][year >= 2014 & (is.na(onset) | year <= onset)]
  merge(merge(x[, .(fips, year, event = as.integer(!is.na(onset) & year == onset))], bl, by = "fips"), base, by = "fips") }
XS <- "interstate + mail_near + courier + econ_distress + rx_log + ntl + urban + density"
ONS <- list(robust = list(x = paste(XS, "+ lpop + base_lo"), fe = "st + year", robust = TRUE),
            bands = list(x = paste(XS, "+ base_lo"), fe = "st + band^year", robust = TRUE),
            t1like = list(x = XS, fe = "st + year", robust = FALSE))
hz <- function(h, v) feglm(as.formula(paste("event ~", v$x, "|", v$fe)), h, family = binomial(link = "cloglog"), cluster = ~st, notes = FALSE)
OUTC <- list(fentanyl = list(d = fen, th = 10, label = "Onset check: interstate and the fentanyl onset hazard"),
             stimulants = list(d = stim, th = 5, label = "interstate and the stimulant (no fentanyl) onset hazard"))
if (!FAST) OUTC$cocaine <- list(d = coc, th = 5, label = "interstate and the cocaine (no fentanyl) onset hazard")
for (o in names(OUTC)) for (g in names(ONS)) { v <- ONS[[g]]; u <- OUTC[[o]]; h <- onset(u$d, u$th, v$robust)
  cat("onset", o, g, ": risk set", nrow(h), "county-years |", uniqueN(h$fips), "counties |", sum(h$event), "onsets\n")
  m <- hz(h, v); add(m, paste("onset hazard,", o), g)
  lstat(u$label, g, m, c(interstate = 1), events = sum(h$event), reg = o == "fentanyl" && g == "robust") }

# Further checks ------------------------------------------------------------------------------------------------------
if (!FAST) {
  for (g in 0:1) { mk <- if (g == 1) "white_powder" else "black_tar"
    m <- fitd(stim[st %in% hm[white == g, st]], "nf_mid", CTL); add(m, "STIM_NF by heroin-market type", mk)
    lstat("G1 lead slope within heroin-market type", mk, m, W$nf) }
}

M_ <- rbindlist(M_); S_ <- rbindlist(S_)
fwrite(M_, file.path(O, "generalization_models.csv")); fwrite(S_, file.path(O, "generalization_tests.csv"))
cat("\n== Statistics ==\n"); print(S_[, .(stat, variant, primary, b, se, p_one_sided, p_two_sided, events)], digits = 3, nrows = 200)
