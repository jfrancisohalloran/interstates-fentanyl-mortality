# Two checks on the national estimates, by the censored likelihood of code/278 (a suppressed count is an interval, filled by its expectation).
#  1. Did fentanyl deaths rise more on the 1947 routes than deaths from the other drugs did? Deaths from two drugs in one county share
#     shocks, so the difference between two estimates cannot take their separate errors. The whole model is refitted for each drug with every
#     state left out in turn, and the difference's error comes from how it moves (the jackknife over states).
#  2. Do the national estimates hold with racial composition held constant? Year slopes on the 2010 shares of Black and of Hispanic residents
#     (code/280) join the model.
# The fits stop as code/252's do. NCH and CHUNK split the states of the first check over several runs: NCH=10 CHUNK=0 leaves out every tenth state
# from the first, and each run also writes the full fit.
# Prints and writes estimates only, never counts.
# Usage:
#   Rscript code/281_plan_drug_test_race.R states fent|stim|heroin OUT_CSV     one drug, full fit and every state left out
#   Rscript code/281_plan_drug_test_race.R difference FENT_CSV STIM_CSV HEROIN_CSV OUT_CSV
#   Rscript code/281_plan_drug_test_race.R race RACE_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)}); setFixest_nthreads(3)
a <- commandArgs(TRUE); MODE <- a[1]; I <- "data/mechanism_inputs"

if (MODE == "difference") {
  z <- lapply(a[2:4], fread); names(z) <- c("fent", "stim", "heroin"); G <- nrow(z$fent) - 1
  stopifnot(all(sapply(z, function(x) identical(x$left_out, z$fent$left_out))))
  jack <- function(b) { v <- b[-1]; sqrt((G - 1) / G * sum((v - mean(v))^2)) }   # row 1 is the full fit
  one <- function(lab, b) data.table(estimate = lab, b = b[1], se = jack(b), z = b[1] / jack(b), low = b[1] - 1.96 * jack(b), high = b[1] + 1.96 * jack(b),
    smallest_left_out = min(b[-1]), largest_left_out = max(b[-1]), states = G)
  R <- rbind(one("fentanyl", z$fent$b), one("psychostimulants", z$stim$b), one("heroin without fentanyl", z$heroin$b),
    one("fentanyl minus psychostimulants", z$fent$b - z$stim$b), one("fentanyl minus heroin without fentanyl", z$fent$b - z$heroin$b))
  R[, `:=`(pct = 100 * (exp(b) - 1), pct_low = 100 * (exp(low) - 1), pct_high = 100 * (exp(high) - 1))]; fwrite(R, a[5]); print(R, digits = 3); quit(save = "no") }

g <- function(f, y) { z <- fread(f, colClasses = list(character = "deaths"))
  z[, `:=`(year = suppressWarnings(as.integer(year)), pop = suppressWarnings(as.numeric(population)), fips = as.integer(fips))]
  z <- z[year %in% y & !is.na(pop) & pop > 0]; h <- z$deaths == "Suppressed"; n <- suppressWarnings(as.numeric(z$deaths))
  z[, `:=`(lo = fifelse(h, 1, n), hi = fifelse(h, 9, n))][, .(fips, year, pop, lo, hi)] }
two <- function(f1, f2) rbind(g(file.path(I, f1), 2010:2017), g(file.path(I, f2), 2018:2024))
deaths <- function(what) {
  if (what == "fent") return(two("wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv"))
  if (what == "stim") return(two("wonder_mcd_stim_t436.tsv", "wonder_sr_stim_2018_2024.tsv"))
  H <- two("wonder_mcd_heroin_t401.tsv", "wonder_sr_heroin_2018_2024.tsv"); B <- two("wonder_mcd_heroin_and_fent_t401_x_t404.tsv", "wonder_sr_heroin_and_fent_2018_2024.tsv")
  D <- H[B[, .(fips, year, bl = lo, bh = hi)], on = c("fips", "year"), nomatch = NULL]
  D[, `:=`(l2 = pmax(lo - pmin(bh, hi), 0), h2 = pmax(hi - bl, 0))][, `:=`(lo = l2, hi = h2, l2 = NULL, h2 = NULL, bl = NULL, bh = NULL)]; D[] }
X <- unique(fread(file.path(I, "frame.csv"), select = c("fips", "st", "urbrur", "econ_distress", "rx_log", "interstate", "courier", "ntl", "urban", "density")))
X[fread(file.path(I, "mail_facilities.csv")), mail := i.mail6_near, on = "fips"]
X[fread("out/plan1947.csv"), plan := i.plan47, on = "fips"]; X[fread("out/county_layer.csv"), mkt := i.hub, on = "fips"]
C <- fread("data/pop1950/cencounts.csv", colClasses = "character")[, .(fips = suppressWarnings(as.integer(fips)), p50 = suppressWarnings(as.numeric(pop1950)))]
C[fips == 12025, fips := 12086L]; X[C[!is.na(fips)], p50 := i.p50, on = "fips"]
early <- function(f, nm) { z <- g(f, 2010:2013)[, .(r = log1p(1e5 * sum(fifelse(lo < hi, 5, lo)) / sum(pop))), by = fips]; X[z, (nm) := i.r, on = "fips"] }
early("data/wonder_ucd_od_county_year.tsv", "e1"); early(file.path(I, "wonder_mcd_heroin_t401.tsv"), "e2"); early(file.path(I, "wonder_mcd_rx_t402_t403.tsv"), "e3")
A <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, t05 = arr_p05, t1 = arr_p1_persist)]
S0 <- "econ_distress, rx_log, ntl, urban, density"; S3 <- paste0(S0, ", e1, e2, e3, l50, gr")
build <- function(what, clock, three) { D <- merge(merge(deaths(what), X, by = "fips"), A, by = "st"); D <- D[!is.na(get(clock))]
  if (three) { D[, l50 := log(p50)][, gr := log(mean(pop)) - l50, by = fips]; D <- D[is.finite(l50) & complete.cases(D[, .(plan, mkt, e1, e2, e3)])] }
  D <- D[complete.cases(D[, .(mail, courier, econ_distress, rx_log, ntl, urban, density)])]
  D[, share := pmax(0, pmin(1, year + 1 - get(clock)))][, `:=`(zi = interstate * share, zp = plan * share, zm = mkt * share, za = mail * share, zc = courier * share)]; D }
Ey <- function(mu, lo, hi) { num <- ppois(hi - 1, mu) - ppois(lo - 2, mu); den <- ppois(hi, mu) - ppois(lo - 1, mu)
  v <- mu * num / den; bad <- !is.finite(v) | den < 1e-12; v[bad] <- ifelse(mu[bad] < lo[bad], lo[bad], hi[bad]); pmin(pmax(v, lo), hi) }
fit <- function(d, rhs, sl, tol, start = NULL) { d <- copy(d); if (is.null(start)) d[, y := (lo + hi) / 2] else d[, y := start]
  f <- as.formula(sprintf("y ~ %s + za + zc | fips + st^year + urbrur^year + year[%s]", rhs, sl)); prev <- 9; k0 <- d$lo < d$hi
  for (i in 1:3000) { m <- fepois(f, d, offset = ~log(pop), cluster = ~st, notes = FALSE, warn = FALSE); mu <- predict(m, newdata = d)
    k <- k0 & !is.na(mu); d[k, y := Ey(mu[k], lo, hi)]; b <- coef(m)[1]; if (abs(b - prev) < tol) break; prev <- b }
  list(b = unname(b), se = unname(se(m)[1]), it = i, n = nobs(m), y = d$y, counties = uniqueN(d$fips)) }

if (MODE == "states") { d <- build(a[2], "t05", TRUE); F0 <- fit(d, "zp + zm", S3, 1e-8); d[, y0 := F0$y]
  R <- list(data.table(left_out = 0L, b = F0$b, se = F0$se, it = F0$it)); print(R[[1]])
  for (s in sort(unique(d$st))[(seq_len(uniqueN(d$st)) - 1) %% as.integer(Sys.getenv("NCH", "1")) == as.integer(Sys.getenv("CHUNK", "0"))]) { e <- d[st != s]; m <- fit(e, "zp + zm", S3, 1e-8, start = e$y0); R[[length(R) + 1]] <- data.table(left_out = s, b = m$b, se = m$se, it = m$it); fwrite(rbindlist(R), a[3]) }
  R <- rbindlist(R); cat(a[2], ": full", round(R$b[1], 4), "; states left out", nrow(R) - 1, "; range", round(range(R$b[-1]), 4), "\n") }

if (MODE == "race") { Q <- fread(a[2]); X[Q, `:=`(black = i.black, hispanic = i.hispanic), on = "fips"]; R <- list()
  for (w in list(list("interstates, 1% date, main controls", "zi", S0, "t1", FALSE), list("plan, first appearance, main controls", "zp", S0, "t05", TRUE),
                 list("plan, first appearance, three controls", "zp + zm", S3, "t05", TRUE), list("plan, 1% date, three controls", "zp + zm", S3, "t1", TRUE))) {
    d <- build("fent", w[[4]], w[[5]])[!is.na(black)]
    for (v in list(list("without race", ""), list("Black share", ", black"), list("Black and Hispanic shares", ", black, hispanic"))) {
      m <- fit(d, w[[2]], paste0(w[[3]], v[[2]]), 1e-8)
      R[[length(R) + 1]] <- data.table(model = w[[1]], race = v[[1]], b = m$b, se = m$se, pct = 100 * (exp(m$b) - 1), counties = m$counties, n = m$n, it = m$it); print(R[[length(R)]], digits = 3) } }
  u <- unique(X[!is.na(black) & !is.na(plan), .(fips, st, interstate, plan, black, hispanic)]); dm <- function(x) x - ave(x, u$st)
  cat("within-state correlations: interstates and Black share", round(cor(dm(u$interstate), dm(u$black)), 2), "; Hispanic", round(cor(dm(u$interstate), dm(u$hispanic)), 2),
      "; plan and Black share", round(cor(dm(u$plan), dm(u$black)), 2), "; Hispanic", round(cor(dm(u$plan), dm(u$hispanic)), 2), "\n")
  fwrite(rbindlist(R), a[3]) }
