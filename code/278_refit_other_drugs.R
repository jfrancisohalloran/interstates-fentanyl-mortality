# Heroin deaths without fentanyl and psychostimulant deaths on the 1947 routes, refitted from the Methods text with a separate data
# assembly and E-step. Checks code/268's row (c) and code/263 run on psychostimulants, and code/274's yearly profile.
# E-step in closed form: for Poisson(mu), E[Y | lo <= Y <= hi] = mu * P(lo-1 <= Y <= hi-1) / P(lo <= Y <= hi).
# Heroin without fentanyl is heroin deaths (T40.1) less those also coded T40.4; when either is suppressed the difference is an interval.
# The fits stop as code/252's do; the yearly profile watches all of its yearly coefficients.
# Prints and writes estimates only, never counts.
# Usage: Rscript code/278_refit_other_drugs.R heroin|stim OUT_CSV
suppressMessages({library(data.table); library(fixest)}); setFixest_nthreads(3)
a <- commandArgs(TRUE); WHAT <- a[1]; OUT <- a[2]; I <- "data/mechanism_inputs"
g <- function(f, y) { z <- fread(f, colClasses = list(character = "deaths"))
  z[, `:=`(year = suppressWarnings(as.integer(year)), pop = suppressWarnings(as.numeric(population)), fips = as.integer(fips))]
  z <- z[year %in% y & !is.na(pop) & pop > 0]; h <- z$deaths == "Suppressed"; n <- suppressWarnings(as.numeric(z$deaths))
  z[, `:=`(lo = fifelse(h, 1, n), hi = fifelse(h, 9, n))][, .(fips, year, pop, lo, hi)] }
two <- function(f1, f2) rbind(g(file.path(I, f1), 2010:2017), g(file.path(I, f2), 2018:2024))
if (WHAT == "stim") { D <- two("wonder_mcd_stim_t436.tsv", "wonder_sr_stim_2018_2024.tsv")
} else { H <- two("wonder_mcd_heroin_t401.tsv", "wonder_sr_heroin_2018_2024.tsv")
  B <- two("wonder_mcd_heroin_and_fent_t401_x_t404.tsv", "wonder_sr_heroin_and_fent_2018_2024.tsv")
  D <- H[B[, .(fips, year, bl = lo, bh = hi)], on = c("fips", "year"), nomatch = NULL]
  D[, `:=`(l2 = pmax(lo - pmin(bh, hi), 0), h2 = pmax(hi - bl, 0))][, `:=`(lo = l2, hi = h2, l2 = NULL, h2 = NULL, bl = NULL, bh = NULL)] }
stopifnot(D[, all(lo <= hi)], !anyNA(D$lo), !anyDuplicated(D, by = c("fips", "year")))
X <- unique(fread(file.path(I, "frame.csv"), select = c("fips", "st", "urbrur", "econ_distress", "rx_log", "courier", "ntl", "urban", "density")))
X[fread(file.path(I, "mail_facilities.csv")), mail := i.mail6_near, on = "fips"]
X[fread("out/plan1947.csv"), plan := i.plan47, on = "fips"]; X[fread("out/county_layer.csv"), mkt := i.hub, on = "fips"]
C <- fread("data/pop1950/cencounts.csv", colClasses = "character")[, .(fips = suppressWarnings(as.integer(fips)), p50 = suppressWarnings(as.numeric(pop1950)))]
C[fips == 12025, fips := 12086L]; X[C[!is.na(fips)], p50 := i.p50, on = "fips"]
early <- function(f, nm) { z <- g(f, 2010:2013)[, .(r = log1p(1e5 * sum(fifelse(lo < hi, 5, lo)) / sum(pop))), by = fips]; X[z, (nm) := i.r, on = "fips"] }
early("data/wonder_ucd_od_county_year.tsv", "e1"); early(file.path(I, "wonder_mcd_heroin_t401.tsv"), "e2"); early(file.path(I, "wonder_mcd_rx_t402_t403.tsv"), "e3")
A <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, t05 = arr_p05, t1 = arr_p1_persist)]
D <- merge(merge(D, X, by = "fips"), A, by = "st")
D[, l50 := log(p50)][, gr := log(mean(pop)) - l50, by = fips]
D <- D[is.finite(l50) & complete.cases(D[, .(plan, mkt, mail, courier, e1, e2, e3, econ_distress, rx_log, ntl, urban, density)])]
cat(WHAT, ": counties", uniqueN(D$fips), " rows", nrow(D), " share with an interval", round(D[, mean(lo < hi)], 3), "\n")
Ey <- function(mu, lo, hi) { num <- ppois(hi - 1, mu) - ppois(lo - 2, mu); den <- ppois(hi, mu) - ppois(lo - 1, mu)
  v <- mu * num / den; bad <- !is.finite(v) | den < 1e-12; v[bad] <- ifelse(mu[bad] < lo[bad], lo[bad], hi[bad]); pmin(pmax(v, lo), hi) }
fit <- function(d, rhs, full, track, tol = 1e-8) { d <- copy(d); d[, y := (lo + hi) / 2]
  sl <- paste0("econ_distress, rx_log, ntl, urban, density", if (full) ", e1, e2, e3, l50, gr" else "")
  f <- as.formula(sprintf("y ~ %s + za + zc | fips + st^year + urbrur^year + year[%s]", rhs, sl)); prev <- 9; k0 <- d$lo < d$hi
  for (i in 1:3000) { m <- fepois(f, d, offset = ~log(pop), cluster = ~st, notes = FALSE, warn = FALSE); mu <- predict(m, newdata = d)
    k <- k0 & !is.na(mu); d[k, y := Ey(mu[k], lo, hi)]; b <- coef(m)[track]; if (max(abs(b - prev)) < tol) break; prev <- b }
  attr(m, "it") <- i; m }
R <- list()
for (ck in c("t05", "t1")) { d <- D[!is.na(get(ck))]; d[, share := pmax(0, pmin(1, year + 1 - get(ck)))]
  d[, `:=`(zp = plan * share, zm = mkt * share, za = mail * share, zc = courier * share)]
  for (full in c(FALSE, TRUE)) { m <- fit(d, if (full) "zp + zm" else "zp", full, "zp")
    R[[length(R) + 1]] <- data.table(outcome = WHAT, clock = ck, controls = if (full) "three pre-fentanyl" else "main", term = "plan x share after", b = coef(m)[["zp"]], se = se(m)[["zp"]], n = nobs(m), it = attr(m, "it"))
    print(R[[length(R)]], digits = 3) } }
if (WHAT == "stim") { d <- D[!is.na(t05)]; d[, share := pmax(0, pmin(1, year + 1 - t05))]; d[, `:=`(zm = mkt * share, za = mail * share, zc = courier * share)]
  m <- fit(d, "i(year, plan, ref = 2010) + zm", TRUE, paste0("year::", 2011:2024, ":plan")); ct <- coeftable(m); i <- grep(":plan$", rownames(ct))
  R[[length(R) + 1]] <- data.table(outcome = WHAT, clock = "calendar", controls = "three pre-fentanyl", term = rownames(ct)[i], b = ct[i, 1], se = ct[i, 2], n = nobs(m), it = attr(m, "it")) }
R <- rbindlist(R); fwrite(R, OUT); print(R, digits = 3)
