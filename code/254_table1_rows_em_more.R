# More of Table 1's national rows under the censored likelihood, for the rows code/252 left out and whose inputs could be
# assembled locally: ports of entry: the border-supply measure x post beside the interstate term (83's E2 "ports"; the
# suburbanization slopes need a population-growth file that was not located, so that half of the row is not refitted); year
# slopes on prior overdose deaths: the county's log overdose death rate in 2010-2013 from WONDER's underlying-cause file, as in
# 106, with suppressed years at 5 (the heroin and prescription-opioid files were not located, so those two slopes are left
# out); dating error in arrival: the estimate over K sets of dates drawn as arrival + SD x t(4), independently by state, as in
# 88, combined by Rubin's rules with the model's standard errors. Under the 1%-persist date and the 0.5% date. Same EM and
# stopping rule as code/252.
# Usage: Rscript code/254_table1_rows_em_more.R IN_DIR UCD_TSV OUT_CSV [K=20]
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; UCD <- a[2]; OUT <- a[3]; K <- if (length(a) > 3) as.integer(a[4]) else 20L; setFixest_nthreads(4)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density, f1_border_flow)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
rd <- function(file, yrs) {
  x <- fread(file, colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd(file.path(I, "wonder_mcd_synth_t404.tsv"), 2010:2017), rd(file.path(I, "wonder_sr_synth_2018_2024.tsv"), 2018:2024))
pod <- rd(UCD, 2010:2013)[, dd := fifelse(supp, 5, dd)][, .(p_od = log(1 + sum(dd, na.rm = TRUE) / sum(wpop, na.rm = TRUE) * 1e5)), by = fips]
AR <- fread(file.path(I, "arrival_halfyear.csv"))
mk <- function(arr) {
  d <- merge(merge(merge(w, base, by = "fips")[wpop > 0], arr, by = "st"), pod, by = "fips", all.x = TRUE)
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, bp = f1_border_flow * post)]; d }
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
em <- function(d, rhs, ct, tol = 1e-8, maxit = 3000) { d <- copy(d); d[, y := fifelse(supp, 5, dd)]; old <- Inf
  fml <- as.formula(paste("y ~", rhs, "| fips + sy + uy +", ct))
  for (it in 1:maxit) { m <- fepois(fml, d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = d); s <- d$supp & !is.na(mu); d[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  m }
CT <- "year[econ_distress, rx_log, ntl, urban, density]"
CTP <- "year[econ_distress, rx_log, ntl, urban, density, p_od]"
rows <- list()
add <- function(clock, row, b, se, n) rows[[length(rows) + 1]] <<- data.table(clock = clock, row = row, b = b, se = se, n = n)
set.seed(20261204)
for (ac in c("arr_p1_persist", "arr_p05")) {
  sdc <- if (ac == "arr_p05") "arr_p05_sd" else "arr_p1_persist_sd"
  arr <- AR[, .(st = st_fips, arrival = get(ac), sd = fcoalesce(get(sdc), 0))][!is.na(arrival)]
  d <- mk(arr[, .(st, arrival)])
  m <- em(d, "ip + bp + mp + cp", CT); add(ac, "with ports of entry", coef(m)["ip"], se(m)["ip"], nobs(m))
  dp <- d[!is.na(p_od)]
  m <- em(dp, "ip + mp + cp", CT); add(ac, "main, counties with a prior overdose rate", coef(m)["ip"], se(m)["ip"], nobs(m))
  m <- em(dp, "ip + mp + cp", CTP); add(ac, "year slopes on prior overdose deaths", coef(m)["ip"], se(m)["ip"], nobs(m))
  bs <- numeric(K); vs <- numeric(K)
  for (j in seq_len(K)) { dj <- mk(arr[, .(st, arrival = arrival + sd * rt(.N, 4))]); m <- em(dj, "ip + mp + cp", CT)
    bs[j] <- coef(m)["ip"]; vs[j] <- se(m)["ip"]^2 }
  add(ac, sprintf("dating error in arrival (%d sets of drawn dates)", K), mean(bs), sqrt(mean(vs) + (1 + 1 / K) * var(bs)), nrow(d))
}
R <- rbindlist(rows)[, z := b / se]; fwrite(R, OUT); print(R, digits = 3)
