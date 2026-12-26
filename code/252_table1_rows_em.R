# Table 1's national robustness rows under the censored likelihood: rows estimated with suppressed counts set to 5 do not test
# the imputed main estimate, because the same change of specification can move the two in opposite directions. This refits, by
# an EM for interval-censored Poisson counts, the rows the inputs support, under the paper's arrival date (the first half-year
# at 1% of reports that persists) and under the date of first appearance (0.5% of reports), which code/250 showed is where the
# gradient opens.
# Rows: main; with the placebo road; without the four contiguous states with the least certain dates; panel ending 2020 and 2019;
#   any interstate (binary); interstate km per resident; weighted by 2013 population; and the imputation model without the exposure
#   (the E-step is fitted without the interstate term, then the full model is fitted once on the completed counts), which shows
#   how much of the estimate the imputation model itself supplies.
# Not refitted here, because their inputs are on the cluster: year slopes on prior deaths, ports of entry and suburbanization, the
#   social and neighbour lags, dating error, distress measured in 2008-2012, and the heroin placebo outcome.
# Standard errors are the model's; the state-cluster bootstrap (code/251) runs about 1.6 times larger.
# Each fit stops when its first coefficient moves by less than 1e-8 from one round to the next. A looser limit, such as 1e-5, can stop a fit where
# that coefficient turns, before the others have settled. code/250 watches every coefficient.
# Usage: Rscript code/252_table1_rows_em.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; OUT <- a[2]; setFixest_nthreads(4)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
roads <- fread(file.path(I, "county_roads.csv"))
base <- merge(base, roads[, .(fips, highway, interstate_km)], by = "fips")
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
AR <- fread(file.path(I, "arrival_halfyear.csv"))
mk <- function(acol) {
  d <- merge(merge(w, base, by = "fips")[wpop > 0], AR[, .(st = st_fips, arrival = get(acol), sd = arr_p1_persist_sd)], by = "st")
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  imin <- min(d$interstate)
  d[, p13 := wpop[year == 2013][1], by = fips]
  d[, kmpc := log1p(1000 * interstate_km / p13)]; d[, kmpc := (kmpc - mean(kmpc, na.rm = TRUE)) / sd(kmpc, na.rm = TRUE)]
  d[, `:=`(ip = interstate * post, hp = highway * post, mp = mail_near * post, cp = courier * post,
           aip = as.numeric(interstate > imin + 1e-9) * post, kpp = kmpc * post)]
  d }
CT <- "year[econ_distress, rx_log, ntl, urban, density]"
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
em <- function(d, rhs, wts = NULL, final = NULL, tol = 1e-8, maxit = 3000) {
  d <- copy(d); d[, y := fifelse(supp, 5, dd)]; old <- Inf
  fml <- as.formula(paste("y ~", rhs, "| fips + sy + uy +", CT))
  ft <- function(f) if (is.null(wts)) fepois(f, d, offset = ~log(wpop), cluster = ~st, notes = FALSE) else
    fepois(f, d, offset = ~log(wpop), cluster = ~st, weights = wts, notes = FALSE)
  for (it in 1:maxit) { m <- ft(fml); mu <- predict(m, newdata = d); s <- d$supp & !is.na(mu); d[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  if (!is.null(final)) m <- ft(as.formula(paste("y ~", final, "| fips + sy + uy +", CT)))
  m }
rows <- list()
add <- function(clock, row, m, terms) { ct <- coeftable(m)
  rows[[length(rows) + 1]] <<- data.table(clock = clock, row = row, term = terms, b = ct[terms, 1], se = ct[terms, 2], n = nobs(m)) }
for (ac in c("arr_p1_persist", "arr_p05")) {
  d <- mk(ac)
  add(ac, "main", em(d, "ip + mp + cp"), "ip")
  add(ac, "with the placebo road", em(d, "ip + hp + mp + cp"), c("ip", "hp"))
  add(ac, "without the four states with the least certain dates", em(d[sd <= 1], "ip + mp + cp"), "ip")
  add(ac, "panel ending 2020", em(d[year <= 2020], "ip + mp + cp"), "ip")
  add(ac, "panel ending 2019", em(d[year <= 2019], "ip + mp + cp"), "ip")
  add(ac, "any interstate (binary)", em(d, "aip + mp + cp"), "aip")
  add(ac, "interstate km per resident (SD)", em(d[!is.na(kpp)], "kpp + mp + cp"), "kpp")
  add(ac, "weighted by 2013 population", em(d[!is.na(p13)], "ip + mp + cp", wts = ~p13), "ip")
  add(ac, "imputation model without the exposure", em(d, "mp + cp", final = "ip + mp + cp"), "ip")
}
R <- rbindlist(rows)[, z := b / se]
fwrite(R, OUT); options(width = 200); print(R, digits = 3, nrows = 100)
