# Table 1's row "Year slopes on prior overdose, heroin and prescription-opioid deaths" under the censored likelihood, with all
# three prior rates as in code/106: the county's log death rate in 2010-2013 from WONDER's underlying-cause overdose file and
# its heroin (T40.1) and prescription-opioid (T40.2-T40.3) files, suppressed years at 5. Under the 1%-persist date and the 0.5%
# date. Same EM and stopping rule as code/252.
# Usage: Rscript code/255_table1_prior_deaths_em.R IN_DIR UCD_TSV OUT_CSV      (the heroin and prescription files sit in IN_DIR)
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; OUT <- a[3]; setFixest_nthreads(4)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
rd <- function(file, yrs) {
  x <- fread(file, colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd(file.path(I, "wonder_mcd_synth_t404.tsv"), 2010:2017), rd(file.path(I, "wonder_sr_synth_2018_2024.tsv"), 2018:2024))
prior <- function(file, nm) rd(file, 2010:2013)[, dd := fifelse(supp, 5, dd)][, .(v = log(1 + sum(dd, na.rm = TRUE) / sum(wpop, na.rm = TRUE) * 1e5)), by = fips][, setnames(.SD, "v", nm)]
P <- Reduce(function(x, y) merge(x, y, by = "fips"), list(prior(a[2], "p_od"), prior(file.path(I, "wonder_mcd_heroin_t401.tsv"), "p_her"),
                                                          prior(file.path(I, "wonder_mcd_rx_t402_t403.tsv"), "p_rx")))
AR <- fread(file.path(I, "arrival_halfyear.csv"))
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
em <- function(d, ct, tol = 1e-8, maxit = 3000) { d <- copy(d); d[, y := fifelse(supp, 5, dd)]; old <- Inf
  fml <- as.formula(paste("y ~ ip + mp + cp | fips + sy + uy +", ct))
  for (it in 1:maxit) { m <- fepois(fml, d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = d); s <- d$supp & !is.na(mu); d[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  m }
rows <- list()
for (ac in c("arr_p1_persist", "arr_p05")) {
  d <- merge(merge(merge(w, base, by = "fips")[wpop > 0], AR[, .(st = st_fips, arrival = get(ac))], by = "st"), P, by = "fips")
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
  for (v in list(c("main, same counties", "year[econ_distress, rx_log, ntl, urban, density]"),
                 c("year slopes on prior overdose, heroin and prescription-opioid deaths", "year[econ_distress, rx_log, ntl, urban, density, p_od, p_her, p_rx]"))) {
    m <- em(d, v[2]); rows[[length(rows) + 1]] <- data.table(clock = ac, row = v[1], b = coef(m)["ip"], se = se(m)["ip"], n = nobs(m)) } }
R <- rbindlist(rows)[, z := b / se]; fwrite(R, OUT); print(R, digits = 3)
