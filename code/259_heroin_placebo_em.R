# Table 1's heroin placebo under the censored likelihood, the last national row still fitted at a fixed fill. Outcome: heroin
# deaths without fentanyl, T40.1 less T40.1 AND T40.4, as in code/77. A suppressed cell lies in [1, 9]; the difference's bounds
# are [max(0, lo - min(and_hi, hi)), max(0, hi - and_lo)], as in 77 (section 21's rules). The EM treats each count as lying in
# its own interval [lo, hi]: the E-step replaces it by E[Y | lo <= Y <= hi; mu] under the Poisson mean, the M-step is code/77's
# model; cells with lo = hi are known. Same model as code/252, started at the midpoint. The AND files were pulled again on
# 2026-12-05 (the 2026-10-30 copies are on the PC); on them code/77 reproduces -0.0211 (SE 0.0315) exactly. Under the
# 1%-persist date and the 0.5% date.
# Usage: Rscript code/259_heroin_placebo_em.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; OUT <- a[2]; setFixest_nthreads(4)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_heroin_t401.tsv", 2010:2017), rd("wonder_sr_heroin_2018_2024.tsv", 2018:2024))
q <- rbind(rd("wonder_mcd_heroin_and_fent_t401_x_t404.tsv", 2010:2017), rd("wonder_sr_heroin_and_fent_2018_2024.tsv", 2018:2024))
f <- merge(f, q[, .(fips, year, q_supp = supp, q = deaths)], by = c("fips", "year"))
f[, `:=`(r_lo = fifelse(supp, 1, deaths), r_hi = fifelse(supp, 9, deaths), q_lo = fifelse(q_supp, 1, q), q_hi = fifelse(q_supp, 9, q))]
f[, `:=`(lo = pmax(0, r_lo - pmin(q_hi, r_hi)), hi = pmax(0, r_hi - q_lo))]
f <- merge(f, base, by = "fips")[wpop > 0]
cat("cells", nrow(f), "; interval-censored", f[, sum(lo < hi)], "; widest interval", f[, max(hi - lo)], "\n")
AR <- fread(file.path(I, "arrival_halfyear.csv"))
CT <- "year[econ_distress, rx_log, ntl, urban, density]"
etrunc <- function(mu, lo, hi) {   # E[Y | lo <= Y <= hi] for Poisson(mu), row by row over the widest interval
  K <- max(hi - lo); kk <- outer(lo, 0:K, `+`); ok <- kk <= hi
  lp <- kk * log(pmax(mu, 1e-10)) - lgamma(kk + 1); lp[!ok] <- -Inf
  lp <- lp - apply(lp, 1, max); p <- exp(lp); rowSums(p * kk) / rowSums(p) }
em <- function(d, rhs, tol = 1e-5, maxit = 80) { d <- copy(d); d[, y := (lo + hi) / 2]; old <- Inf
  fml <- as.formula(paste("y ~", rhs, "| fips + sy + uy +", CT)); s <- d$lo < d$hi
  for (it in 1:maxit) { m <- fepois(fml, d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = d); ss <- s & !is.na(mu); v <- etrunc(mu[ss], d$lo[ss], d$hi[ss]); d[ss, y := v]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  cat("  converged in", it, "iterations\n"); m }
rows <- list()
for (ac in c("arr_p1_persist", "arr_p05")) {
  d <- merge(f, AR[, .(st = st_fips, arrival = get(ac))], by = "st")[!is.na(arrival)]
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
  m <- em(d, "ip + mp + cp")
  rows[[length(rows) + 1]] <- data.table(clock = ac, row = "heroin deaths without fentanyl, censored likelihood", b = coef(m)["ip"], se = se(m)["ip"], n = nobs(m))
}
R <- rbindlist(rows)[, z := b / se]; fwrite(R, OUT); print(R, digits = 3)
