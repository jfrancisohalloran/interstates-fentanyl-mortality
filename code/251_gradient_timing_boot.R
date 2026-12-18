# State-cluster bootstrap for 250's estimates, since the EM model's standard errors understate uncertainty (a state-cluster
# bootstrap's SD is about 1.6 times the model SE). For one arrival definition: the main specification and the one with
# interstate x year slopes. Resamples states with replacement, warm-started from the full-data EM fill.
# Usage: Rscript code/251_gradient_timing_boot.R IN_DIR ARRIVAL_COLUMN REPS OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; AC <- a[2]; B <- as.integer(a[3]); OUT <- a[4]; setFixest_nthreads(4)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
AR <- fread(file.path(I, "arrival_halfyear.csv"))
d <- merge(merge(w, base, by = "fips")[wpop > 0], AR[, .(st = st_fips, arrival = get(AC))], by = "st")[!is.na(arrival)]
d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
CT <- "year[econ_distress, rx_log, ntl, urban, density]"
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
em <- function(d, fml, y0, tol = 1e-4, maxit = 25) { d <- copy(d); d[, y := y0]; old <- Inf
  for (it in 1:maxit) { m <- fepois(fml, d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = d); s <- d$supp & !is.na(mu); d[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  list(b = coef(m)["ip"], y = d$y) }
F0 <- as.formula(paste("y ~ ip + mp + cp | fips + sy + uy +", CT))
FS <- as.formula(paste("y ~ ip + mp + cp | fips + sy + uy +", CT, "+ year[interstate]"))
full <- em(d, F0, d[, fifelse(supp, 5, dd)], tol = 1e-5, maxit = 60); d[, y0 := full$y]
fulls <- em(d, FS, d$y0, tol = 1e-5, maxit = 60)
cat(AC, "full data: main", round(full$b, 4), "; with slopes", round(fulls$b, 4), "\n")
set.seed(20261204); S <- sort(unique(d$st)); bb <- matrix(NA_real_, B, 2)
for (b in seq_len(B)) {
  pick <- sample(S, length(S), replace = TRUE)
  db <- rbindlist(lapply(seq_along(pick), function(j) d[st == pick[j]][, `:=`(st = j, fips = fips * 100L + j, sy = paste(j, year))]))
  bb[b, 1] <- tryCatch(em(db, F0, db$y0, maxit = 15)$b, error = function(e) NA)
  bb[b, 2] <- tryCatch(em(db, FS, db$y0, maxit = 25)$b, error = function(e) NA)
  if (b %% 10 == 0) cat("rep", b, "\n") }
fwrite(data.table(arrival = AC, rep = seq_len(B), ip_main = bb[, 1], ip_slopes = bb[, 2], full_main = full$b, full_slopes = fulls$b), OUT)
for (j in 1:2) cat(AC, c("main", "with slopes")[j], ": bootstrap SD", round(sd(bb[, j], na.rm = TRUE), 4), "; 2.5 and 97.5%",
                   round(quantile(bb[, j], c(.025, .975), na.rm = TRUE), 4), "; reps", sum(!is.na(bb[, j])), "\n")
