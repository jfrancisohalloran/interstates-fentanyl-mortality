# Do the first-appearance estimates of code/250 survive worlds with no interstate effect? A caution passed on by the hub: an
# event study with county effects on WONDER counts can drift from the handling of hidden cells alone, so any event-time step or
# gradient must be compared with the same estimate in simulated zero-effect worlds. Worlds: code/80_validate_table1.R's
# zero-effect scenarios, generated with T1SIM_MODELS=none and T1SIM_KEEP=1: null (take-off a year after the dated arrival),
# null0 (at it), nullm1 (a year before it) and null2 (two years after). Connectivity has no effect in any of them; the dated
# arrival there is the 1%-persist date, so the 0.5% date falls well before take-off, as it may in the data. On each world, by
# the same censored-likelihood EM as code/250: the estimate at the 0.5% date, the same with interstate x year slopes, the
# estimate at the 1% date, and the event study at the 0.5% date (the step: mean of years 0 to 5 less mean of years -4 to -2).
# Reading rule, set before the run: a real estimate survives if it lies above the 95th percentile of its zero-effect estimates
# in every world. Real values: +0.096 (0.5% date), +0.089 (with slopes), step +0.096 (mean after +0.080 less mean before
# -0.015).
# Usage: Rscript code/253_gradient_timing_null.R WORLDS_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); W <- a[1]; OUT <- a[2]; setFixest_nthreads(4)
CT <- "year[econ_distress, rx_log, ntl, urban, density]"
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
em <- function(d, fml, tol = 1e-4, maxit = 40) { d <- copy(d); d[, y := fifelse(supp, 5, dd)]; old <- Inf
  for (it in 1:maxit) { m <- fepois(fml, d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = d); s <- d$supp & !is.na(mu); d[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  m }
F0 <- as.formula(paste("y ~ ip + mp + cp | fips + sy + uy +", CT))
FS <- as.formula(paste("y ~ ip + mp + cp | fips + sy + uy +", CT, "+ year[interstate]"))
FE <- as.formula(paste("y ~ i(ev, interstate, ref = -1) + mp + cp | fips + sy + uy +", CT))
one <- function(dir) {
  I <- dir
  base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
  base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
  rd <- function(file, yrs) { x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))
    x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                   dd = suppressWarnings(as.numeric(deaths)), wpop = as.numeric(population))] }
  w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
  AR <- fread(file.path(I, "arrival_halfyear.csv"))
  mk <- function(acol) { d <- merge(merge(w, base, by = "fips")[wpop > 0], AR[, .(st = st_fips, arrival = get(acol))], by = "st")[!is.na(arrival)]
    d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
    d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, ev = pmin(pmax(year - floor(arrival), -4), 5))]; d }
  d5 <- mk("arr_p05")
  b1 <- coef(em(d5, F0))["ip"]; b2 <- coef(em(d5, FS))["ip"]
  ce <- coef(em(d5, FE)); ce <- ce[grep("interstate", names(ce))]
  ev <- as.integer(sub("ev::(-?\\d+):interstate", "\\1", names(ce)))
  step <- mean(ce[ev >= 0]) - mean(ce[ev <= -2])
  b3 <- coef(em(mk("arr_p1_persist"), F0))["ip"]
  data.table(world = sub("_\\d+$", "", basename(dir)), id = basename(dir), p05_main = b1, p05_slopes = b2, p05_step = step, p1_main = b3) }
dirs <- sort(list.dirs(W, recursive = FALSE))
done <- if (file.exists(OUT)) fread(OUT) else NULL
for (dr in dirs) { if (!is.null(done) && basename(dr) %in% done$id) next
  r <- tryCatch(one(dr), error = function(e) NULL); if (is.null(r)) next
  done <- rbind(done, r); fwrite(done, OUT); cat(basename(dr), round(unlist(r[, 3:6]), 3), "\n") }
real <- c(p05_main = 0.0963, p05_slopes = 0.0894, p05_step = 0.0958, p1_main = 0.0522)
for (v in names(real)) { cat("\n", v, "real", real[v], "\n")
  print(done[, .(n = .N, mean = round(mean(get(v)), 3), sd = round(sd(get(v)), 3), p95 = round(quantile(get(v), .95), 3), max = round(max(get(v)), 3),
                 share_at_or_above = round(mean(get(v) >= real[v]), 3)), by = world]) }
