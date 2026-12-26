# Dates fentanyl's arrival in each state by half-year, from the counts that nflis_halfyear_series.R puts together.
#
# Input, one row per state and half-year: st_fips, state, year, half (1 = January to June, 2 = July to December), fent
#   (reports in NFLIS's "Fentanyl and Fentanyl-related" category) and denom (reports of a fixed list of 50 drugs), by
#   submission date. Half-years with no report in denom are dropped.
# Rules, for each of the 50 states and DC. A half-year is dated at its midpoint: year + 0.25 or year + 0.75.
#   arr_p1_persist (the paper's date): the first half-year with a fentanyl share of at least 1% in it and in the next
#     half-year, a guard against one-off spikes.
#   arr_p05, arr_p1, arr_p2: the first half-year with a share of at least 0.5%, 1% and 2%.
#   arr_hinge: p = (fent + 0.5) / (denom + 1). logit(p) is fitted as flat, then rising linearly from a hinge h, by a
#     quasi-binomial GLM weighted by denom + 1, over the half-years up to the first one with a share of at least 10% (the
#     second half of 2022 at the latest). Each half-year from the first half of 2012 is tried as h, with at least two
#     half-years after it. The date is the h with the smallest deviance. Its interval is every h whose deviance is within
#     3.84 times the dispersion of the best fit, and arr_sd is a quarter of that interval's width.
#   arr_zoorob, after Zoorob et al. 2024 (JAMA Netw Open 7(9):e2431612): changepoint::cpt.mean on the share up to the
#     second half of 2022, at most one change in the mean, with the package's MBIC penalty. The date is the first half-year
#     of the new mean, and a state may have none. Their denominator was all drug reports and their series began in 2008. The
#     scale matters, because cpt.mean takes the variance as known, so the share is in percentages (0 to 100), as theirs
#     was. Without the changepoint package the arr_zoorob columns are empty and every other date is the same.
#   share_2022h2: the share in the second half of 2022.
# Bootstrap intervals for the threshold dates and arr_zoorob. Each of 2,000 draws resamples every half-year's fentanyl count
#   around the observed share, given its denominator: beta-binomial with variance denom * p * (1 - p) * phi (a share of 0
#   stays 0). The rules are applied to each draw. phi is the state's Pearson dispersion around a smooth of its share (an mgcv
#   quasi-binomial GAM fitted by REML) over its half-years with a smoothed share of 0.2% to 5% for the thresholds, and of 5%
#   or more (to 2022) for arr_zoorob; with fewer than 5 half-years in a band, the value pooled over all states is used. In
#   the NFLIS counts the scatter relative to the binomial grows with the count, so one value for all states or for the whole
#   series would misstate it near 1%. The output gives the 2.5% and 97.5% dates (a draw that never reaches a threshold
#   counts as later than the series), the SD of the dates in years, the share of draws in which arr_zoorob finds a change,
#   the half-year in which the smooth reaches 1%, and both values of phi. The seed is 20261029 plus st_fips for each state.
# Writes OUT_DIR/arrival_halfyear.csv (one row per state), OUT_DIR/arrival_halfyear_fits.csv (every hinge tried) and
#   OUT_DIR/arrival_halfyear_draws.csv (each state's 2,000 dates under every rule). It reads no deaths.
# Usage: Rscript code/arrival_halfyear.R HALFYEAR_CSV OUT_DIR
suppressMessages(library(data.table))

mid <- function(year, half) year + ifelse(half == 1, 0.25, 0.75)
lab <- function(year, half) sprintf("%dH%d", year, half)
# TRUE where the next row of d (ordered by time) is the next calendar half-year.
next_adjacent <- function(d) { k <- d$year * 2 + d$half; c(diff(k) == 1, FALSE) }

# Hinge fits for one state's series d (ordered by time, with columns year, half, fent, denom).
hinge_fits <- function(d, first_hinge = 2012, min_after = 2, cap = 0.10, last_year = 2022) {
  d <- copy(d)[order(year, half)]
  d[, `:=`(t = seq_len(.N) - 1L, share = fent / denom, p = (fent + 0.5) / (denom + 1), wt = denom + 1)]
  last <- min(suppressWarnings(d[share >= cap, min(t)]), d[year <= last_year, max(t)])
  win <- d[t <= last]
  cand <- win[year >= first_hinge & t <= last - min_after, t]
  rbindlist(lapply(cand, function(h) {
    m <- suppressWarnings(glm(p ~ pmax(0, t - h), family = quasibinomial, weights = wt, data = win))
    data.table(t = h, year = win[t == h, year], half = win[t == h, half], deviance = deviance(m),
               dispersion = summary(m)$dispersion, slope = unname(coef(m)[2]), n_used = nrow(win))
  }))
}

# Smooth of a state's share in time (mgcv GAM, quasi-binomial, REML), with each half-year's squared count residual
# (inflated for the smooth's degrees of freedom) and binomial variance, for the dispersion.
smooth_share <- function(d, k_max = 15L) {
  tt <- d$year + (d$half - 1) / 2
  g <- mgcv::gam(cbind(fent, denom - fent) ~ s(tt, k = min(k_max, length(unique(tt)) - 1L)), family = quasibinomial,
                 method = "REML", data = data.frame(fent = d$fent, denom = d$denom, tt = tt))
  mu <- unname(fitted(g))
  data.table(year = d$year, mu = mu, r2 = (d$fent - d$denom * mu)^2 * length(mu) / (length(mu) - sum(g$edf)),
             vb = d$denom * mu * (1 - mu))
}

# Pearson dispersion over the half-years of s (one smooth_share table, or several bound) with smoothed share in
# [lo, hi); at least 1; NA if fewer than min_n half-years.
pearson_phi <- function(s, lo, hi, min_n = 1L) {
  b <- s[mu >= lo & mu < hi]
  if (nrow(b) < min_n || sum(b$vb) <= 0) NA_real_ else max(1, sum(b$r2) / sum(b$vb))
}

# Bands of smoothed share for the threshold (p) and zoorob (z) dispersions; zoorob's ends with 2022, like its series.
PHI_BANDS <- list(p = c(0.002, 0.05), z = c(0.05, 1))
pooled_phis <- function(sm) {
  s <- rbindlist(sm); ph <- c(p = pearson_phi(s, PHI_BANDS$p[1], PHI_BANDS$p[2]), z = pearson_phi(s[year <= 2022], PHI_BANDS$z[1], PHI_BANDS$z[2]))
  replace(ph, is.na(ph), 1)
}
# A state's own dispersions where it has at least 5 half-years in the band, else the pooled ones.
state_phis <- function(s, pooled) {
  own <- c(p = pearson_phi(s, PHI_BANDS$p[1], PHI_BANDS$p[2], 5L), z = pearson_phi(s[year <= 2022], PHI_BANDS$z[1], PHI_BANDS$z[2], 5L))
  ifelse(is.na(own), pooled, own)
}

# B x T matrix of bootstrap shares: beta-binomial around the shares p, denominators n, dispersion phi (variance
# n p (1 - p) phi). A share of 0 stays 0.
boot_shares <- function(n, p, phi, B) {
  rho <- pmin(pmax((phi - 1) / pmax(n - 1, 1), 0), 0.999)
  P <- matrix(p, B, length(n), byrow = TRUE)
  for (j in which(rho > 0 & p > 0 & p < 1)) P[, j] <- rbeta(B, p[j] * (1 / rho[j] - 1), (1 - p[j]) * (1 / rho[j] - 1))
  matrix(rbinom(B * length(n), rep(n, each = B), P), B) / rep(n, each = B)
}

# 2.5% and 97.5% of bootstrap dates v and their SD; NA (never reached) counts as later than the series.
boot_summary <- function(v) {
  w <- sort(replace(v, is.na(v), Inf)); q <- if (length(w)) w[ceiling(c(0.025, 0.975) * length(w))] else c(NA, NA)
  q[!is.finite(q)] <- NA_real_
  c(lo = q[1], hi = q[2], sd = if (sum(is.finite(v)) > 1) sd(v[is.finite(v)]) else NA_real_)
}

# phi: dispersions for the threshold draws (p) and the zoorob draws (z).
boot_dates <- function(d, sm, phi, B = 2000L, seed = 20261029L) {
  set.seed(seed + if ("st_fips" %in% names(d)) d$st_fips[1] else 0L)
  S <- boot_shares(d$denom, d$fent / d$denom, phi[["p"]], B)
  at <- function(i) mid(d$year[i], d$half[i])
  first_col <- function(hit) { i <- max.col(hit + 0, ties.method = "first"); i[rowSums(hit) == 0L] <- NA_integer_; at(i) }
  cross <- function(x) first_col(S >= x)
  adj <- matrix(next_adjacent(d), B, nrow(d), byrow = TRUE)
  persist <- function(x) { hit <- S >= x; first_col(hit & cbind(hit[, -1, drop = FALSE], FALSE) & adj) }
  z <- rep(NA_real_, B)
  if (requireNamespace("changepoint", quietly = TRUE)) {
    e <- which(d$year <= 2022)
    Z <- boot_shares(d$denom[e], d$fent[e] / d$denom[e], phi[["z"]], B)
    cp <- changepoint::cpt.mean(100 * Z, method = "AMOC", penalty = "MBIC")
    k <- vapply(cp, function(o) { v <- changepoint::cpts(o); if (length(v) == 1 && v < length(e)) v else NA_real_ }, 0)
    z <- at(e[k + 1])
  }
  dr <- data.table(draw = seq_len(B), arr_p05 = cross(0.005), arr_p1 = cross(0.01), arr_p2 = cross(0.02),
                   arr_p1_persist = persist(0.01), arr_zoorob = z)
  b <- c(p05 = boot_summary(dr$arr_p05), p1 = boot_summary(dr$arr_p1), p2 = boot_summary(dr$arr_p2),
         zoorob = boot_summary(z[!is.na(z)]), p1_persist = boot_summary(dr$arr_p1_persist))
  r <- as.data.table(as.list(b)); setnames(r, paste0("arr_", sub("\\.", "_", names(b))))
  r[, `:=`(zoorob_found = mean(!is.na(z)), arr_p1_smooth = at(which(sm$mu >= 0.01)[1]), boot_phi = phi[["p"]], boot_phi_z = phi[["z"]])]
  list(row = r, draws = dr)
}

# d: one state's series. sm: its smooth; pooled: the dispersions pooled over all states (from d alone if not given).
date_state <- function(d, sm = NULL, pooled = NULL, B = 2000L) {
  d <- copy(d)[denom > 0][order(year, half)]
  if (is.null(sm)) sm <- smooth_share(d)
  if (is.null(pooled)) pooled <- pooled_phis(list(sm))
  phi <- state_phis(sm, pooled)
  d[, share := fent / denom]
  f <- hinge_fits(d)
  best <- f[which.min(deviance)]
  ok <- f[deviance - best$deviance <= 3.84 * best$dispersion]
  first_at <- function(x) { i <- which(d$share >= x)[1]; if (is.na(i)) NA_real_ else mid(d$year[i], d$half[i]) }
  first_persist <- function(x) { ok <- d$share >= x; i <- which(ok & c(ok[-1], FALSE) & next_adjacent(d))[1]
    if (is.na(i)) NA_real_ else mid(d$year[i], d$half[i]) }
  z <- NA_real_; z_lab <- NA_character_
  if (requireNamespace("changepoint", quietly = TRUE)) {
    e <- d[year <= 2022]   # Zoorob et al.'s series ended in 2022
    cp <- changepoint::cpts(changepoint::cpt.mean(100 * e$share, method = "AMOC", penalty = "MBIC"))
    if (length(cp) == 1 && cp < nrow(e)) { z <- mid(e$year[cp + 1], e$half[cp + 1]); z_lab <- lab(e$year[cp + 1], e$half[cp + 1]) }
  }
  s22 <- d[year == 2022 & half == 2, share]
  row <- data.table(
    arr_hinge = mid(best$year, best$half), arr_hinge_label = lab(best$year, best$half),
    arr_lo = min(mid(ok$year, ok$half)), arr_hi = max(mid(ok$year, ok$half)), n_in_interval = nrow(ok),
    arr_sd = (max(mid(ok$year, ok$half)) - min(mid(ok$year, ok$half))) / 4, hinge_slope = best$slope,
    halfyears_used = best$n_used, arr_zoorob = z, arr_zoorob_label = z_lab,
    arr_p05 = first_at(0.005), arr_p1 = first_at(0.01), arr_p2 = first_at(0.02),
    share_2022h2 = if (length(s22)) s22 else NA_real_)
  bd <- boot_dates(d, sm, phi, B)
  row <- cbind(row, bd$row)
  row[, arr_p1_persist := first_persist(0.01)]
  pc <- c("arr_p1_persist", paste0("arr_p1_persist_", c("lo", "hi", "sd"))); setcolorder(row, c(setdiff(names(row), pc), pc))
  for (x in c("p05", "p1", "p2", "p1_persist")) if (is.na(row[[paste0("arr_", x)]])) row[, paste0("arr_", x, c("_lo", "_hi", "_sd")) := NA_real_]
  list(fits = f, row = row, draws = bd$draws)
}

main <- function(a) {
  x <- fread(a[1])
  stopifnot(all(c("st_fips", "state", "year", "half", "fent", "denom") %in% names(x)), x[, all(half %in% 1:2)])
  x <- x[st_fips >= 1 & st_fips <= 56]   # 50 states and DC; drops territories and unknown state (0)
  xs <- lapply(split(x, by = "st_fips"), function(d) copy(d)[denom > 0][order(year, half)])
  sm <- lapply(xs, smooth_share); pooled <- pooled_phis(sm)
  cat(sprintf("pooled dispersion (for states with fewer than 5 half-years in a band): %.2f at smoothed shares %g-%g (threshold draws), %.2f at %g and above (zoorob draws)\n",
              pooled[["p"]], PHI_BANDS$p[1], PHI_BANDS$p[2], pooled[["z"]], PHI_BANDS$z[1]))
  res <- lapply(setNames(names(xs), names(xs)), function(s) date_state(xs[[s]], sm[[s]], pooled))
  out <- rbindlist(lapply(names(res), function(s) cbind(st_fips = as.integer(s), state = x[st_fips == as.integer(s), state[1]], res[[s]]$row)))
  fits <- rbindlist(lapply(names(res), function(s) cbind(st_fips = as.integer(s), res[[s]]$fits)))
  draws <- rbindlist(lapply(names(res), function(s) cbind(st_fips = as.integer(s), state = out[st_fips == as.integer(s), state], res[[s]]$draws)))
  setorder(out, st_fips); setorder(fits, st_fips, t); setorder(draws, st_fips, draw)
  dir.create(a[2], showWarnings = FALSE, recursive = TRUE)
  fwrite(out, file.path(a[2], "arrival_halfyear.csv"), eol = "\n"); fwrite(fits, file.path(a[2], "arrival_halfyear_fits.csv"), eol = "\n")
  fwrite(draws, file.path(a[2], "arrival_halfyear_draws.csv"), eol = "\n")
  cat(nrow(out), "states and DC; changepoint package", if (requireNamespace("changepoint", quietly = TRUE)) "found" else "MISSING: no zoorob dates", "\n")
  print(out[, .N, by = arr_hinge_label][order(arr_hinge_label)])
  print(summary(out[, .(arr_hinge, arr_sd, arr_zoorob, arr_zoorob_sd, arr_p1, arr_p1_sd, share_2022h2)]))
}

if (sys.nframe() == 0L) main(commandArgs(TRUE))
