# Table 1's interval-censored imputation row under the final specification (77_table1.R; section 32a). As in
# 22_censored_mi.R: start from suppressed = 5, fit, draw each suppressed count from Poisson(mu_hat) truncated to
# [1, 9], refit, repeat; after BURN rounds keep M fits and combine with Rubin's rules (mu_hat from the previous fit,
# an approximation to proper MI that slightly understates between-imputation variance).
# Options (the default run is unchanged):
#   MI_SPEC=steps imputes under 132's step model (any interstate x post and the nearer half of counties with none x post, against
#   the farther half; needs county_volume.csv), MI_SPEC=binned under a binned exposure (any interstate x post, plus the middle and
#   top tercile of interstate density among counties with one, x post); MI_CELLS=FILE writes, by state and year, the number of
#   hidden cells and their mean imputed count over the kept rounds (no county is written).
# The simulations of 221 showed the combined standard error about
#   two-fifths too small, because each round imputes from the fitted values with no draw of the parameters. MI_DRAW redraws the
#   parameters before each round's imputation:
#   MI_DRAW=beta    the slopes from a normal with the fit's state-clustered covariance, and the fixed effects refitted given them;
#   MI_DRAW=pboot   every parameter by a parametric bootstrap: Poisson counts drawn from the fit for all cells, and the model refitted;
#   MI_DRAW=pbootw  as pboot, with an exponential weight for each state in the refit, so the draw also varies across states.
#   The estimate kept from each round is still the fit to the completed data, combined by Rubin's rules.
# MI_TOTALS=FILE ties each round's draws to
#   WONDER's state totals: FILE has st, year, lo, hi, the bounds on the state's deaths that year (lo = hi where the total is published,
#   1 and 9 where the state total is itself suppressed). The hidden cells of a state and year are then drawn jointly from their
#   truncated Poissons conditional on summing to the state total less the visible counts, by forward filtering and backward sampling.
#   Hidden cells of counties outside the frame share the same remainder and are drawn with it, at the frame's hidden-cell rate in
#   that state and year. A state-year with no row in FILE, or whose remainder the cells cannot reach, is drawn as before and counted.
# Writes OUT_CSV. Usage: Rscript 84_table1_mi.R IN_DIR OUT_CSV [M] [BURN]. TABLE1_TO=2020 ends the panel in 2020.
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; M <- if (length(a) > 2) as.integer(a[3]) else 20L; BURN <- if (length(a) > 3) as.integer(a[4]) else 5L
set.seed(20261042)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"   # half-year arrival dates (arr_p1_persist)
arr_read <- function(I, keep_state = FALSE) {
  a <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, state, arrival = arr_share1)]
  if (HY) { hf <- Sys.getenv("ARRIVAL_FILE", file.path(I, "arrival_halfyear.csv"))   # ARRIVAL_FILE: another clock, as in 77
    if (!nzchar(Sys.getenv("ARRIVAL_FILE"))) stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
    h <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist, sd = arr_p1_persist_sd)]
    if (nzchar(Sys.getenv("ARRIVAL_DROP_SD"))) h <- h[sd <= 1]   # sensitivity: drop the six states with SD above a year
    a <- merge(a[, .(st, state)], h[, .(st, arrival)], by = "st") }
  if (keep_state) a else a[, .(st, arrival)] }
arr <- arr_read(I)
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:as.integer(Sys.getenv("TABLE1_TO", "2024"))))
f <- merge(merge(f, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, y = fifelse(supp, 5, deaths))]
FE <- "fips + sy + uy + year[econ_distress, rx_log, ntl, urban, density]"
fml <- y ~ ip + mp + cp | fips + sy + uy + year[econ_distress, rx_log, ntl, urban, density]
SPEC <- Sys.getenv("MI_SPEC", "main")
if (SPEC == "steps") {
  cv <- fread(file.path(I, "county_volume.csv"))[, .(fips, present, near)]
  f <- merge(f, cv, by = "fips")
  nh <- unique(f[, .(fips, present, near)])[, nearhalf := as.numeric(present == 0 & near > median(near[present == 0], na.rm = TRUE))]
  f <- merge(f, nh[, .(fips, nearhalf)], by = "fips")
  f[, `:=`(onn = present * post, nrh = nearhalf * post)]
  fml <- y ~ onn + nrh + mp + cp | fips + sy + uy + year[econ_distress, rx_log, ntl, urban, density]
} else if (SPEC == "binned") {
  imin <- min(base$interstate); cut <- quantile(base$interstate[base$interstate > imin + 1e-9], c(1, 2) / 3)
  f[, `:=`(a1p = (interstate > imin + 1e-9) * post, t2p = (interstate > cut[1]) * post, t3p = (interstate > cut[2]) * post)]
  fml <- y ~ a1p + t2p + t3p + mp + cp | fips + sy + uy + year[econ_distress, rx_log, ntl, urban, density]
} else stopifnot(SPEC == "main")
CELLS <- Sys.getenv("MI_CELLS"); acc <- if (nzchar(CELLS)) numeric(nrow(f)) else NULL
TOT <- Sys.getenv("MI_TOTALS")
if (nzchar(TOT)) {
  rall <- function(file, yrs) { x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character", population = "character"))
    x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed", deaths = suppressWarnings(as.numeric(deaths)),
                                   wpop = suppressWarnings(as.numeric(population)))] }
  RA <- rbind(rall("wonder_mcd_synth_t404.tsv", 2010:2017), rall("wonder_sr_synth_2018_2024.tsv", 2018:as.integer(Sys.getenv("TABLE1_TO", "2024"))))
  RA[, st := fips %/% 1000L]
  RA[, inframe := paste(fips, year) %in% f[, paste(fips, year)]]
  VIS <- RA[supp == FALSE, .(vis = sum(deaths, na.rm = TRUE)), by = .(st, year)]
  NUI <- RA[supp == TRUE & inframe == FALSE, .(st, year, wpop)]          # hidden cells outside the frame
  TT <- merge(fread(TOT)[, .(st = as.integer(st), year = as.integer(year), lo = as.numeric(lo), hi = as.numeric(hi))], VIS, by = c("st", "year"), all.x = TRUE)
  TT[is.na(vis), vis := 0][, `:=`(rlo = lo - vis, rhi = hi - vis)]       # what the hidden cells must sum to
  setkey(TT, st, year); f[, rowid := .I]
  cat("state totals:", nrow(TT), "state-years; hidden cells outside the frame:", nrow(NUI), "\n")
}
ffbs <- function(mu, lo, hi) {   # y_i in 1..9 with weights mu_i^k / k!, conditional on lo <= sum(y) <= hi; NULL if out of reach
  n <- length(mu); lo <- max(lo, n); hi <- min(hi, 9 * n); if (lo > hi) return(NULL)
  LG <- matrix(lgamma(2:10), n, 9, byrow = TRUE); lmu <- log(pmax(mu, 1e-12))
  pm <- function(lt) { lp <- outer(lmu + lt, 1:9) - LG; exp(lp - apply(lp, 1, max)) }
  # Given an exact sum, the draw is the same if every mu is multiplied by one constant, so the mus are first scaled until their
  # expected sum is the target. That changes nothing in the conditional draw and keeps the filter away from numerical zero.
  lt <- 0
  if (lo == hi && lo > n && lo < 9 * n) { ey <- function(l) { P <- pm(l); sum(drop(P %*% 1:9) / rowSums(P)) - lo }
    lt <- tryCatch(uniroot(ey, c(-40, 40), tol = 1e-6)$root, error = function(e) 0) }
  P <- pm(lt)
  Fm <- matrix(0, n + 1, hi + 1); Fm[1, 1] <- 1
  for (i in seq_len(n)) { v <- numeric(hi + 1)
    for (k in 1:9) if (k <= hi) v[(k + 1):(hi + 1)] <- v[(k + 1):(hi + 1)] + P[i, k] * Fm[i, 1:(hi + 1 - k)]
    Fm[i + 1, ] <- v / sum(v) }
  w <- Fm[n + 1, (lo:hi) + 1]; if (!any(w > 0)) return(NULL)
  S <- if (lo == hi) lo else sample(lo:hi, 1, prob = w); y <- integer(n)
  for (i in n:1) { k <- 1:min(9, S); w <- P[i, k] * Fm[i, S - k + 1]; if (!any(w > 0)) return(NULL)
    y[i] <- if (length(k) == 1) k else sample(k, 1, prob = w); S <- S - y[i] }
  y }
NFREE <- 0L; NTIED <- 0L
cdraw <- function(mu, s) {   # the draws for rows s of f, tied to the state totals where they are known
  y <- rtpois(mu[s]); d <- f[s, .(rowid, st, year, wpop)][, mu := mu[s]][, y := y]
  out <- d[, {
    s0 <- .BY$st; y0 <- .BY$year; tt <- TT[.(s0, y0), nomatch = NULL]   # not st[1], year[1]: inside TT those names are its own columns
    r <- if (nrow(tt) == 1 && is.finite(tt$rlo)) {
      nu <- NUI[st == .BY$st & year == .BY$year, wpop]; rate <- sum(mu) / sum(wpop)
      mm <- c(mu, if (length(nu)) fifelse(is.na(nu) | nu <= 0, 2, nu * rate) else numeric(0))
      ffbs(mm, tt$rlo, tt$rhi) } else NULL
    if (is.null(r)) { NFREE <<- NFREE + 1L; .(rowid = rowid, y = y) } else { NTIED <<- NTIED + 1L; .(rowid = rowid, y = as.numeric(r[seq_len(.N)])) }
  }, by = .(st, year)]
  out[match(d$rowid, out$rowid), y] }
rtpois <- function(mu) { lo <- ppois(0, mu); hi <- ppois(9, mu); pmin(pmax(qpois(runif(length(mu), lo, hi), mu), 1), 9) }
DRAW <- Sys.getenv("MI_DRAW"); stopifnot(DRAW %in% c("", "beta", "pboot", "pbootw"))
redraw <- function(m, mu) {   # fitted values under a fresh draw of the parameters; a cell the redrawn fit cannot predict keeps mu
  tm <- names(coef(m))
  m2 <- tryCatch({
    if (DRAW == "beta") {
      bs <- coef(m) + drop(t(chol(vcov(m))) %*% rnorm(length(tm)))
      f[, off2 := log(wpop) + drop(as.matrix(f[, tm, with = FALSE]) %*% bs)]
      fepois(as.formula(paste("y ~ 1 |", FE)), f, offset = ~off2, notes = FALSE)
    } else {
      f[, yr := fifelse(is.na(mu), y, as.numeric(rpois(.N, fifelse(is.na(mu), 0, mu))))]
      if (DRAW == "pbootw") { w <- unique(f[, .(st)])[, w := rexp(.N)]; f[w, on = "st", wt := i.w] } else f[, wt := 1]
      fepois(as.formula(paste("yr ~", paste(tm, collapse = " + "), "|", FE)), f, offset = ~log(wpop), weights = ~wt, notes = FALSE)
    } }, error = function(e) { cat("redraw failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(m2)) return(mu)
  mu2 <- predict(m2, newdata = f); fifelse(is.na(mu2), mu, mu2) }
keep <- list()
for (it in seq_len(BURN + M)) {
  m <- fepois(fml, f, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  mu <- predict(m, newdata = f); if (nzchar(DRAW)) mu <- redraw(m, mu); s <- f$supp & !is.na(mu)
  if (nzchar(TOT)) { yy <- cdraw(mu, s); f[s, y := yy] } else f[s, y := rtpois(mu[s])]
  if (!is.null(acc) && it > BURN) acc <- acc + f$y
  if (it > BURN) keep[[length(keep) + 1]] <- list(b = coef(m), v = vcov(m))
  cat("round", it, round(coef(m), 4), "\n") }
B <- do.call(rbind, lapply(keep, `[[`, "b")); W <- Reduce(`+`, lapply(keep, function(k) diag(k$v))) / length(keep)
qbar <- colMeans(B); Bv <- apply(B, 2, var); Tv <- W + (1 + 1 / length(keep)) * Bv
out <- data.table(variant = "imputation", term = names(qbar), b = qbar, se = sqrt(Tv), p = 2 * pnorm(-abs(qbar / sqrt(Tv))),
                  frac_missing_info = (1 + 1 / length(keep)) * Bv / Tv, n = nobs(m), imputations = length(keep))
if (SPEC != "main") out[, spec := SPEC]
if (nzchar(DRAW)) out[, draw := DRAW]
if (nzchar(TOT)) { out[, `:=`(totals = "state", tied_share = NTIED / (NTIED + NFREE))]; cat("state-years tied to their total per round:", NTIED / (BURN + M), "; drawn freely:", NFREE / (BURN + M), "\n") }
if (!is.null(acc)) fwrite(f[, .(st, year, supp, imp = acc / M)][supp == TRUE, .(hidden_cells = .N, mean_imputed = mean(imp)), by = .(st, year)][order(st, year)], CELLS)
fwrite(out, a[2]); print(out, digits = 3)
