# Section 35's supply-side tests on the Indiana State Police laboratories' drug cases (data/unsup/in_lab.csv and the INlab
# counties of places.csv, from 96_unsup_panels.py): did fentanyl turn up first (I1), or more (I2), in the cases from the
# counties on the interstates? Cases by offense county and submission quarter, 2007Q1-2020Q4, Marion County (its own lab) left
# out; a case counts as fentanyl if fentanyl or an analogue is among its drugs. Indiana's half-year arrival date is 2015.75
# (ds-core v5). I1: each group's pooled fentanyl share of cases over the trailing four quarters; its signal quarter is the
# first at which that share reaches 25% of its maximum in the window (50% as a sensitivity); I1 = signal(rest) -
# signal(connected), in years; p from permutations of the labels across counties, (1 + count) / (1 + N). I1' the same with the
# size-adjusted grouping (interstate density residualised on log population, above the median). I2: Poisson of a
# county-quarter's fentanyl cases on interstate density (SD units) x post (post the share of the quarter after the arrival
# date), with county and quarter fixed effects, quarter-specific slopes on log population and offset log(cases), SEs clustered
# by county; read in both tails, as D1; any interstate as a sensitivity.
# Usage:  Rscript 99_indiana_supply.R real OUT_CSV [N]
#         Rscript 99_indiana_supply.R sim OUT_CSV WORLD LAG REPS SEED [N]   (WORLD null, lead, deep, size; LAG 1, 0, -1)
suppressMessages({library(data.table); library(fixest)}); setFixest_nthreads(1); setDTthreads(1)
a <- commandArgs(TRUE); MODE <- a[1]; D <- Sys.getenv("UNSUP_DIR", "data/unsup")
P <- fread(file.path(D, "places.csv"), colClasses = c(place = "character"))[source == "INlab" & pop > 0]
setorder(P, place); ARR <- P$arrival[1]; k <- nrow(P)
Q <- CJ(y = 2007:2020, q = 1:4)[, .(quarter = paste0(y, "Q", q), t = y + (q - .5) / 4, t0 = y + (q - 1) / 4)]
g <- CJ(place = P$place, quarter = Q$quarter)
g <- merge(g, fread(file.path(D, "in_lab.csv"), colClasses = c(place = "character")), by = c("place", "quarter"), all.x = TRUE)
g[is.na(cases), `:=`(cases = 0L, fent = 0L)]
g <- merge(merge(g, Q, by = "quarter"), P[, .(place, pop, any_interstate, dens_z, density)], by = "place")
setorder(g, place, t); g[, `:=`(post = pmin(pmax((t0 + .25 - ARR) / .25, 0), 1), lpop = log(pop))]
Cs <- matrix(g$cases, k, nrow(Q), byrow = TRUE)
r <- resid(lm(density ~ log(pop), P)); LAB <- list(any = as.numeric(P$any_interstate == 1), adj = as.numeric(r > median(r)))

trail <- function(M) { C <- t(apply(M, 1, cumsum)); R <- C; R[, 5:ncol(C)] <- C[, 5:ncol(C)] - C[, 1:(ncol(C) - 4)]; R[, 1:3] <- NA; R }
signal <- function(Lm, Fs, q) {   # Lm: n x k labels; the first quarter (in years from 2007Q1) the trailing share reaches q of its max
  sh <- trail(Lm %*% Fs) / trail(Lm %*% Cs)
  ok <- sh >= q * apply(sh, 1, max, na.rm = TRUE); ok[is.na(ok)] <- FALSE
  (max.col(ok * 1, ties.method = "first") - 1) / 4 }
lead <- function(Lm, Fs, q) signal(1 - Lm, Fs, q) - signal(Lm, Fs, q)
I1 <- function(l, Fs, q, n) { o <- lead(matrix(l, 1), Fs, q); pm <- lead(t(replicate(n, sample(l))), Fs, q)
  c(value = o, p = (1 + sum(pm >= o - 1e-12)) / (1 + n)) }
I2 <- function(yv, expo = "any_interstate") {   # yv: fentanyl cases in g's order
  h <- data.table(g[, .(place, quarter, lpop, cases)], x = g[[expo]] * g$post, y = yv)[cases > 0]
  m <- tryCatch(fepois(y ~ x | place + quarter + quarter[lpop], h, offset = ~log(cases), cluster = ~place, notes = FALSE),
                error = function(e) NULL)
  if (is.null(m) || !"x" %in% names(coef(m))) return(c(b = NA_real_, se = NA_real_))
  c(b = unname(coef(m)["x"]), se = unname(se(m)["x"])) }
N <- as.integer(if (MODE == "real") (if (length(a) > 2) a[3] else 9999) else (if (length(a) > 6) a[7] else 999))

if (MODE == "real") {
  set.seed(20261052); Fs <- matrix(g$fent, k, nrow(Q), byrow = TRUE); out <- list()
  for (w in names(LAB)) for (q in c(.25, .5)) {
    v <- I1(LAB[[w]], Fs, q, N)
    out[[length(out) + 1]] <- data.table(stat = if (w == "any") "I1" else "I1'", grouping = w, q = q, value = v[["value"]], se = NA, p = v[["p"]]) }
  for (e in c("any_interstate", "dens_z")) { v <- I2(g$fent, e)
    out[[length(out) + 1]] <- data.table(stat = "I2", grouping = e, q = NA, value = v[["b"]], se = v[["se"]], p = pnorm(-v[["b"]] / v[["se"]])) }
  for (w in "any") { l <- matrix(LAB[[w]], 1)   # each group's signal against the arrival date (years)
    for (G in c("connected", "rest")) out[[length(out) + 1]] <- data.table(stat = paste(G, "signal minus arrival (years)"),
      grouping = w, q = .25, value = 2007.125 + signal(if (G == "connected") l else 1 - l, Fs, .25) - ARR, se = NA, p = NA) }
  out <- rbindlist(out); fwrite(out, a[2]); print(out, digits = 3)
} else {
  WORLD <- a[3]; LAG <- as.numeric(a[4]); REPS <- as.integer(a[5]); set.seed(as.integer(a[6]))
  zp <- as.numeric(scale(log(P$pop))); tt <- matrix(g$t, k, nrow(Q), byrow = TRUE)
  res <- rbindlist(lapply(seq_len(REPS), function(rep) {
    d <- LAG + rnorm(k, 0, 1.2) - (WORLD == "lead") * .5 * P$dens_z - (WORLD == "size") * .5 * zp
    pl <- .05 * exp(rnorm(k, 0, .5) + (WORLD == "deep") * .12 * P$dens_z)
    s <- .0015 * exp(rnorm(k, 0, .5)) + pl * plogis((tt - ARR - d) / .8)
    Fs <- matrix(rbinom(length(Cs), Cs, pmin(s * rgamma(length(Cs), 5, 5), 1)), k)
    f <- as.vector(t(Fs))   # back to g's order (place, quarter)
    v1 <- I1(LAB$any, Fs, .25, N); v2 <- I1(LAB$adj, Fs, .25, N); b1 <- I2(f); b2 <- I2(f, "dens_z")
    data.table(world = WORLD, lag = LAG, rep = rep, I1 = v1[["value"]], p_I1 = v1[["p"]], I1adj = v2[["value"]], p_I1adj = v2[["p"]],
               I2_b = b1[["b"]], I2_se = b1[["se"]], I2d_b = b2[["b"]], I2d_se = b2[["se"]]) }))
  fwrite(res, a[2]) }
