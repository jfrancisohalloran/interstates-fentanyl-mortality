# Section 49a: the press-release buys are the visible part of a much larger trade. This reruns 159's main pooled test with each
# buy weighted by how rarely its county's police-recorded selling reaches a federal release, so that each county counts by its
# recorded selling, not by how many of its cases DOJ publicized; and it gives every contrast a wild cluster bootstrap p-value
# and 95% interval that respect how few counties sit off the network. Weights: NIBRS (150's agency-year counts, 151's sample:
# agencies serving a population, in one county or a primary one, reporting all 12 months). A county's rate is its selling
# incidents over the residents its reporting agencies cover, pooled over the file's years; times its residents (WONDER's
# 2010-20 mean, as 159's lpop), that is its recorded selling at full coverage. Main measure: selling incidents with no
# marijuana among the suspected drugs (sell_all - sell_MJ), since the buys are fentanyl, heroin, methamphetamine and cocaine. A
# buy's weight is its county's recorded selling over the county's buys in the sample, scaled to mean 1. Counties with no
# reporting agency, or none of this selling recorded, drop out; "unweighted, counties with NIBRS selling" shows what dropping
# them does alone. Variants: weights trimmed at the 95th percentile; counties whose reporting agencies cover at least half
# their residents; all drug selling; residents instead of NIBRS (each county counts by its population); placed by the sale's
# own town; methamphetamine alone. Bootstrap: wild cluster, restricted (the null imposed), Rademacher draws by county, 9,999 of
# them; the interval inverts the test. Done in closed form (the algebra of Roodman et al. 2019), so each draw is exact without
# refitting; the point estimates are checked against fixest.
# Reads as holding if the remoteness gradient's interval stays above zero and the edge step stays at or below zero under the weights. If the
#   weighted gradient's interval takes in zero, part of the unweighted gradient came from which counties' deals get publicized.
# Also prints each group's federal buys per recorded sale, relative to other interstate counties: whether the visible part is the same share
#   everywhere.
# Usage:  Rscript code/189_doj_price_weighted.R PANEL_CSV FRAME_CSV OUT_CSV NIBRS_AGENCY_YEAR_CSV COUNTY_LAYER_CSV
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
src <- readLines(file.path(dirname(self), "159_doj_price_test.R"))
eval(parse(text = src[seq_len(grep("^specs <- ", src) - 1)]))   # 159's buys: d, with lp, lq, grp, lpop, urban, st, year, loc_source
NIB <- a[4]; LAY <- a[5]; NB <- 9999

## NIBRS: each county's recorded selling at full coverage
A <- fread(NIB)[!is.na(fips) & multi %in% 0:1 & months_i %in% 12 & population > 0]
A[, nonmj := sell_all - sell_MJ]
stopifnot(all(A$nonmj >= 0))
cat("NIBRS years", paste(range(A$year), collapse = "-"), "|", nrow(A), "agency-years\n")
cy <- A[, .(cov = sum(population), nonmj = sum(nonmj), all = sum(sell_all)), by = .(fips = sprintf("%05d", fips), year)]
pop <- unique(FR[, .(fips = sprintf("%05d", fips), year, wpop)], by = c("fips", "year"))[, .(pop = mean(wpop)), by = fips]
cy <- merge(cy, pop, by = "fips")
NR <- cy[, .(r_nonmj = sum(nonmj) / sum(cov), r_all = sum(all) / sum(cov), covshare = sum(cov) / sum(pop), years = .N, pop = pop[1]), by = fips]
NR[, `:=`(s_nonmj = r_nonmj * pop, s_all = r_all * pop)]
cat("Counties with a reporting agency:", nrow(NR), "| with selling other than marijuana recorded:", NR[s_nonmj > 0, .N], "\n")

## The samples, as 159's "+ size and urban" spec uses them
FP <- "lp ~ lq + grp + lpop + urban | du + st + year"; FM <- "lp ~ lq + grp + lpop + urban | st + year"
ok <- function(x) x[is.finite(lp) & is.finite(lq) & is.finite(lpop) & !is.na(urban) & !is.na(grp) & !is.na(st) & !is.na(year)]
P0 <- ok(d[drugset %in% c("fentanyl powder", "fentanyl pills", "heroin", "methamphetamine", "cocaine")])[, du := paste(drug, unit == "pill")]
M0 <- ok(d[drugset == "methamphetamine"])
S0 <- P0[loc_source == "sale"]

wt <- function(x, kind, trim = FALSE, mincov = 0) {
  x <- copy(x)[, nb := .N, by = fips]
  if (kind %in% c("none", "covered")) {
    if (kind == "covered") x <- x[fips %in% NR[s_nonmj > 0, fips]]
    return(x[, w := 1][])
  }
  i <- match(x$fips, NR$fips)
  lv <- if (kind == "residents") exp(x$lpop) else NR[[kind]][i]
  if (mincov > 0) lv[is.na(i) | NR$covshare[i] < mincov] <- NA
  x[, w := lv / nb]
  x <- x[!is.na(w) & w > 0]
  if (trim) x[, w := pmin(w, quantile(w, 0.95))]
  x[, w := w / mean(w)][]
}

CON <- list("edge step: near minus other interstate" = c(grpnear = 1), "gradient: far minus near" = c(grpfar = 1, grpnear = -1),
            "far minus other interstate" = c(grpfar = 1), "hub minus other interstate" = c(grphub = 1))

wcr <- function(X, y, w, cl, cv, V) {   # restricted wild cluster bootstrap of c'b (weighted least squares, CRVE by cl), in closed form
  Ainv <- solve(crossprod(X, w * X)); A <- Ainv %*% t(w * X)            # k x n: b = A y
  bh <- drop(A %*% y); uh <- y - drop(X %*% bh)
  av <- drop(Ainv %*% cv); ca <- sum(cv * av); Xa <- drop(X %*% av); q <- w * Xa   # q_i = (c'A)_i, the score weight of c'b
  est <- sum(cv * bh); s0 <- rowsum(q * uh, cl)[, 1]; se0 <- sqrt(sum(s0^2)); s1 <- rowsum(q * Xa, cl)[, 1]
  HM <- -rowsum(q * X, cl) %*% A; ix <- cbind(cl, seq_along(y)); HM[ix] <- HM[ix] + q   # G x n: cluster scores of the residual maker
  K0 <- t(rowsum(t(HM) * uh, cl)); K1 <- t(rowsum(t(HM) * Xa, cl))
  n0 <- drop(crossprod(s0, V)); n1 <- drop(crossprod(s1, V)); Q0 <- K0 %*% V; Q1 <- K1 %*% V
  a00 <- colSums(Q0^2); a01 <- colSums(Q0 * Q1); a11 <- colSums(Q1^2)
  tstar <- function(th) { dl <- (est - th) / ca   # the null c'b = th imposed: restricted residuals uh + dl * Xa
    (n0 + dl * n1) / sqrt(a00 + 2 * dl * a01 + dl^2 * a11) }
  list(b = bh, est = est, se0 = se0, tstar = tstar, p = function(th) mean(abs(tstar(th)) >= abs((est - th) / se0)))
}

boot <- function(x, f, seed) {   # fixest's fit, then the bootstrap for each contrast
  m <- feols(as.formula(f), x, weights = ~w, cluster = ~fips)
  if (nobs(m) != nrow(x)) { cat("  fixest left out", nrow(x) - nobs(m), "buys\n"); x <- x[obs(m)] }
  p <- strsplit(f, "\\|")[[1]]
  fd <- as.formula(paste(p[1], "+", paste(sprintf("factor(%s)", trimws(strsplit(p[2], "\\+")[[1]])), collapse = " + ")))
  X <- model.matrix(fd, x); y <- x$lp; w <- x$w
  stopifnot(nrow(X) == nrow(x))
  qx <- qr(X * sqrt(w)); X <- X[, sort(qx$pivot[seq_len(qx$rank)]), drop = FALSE]
  cl <- as.integer(factor(x$fips)); G <- max(cl); n <- length(y)
  set.seed(seed); V <- matrix(sample(c(-1, 1), G * NB, replace = TRUE), G, NB)
  off <- x$group %in% c("near", "far")
  kish <- function(v) sum(v)^2 / sum(v^2)
  rows <- list()
  for (k in names(CON)) {
    cvec <- CON[[k]]; if (!all(names(cvec) %in% colnames(X))) next
    cv <- setNames(numeric(ncol(X)), colnames(X)); cv[names(cvec)] <- cvec
    r <- wcr(X, y, w, cl, cv, V)
    stopifnot(max(abs(r$b[names(coef(m))] - coef(m))) < 1e-6)
    edge <- function(lo, hi) tryCatch(uniroot(function(th) r$p(th) - 0.05, sort(c(lo, hi)))$root, error = function(e) NA_real_)
    lo <- edge(r$est - 30 * r$se0, r$est); hi <- edge(r$est, r$est + 30 * r$se0)
    nm <- names(cvec); se <- sqrt(drop(t(cvec) %*% vcov(m)[nm, nm, drop = FALSE] %*% cvec))
    rows[[k]] <- data.table(contrast = k, est = r$est, se, z = r$est / se, se_ratio = se / r$se0, p_boot = r$p(0), lo, hi, buys = n,
                            counties = G, off_network = sum(off), neff = kish(w), neff_off = kish(w[off]), wshare_off = sum(w[off]) / sum(w))
  }
  rbindlist(rows)
}

RUNS <- list(
  list("unweighted (159)", P0, "none", FP), list("unweighted, counties with NIBRS selling", P0, "covered", FP),
  list("NIBRS selling other than marijuana", P0, "s_nonmj", FP),
  list("NIBRS, weights trimmed at the 95th percentile", P0, "s_nonmj", FP, trim = TRUE),
  list("NIBRS, counties at least half covered", P0, "s_nonmj", FP, mincov = 0.5),
  list("NIBRS selling, all drugs", P0, "s_all", FP), list("residents", P0, "residents", FP),
  list("sale town only, unweighted", S0, "none", FP), list("sale town only, NIBRS", S0, "s_nonmj", FP),
  list("methamphetamine, unweighted", M0, "none", FM), list("methamphetamine, NIBRS", M0, "s_nonmj", FM))
R <- rbindlist(lapply(seq_along(RUNS), function(j) {
  r <- RUNS[[j]]
  x <- wt(r[[2]], r[[3]], trim = isTRUE(r$trim), mincov = if (is.null(r$mincov)) 0 else r$mincov)
  if (r[[3]] != "none") cat(sprintf("%-46s %4d of %4d buys kept; weights: median %.2f, 95th %.2f, max %.1f\n", r[[1]], nrow(x), nrow(r[[2]]),
                                    median(x$w), quantile(x$w, 0.95), max(x$w)))
  cbind(variant = r[[1]], boot(x, r[[4]], 20261106 + j))
}))
R[, `:=`(pct = 100 * (exp(est) - 1), lo_pct = 100 * (exp(lo) - 1), hi_pct = 100 * (exp(hi) - 1))]
fwrite(R, a[3])
options(width = 230)
print(R[, .(variant, contrast, cell = sprintf("%+.0f%% [%+.0f, %+.0f]", pct, lo_pct, hi_pct), z = round(z, 1), p_boot = round(p_boot, 4),
            buys, counties, off = off_network, neff = round(neff), neff_off = round(neff_off), wshare_off = round(wshare_off, 3),
            se_ratio = round(se_ratio, 3))], row.names = FALSE)
cat("Percent differences in price per unit at the same quantity; 95% intervals from the wild cluster bootstrap (by county, 9,999 draws);",
    "z is fixest's clustered z; neff is the Kish effective number of buys.\n\n")

## The visible part: federal buys per recorded sale, by group (counties with NIBRS selling recorded)
L <- fread(LAY)
L <- L[, .(fips = sprintf("%05d", fips), group = c("hub", "conn", "near", "far")[max.col(cbind(hub, conn, near, far), ties.method = "first")])]
vb <- merge(merge(L, NR[s_nonmj > 0, .(fips, s_nonmj)], by = "fips"), P0[, .N, by = fips], by = "fips", all.x = TRUE)[, N := fcoalesce(N, 0L)]
VG <- vb[, .(counties = .N, with_buys = sum(N > 0), buys = sum(N), recorded_selling = sum(s_nonmj)), by = group][, rate := buys / recorded_selling]
VG[, relative_to_conn := round(rate / rate[group == "conn"], 2)]
print(VG[order(match(group, c("hub", "conn", "near", "far")))][, rate := NULL][], row.names = FALSE)
cat("Federal buys per recorded sale of drugs other than marijuana, relative to other interstate counties; counties with such selling recorded.\n")
top <- wt(P0, "s_nonmj")[, .(buys = .N, weight_share = sum(w) / nrow(wt(P0, "s_nonmj"))), by = .(fips, group)][order(-weight_share)][1:8]
cat("\nCounties carrying the most weight (main NIBRS run):\n"); print(top[, weight_share := round(weight_share, 3)][], row.names = FALSE)
