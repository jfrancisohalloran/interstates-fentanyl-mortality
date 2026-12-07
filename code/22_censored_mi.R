# Suppressed WONDER cells as interval-censored counts (1-9), by multiple imputation.
# Data augmentation: start from suppressed = 5; fit the Poisson FE model; draw each
# suppressed count from Poisson(mu_hat) truncated to [1, 9]; refit; repeat. After a
# burn-in, keep M imputations and combine with Rubin's rules. mu_hat comes from the
# previous fit (an approximation to proper MI that slightly understates between-
# imputation variance). Same fixed effects as 15-19.
# Usage: Rscript 22_censored_mi.R OUT_DIR [M] [BURN]
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); O <- a[1]; M <- if (length(a) > 1) as.integer(a[2]) else 20L
BURN <- if (length(a) > 2) as.integer(a[3]) else 5L
set.seed(20261027)
f <- fread(file.path(O, "frame.csv"))
f <- f[!(arrival == 2018 & year >= 2018)]
FE <- "| fips + sy + uy + year[econ_distress, rx_log]"
specs <- c(
  infrastructure   = "interstate:post + rail_freight:post + courier:post",
  market_access    = "ma180:post",
  ma_hubs          = "ma180:post + courier:post + hub_near:post + mail_near:post",
  ma_plus_infra    = "ma180:post + interstate:post + rail_freight:post + courier:post + hub_near:post + mail_near:post")

rtpois <- function(mu) {           # Poisson truncated to 1..9, by inverse CDF
  lo <- ppois(0, mu); hi <- ppois(9, mu); u <- runif(length(mu), lo, hi)
  y <- qpois(u, mu); pmin(pmax(y, 1), 9) }

run <- function(d, rhs) {
  fml <- as.formula(paste("y ~", rhs, FE))
  d <- copy(d); d[, y := fifelse(supp, 5, deaths)]
  keep <- list()
  for (it in seq_len(BURN + M)) {
    m <- fepois(fml, d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = d)
    s <- d$supp & !is.na(mu)
    d[s, y := rtpois(mu[s])]
    if (it > BURN) keep[[length(keep) + 1]] <- list(b = coef(m), v = vcov(m))
  }
  B <- do.call(rbind, lapply(keep, `[[`, "b"))
  W <- Reduce(`+`, lapply(keep, function(k) diag(k$v))) / length(keep)
  qbar <- colMeans(B); Bv <- apply(B, 2, var)
  Tv <- W + (1 + 1 / length(keep)) * Bv
  data.table(term = names(qbar), b = qbar, se = sqrt(Tv), frac_missing_info = (1 + 1 / length(keep)) * Bv / Tv)
}
res <- rbindlist(lapply(c("synthetic", "all_overdose", "prescription", "heroin"), function(g)
  rbindlist(lapply(names(specs), function(n) {
    cat("fitting", g, n, "\n"); r <- run(f[outcome == g], specs[[n]]); r[, `:=`(outcome = g, model = n)] }))))
res[, p := 2 * pnorm(-abs(b / se))]
fwrite(res, file.path(O, "censored_mi.csv"))
res[, est := sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))]
print(dcast(res, model + term ~ outcome, value.var = "est"), nrows = 100)
