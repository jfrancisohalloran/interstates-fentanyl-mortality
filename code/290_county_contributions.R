# What each county adds to the error of a national estimate, so that code/291 can let counties on two sides of a state line share errors
# (Supplement, Section S6). The national models cluster their errors by state, which treats counties in different states as independent.
# Each model is fitted by the censored likelihood of code/281, with its data and formulas, until no coefficient moves by more than 1e-8.
# A county's contribution to the error of the first coefficient is the sum, over its years, of the model's scores times the inverse of its
# information matrix. The contributions summed by state and squared, times fixest's small-sample factor, give the model's own variance.
#   1  interstate density at the 1% date, suppressed counts at 5 (code/77's model)
#   2  interstate density at the 1% date                       3  at first appearance
#   4  the 1947 plan at first appearance, main controls        5  with the three pre-fentanyl controls
#   6  the 1947 plan at the 1% date, main controls             7  with the three pre-fentanyl controls
#   8  psychostimulant deaths, as 5                            9  heroin deaths without fentanyl, as 5
# Each output file has one row for a county: its contribution, its mean Pearson residual after arrival and the number of years behind it. They
# hold no counts, but they rest on WONDER's, so they stay with the counts.
# Usage: Rscript code/290_county_contributions.R none MODEL|all OUT_DIR
source("code/281_plan_drug_test_race.R")            # its first argument, "none", matches no mode, so only its data and functions load
setFixest_nthreads(4); PICK <- a[2]; OUT <- a[3]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MODELS <- list(list("interstate density, 1% date, suppressed counts at 5", "fent", "zi", S0, "t1", FALSE), list("interstate density, 1% date", "fent", "zi", S0, "t1", FALSE),
  list("interstate density, first appearance", "fent", "zi", S0, "t05", FALSE), list("1947 plan, first appearance", "fent", "zp", S0, "t05", TRUE),
  list("1947 plan, first appearance, three controls", "fent", "zp + zm", S3, "t05", TRUE), list("1947 plan, 1% date", "fent", "zp", S0, "t1", TRUE),
  list("1947 plan, 1% date, three controls", "fent", "zp + zm", S3, "t1", TRUE), list("psychostimulants, 1947 plan, first appearance, three controls", "stim", "zp + zm", S3, "t05", TRUE),
  list("heroin without fentanyl, 1947 plan, first appearance, three controls", "heroin", "zp + zm", S3, "t05", TRUE))
one <- function(j) { w <- MODELS[[j]]; d <- build(w[[2]], w[[5]], w[[6]]); hid <- d$lo < d$hi; fixed <- j == 1
  if (fixed) d[, y := fifelse(hid, 5, lo)] else d[, y := (lo + hi) / 2]
  f <- as.formula(sprintf("y ~ %s + za + zc | fips + st^year + urbrur^year + year[%s]", w[[3]], w[[4]])); prev <- Inf
  for (i in 1:3000) { m <- fepois(f, d, offset = ~log(pop), cluster = ~st, notes = FALSE, warn = FALSE); b <- coef(m)
    if (fixed || max(abs(b - prev)) < 1e-8) break                       # so the model kept is the one fitted to the counts now in y
    prev <- b; mu <- predict(m, newdata = d); k <- hid & !is.na(mu); d[k, y := Ey(mu[k], lo, hi)] }
  gone <- m$obs_selection$obsRemoved; u <- if (length(gone)) d[gone] else d; s <- as.matrix(m$scores); stopifnot(nrow(s) == nrow(u), nrow(u) == nobs(m))
  u[, `:=`(contribution = drop(s %*% m$cov.iid[, 1]), e = (y - m$fitted.values) / sqrt(m$fitted.values))]
  R <- u[, .(contribution = sum(contribution), residual = mean(e[share > 0]), years = sum(share > 0)), by = .(fips, st)]
  R <- cbind(data.table(model = w[[1]], b = unname(b[1]), se = unname(se(m)[1]), factor = vcov(m)[1, 1] / sum(R[, .(g = sum(contribution)), by = st]$g^2)), R)
  fwrite(R, file.path(OUT, sprintf("model_%d.csv", j)))
  cat(w[[1]], ": b", round(b[1], 5), "SE", round(se(m)[1], 5), "; rounds", i, "; counties", nrow(R), "; small-sample factor", round(R$factor[1], 5), "\n") }
for (j in if (PICK == "all") seq_along(MODELS) else as.integer(PICK)) one(j)
