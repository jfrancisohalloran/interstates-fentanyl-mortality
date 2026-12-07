# The plan and reading rule below were committed before this script was run and before any price was compared across county
# groups; 245 printed counts only.
#
# The claim being checked (Results 4.3 and Table A1): buys in federal press releases, 2010 on, mostly methamphetamine, do not show a
# price step just off the interstate network (near minus other interstate counties, -15%, z -1.6, code/159 "+ size and urban",
# pooled) and show prices rising with remoteness (far minus near, +56%, z 3.6). STRIDE adds measured purity and DEA's own places, for
# heroin, crack, powder cocaine and methamphetamine, before fentanyl.
#
# Design, as in 159: unit one purchase; groups hub, conn (reference), near, far from out/county_layer.csv; controls log quantity,
# the county's log population and urban share; standard errors clustered by county.
#   Outcome A, main: log price per pure gram, purchases with measured purity; log pure grams as the quantity.
#   Outcome B: log price per gram as bought, all purchases; log grams as the quantity (the press releases' outcome).
#   Fixed effects: drug x year and state (main); drug x year and state x year (second).
#   Windows: 2000-2007 (main) and 1981-2007.
#   Further spec: retail-sized purchases only, 28.35 g or less as bought.
#   Drug sets: the four pooled (main); crack, powder cocaine and methamphetamine separately; heroin only where near and far each hold
#   at least 100 purchases in the window (245's counts say they do not, so heroin is reported pooled only).
# Contrasts: edge = near minus conn; gradient = far minus near; far minus conn; hub minus conn.
#
# READING RULE, fixed before the run, on the main spec (outcome A, pooled, 2000-2007, drug x year and state effects): R1,
#   prices rise with remoteness: supported if far minus near is above zero with its 95% interval above zero; contradicted if
#   the estimate is at or below zero and the interval's upper end is below +0.445, the press releases' gradient; otherwise not
#   decisive. R2, no price step at the edge: contradicted if near minus conn is above zero with its 95% interval above zero;
#   consistent otherwise. The other specs are reported as robustness, not scored. A result that holds in A but reverses sign in
#   B, or in 1981-2007, is reported as such. Caveats to report: DEA purchases are law-enforcement buys whose sizes the buyers
#   choose, often larger than retail; they cluster in DEA office cities; the interstate network and the named markets are
#   measured at the end of the period, not year by year; the period predates fentanyl; STRIDE is not a representative sample of
#   drugs sold.
# Usage:  Rscript code/246_stride_price_test.R PANEL_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
setFixest_notes(FALSE)
a <- commandArgs(TRUE)
d <- fread(a[1], colClasses = list(character = "fips"))
d[, `:=`(grp = relevel(factor(group), ref = "conn"), dy = paste(dr_authors, year), sy = paste(state, year), st = state)]
d[, `:=`(lp_pure = log(tcost / pure_g), lq_pure = log(pure_g), lp_bought = log(tcost / amount), lq_bought = log(amount))]
specs <- list(
  "A pure gram, drug x year + state" = list(y = "lp_pure", q = "lq_pure", fe = "dy + st", meas = TRUE, retail = FALSE),
  "A pure gram, drug x year + state x year" = list(y = "lp_pure", q = "lq_pure", fe = "dy + sy", meas = TRUE, retail = FALSE),
  "A pure gram, retail-sized" = list(y = "lp_pure", q = "lq_pure", fe = "dy + st", meas = TRUE, retail = TRUE),
  "B gram as bought, drug x year + state" = list(y = "lp_bought", q = "lq_bought", fe = "dy + st", meas = FALSE, retail = FALSE),
  "B gram as bought, retail-sized" = list(y = "lp_bought", q = "lq_bought", fe = "dy + st", meas = FALSE, retail = TRUE))
rows <- list()
for (win in list(c(2000, 2007), c(1981, 2007))) for (ds in c("all four", "crack", "powder cocaine", "methamphetamine")) for (sp in names(specs)) {
  s <- specs[[sp]]
  x <- d[year >= win[1] & year <= win[2] & !is.na(lpop) & !is.na(urban)]
  if (ds != "all four") x <- x[dr_authors == ds]
  if (s$meas) x <- x[measured == TRUE & pure_g > 0]
  if (s$retail) x <- x[amount <= 28.35]
  if (nrow(x) < 30 || uniqueN(x$group) < 4) next
  f <- as.formula(sprintf("%s ~ %s + grp + lpop + urban | %s", s$y, s$q, s$fe))
  m <- tryCatch(feols(f, x, cluster = ~fips), error = function(e) NULL)
  if (is.null(m)) next
  b <- coef(m); V <- vcov(m)
  for (k in list(list("edge: near minus other interstate", c(grpnear = 1)), list("gradient: far minus near", c(grpfar = 1, grpnear = -1)),
                 list("far minus other interstate", c(grpfar = 1)), list("hub minus other interstate", c(grphub = 1)))) {
    v <- k[[2]][names(k[[2]]) %in% names(b)]; if (length(v) < length(k[[2]])) next
    e <- sum(v * b[names(v)]); se <- sqrt(drop(t(v) %*% V[names(v), names(v), drop = FALSE] %*% v))
    rows[[length(rows) + 1]] <- data.table(window = paste(win, collapse = "-"), drug = ds, spec = sp, contrast = k[[1]], est = e, se = se,
                                           purchases = nobs(m), counties = uniqueN(x$fips), near = sum(x$group == "near"), far = sum(x$group == "far"))
  }
}
R <- rbindlist(rows)[, `:=`(z = est / se, lo = est - 1.96 * se, hi = est + 1.96 * se, pct = 100 * (exp(est) - 1))]
fwrite(R, a[2])
options(width = 250)
print(R[, .(window, drug, spec, contrast, cell = sprintf("%+.3f (%.3f) %+.1f%% z %.1f", est, se, pct, z), purchases, near, far)], row.names = FALSE)
main <- R[window == "2000-2007" & drug == "all four" & spec == "A pure gram, drug x year + state"]
g <- main[contrast == "gradient: far minus near"]; e <- main[contrast == "edge: near minus other interstate"]
cat("\nREADING RULE, main spec\n")
cat(sprintf("R1 gradient %+.3f [%+.3f, %+.3f]: %s\n", g$est, g$lo, g$hi,
            if (g$lo > 0) "supported" else if (g$est <= 0 && g$hi < 0.445) "contradicted" else "not decisive"))
cat(sprintf("R2 edge %+.3f [%+.3f, %+.3f]: %s\n", e$est, e$lo, e$hi, if (e$lo > 0) "contradicted (a step at the edge)" else "consistent"))
