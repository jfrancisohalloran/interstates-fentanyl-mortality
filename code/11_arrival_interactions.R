# (1) Event study in time relative to each state's fentanyl arrival, and
# (2) corridor x "deaths of despair" interactions.
# Same fixed effects as 08_panel.R: county, state x year, urban-rural x year, and
# year-specific slopes on economic distress and prescribing. SEs clustered by state.
# States whose arrival is censored (not at 1 report per 100k by 2017) keep only their
# pre-2018 years, so no event time is invented for them.
# Usage: Rscript 11_arrival_interactions.R OUT_DIR [outcome column, default dr]
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); O <- a[1]; Y <- if (length(a) > 1) a[2] else "dr"
p <- fread(file.path(O, "panel.csv"))
lab <- fread(file.path(O, "county_analysis.csv"))[, .(fips, labor)]
p <- merge(p, lab, by = "fips")
p <- p[!(arrival == 2018 & year >= 2018)]
p[, k := pmin(pmax(year - arrival, -4L), 5L)]   # bins: <=-4 and >=+5
FE <- "| fips + sy + uy + year[econ_distress, rx_log]"
fit <- function(rhs, d = p) feols(as.formula(paste(Y, "~", rhs, FE)), d, cluster = ~st)

# ---- (1) arrival event study ------------------------------------------------------
es <- list(
  F1   = fit("i(k, f1_border_flow, ref = -1)"),
  F2   = fit("i(k, f2_hub_flow, ref = -1)"),
  F3   = fit("i(k, f3_gravity_btw, ref = -1)"),
  interstate = fit("i(k, interstate, ref = -1)"),
  rail = fit("i(k, rail, ref = -1)"))
tab <- rbindlist(lapply(names(es), function(n) {
  ct <- coeftable(es[[n]])
  data.table(m = n, k = as.integer(sub("k::(-?[0-9]+):.*", "\\1", rownames(ct))), b = ct[, 1], se = ct[, 2])
}))
cat(sprintf("Outcome: %s. Event time = year - state arrival (ref -1; ends binned)\n", Y))
print(dcast(tab[, .(m, k, est = sprintf("%.2f (%.2f)", b, se))], k ~ m, value.var = "est"))
pre <- sapply(es, function(m) {
  w <- wald(m, keep = "k::-[234]:", print = FALSE); c(F = w$stat, p = w$p) })
cat("\nJoint test that pre-arrival coefficients (k = -4..-2) are zero:\n"); print(round(pre, 3))
fwrite(tab, file.path(O, sprintf("arrival_event_study_%s.csv", Y)))

# ---- (2) corridor x despair ---------------------------------------------------------
p[, post := as.integer(year >= arrival)]
ix <- list(
  `F1 x distress x post` = fit("f1_border_flow:post + econ_distress:post + f1_border_flow:econ_distress:post"),
  `F3 x distress x post` = fit("f3_gravity_btw:post + econ_distress:post + f3_gravity_btw:econ_distress:post"),
  `both`                 = fit(paste("f1_border_flow:post + f3_gravity_btw:post + econ_distress:post",
                                     "+ f1_border_flow:econ_distress:post + f3_gravity_btw:econ_distress:post")),
  `F1 x labor type x post` = fit("i(labor, I(f1_border_flow * post), ref = 'nonspec') + f1_border_flow:post"),
  `rail x distress x post` = fit("rail:post + econ_distress:post + rail:econ_distress:post"))
cat("\nCorridor x despair interactions (per SD of each measure; post = after state arrival)\n")
etable(ix, digits = 3, fitstat = ~ n)
ct <- rbindlist(lapply(names(ix), function(n) data.table(model = n, term = names(coef(ix[[n]])),
  b = coef(ix[[n]]), se = se(ix[[n]]), p = pvalue(ix[[n]]))))
fwrite(ct, file.path(O, sprintf("despair_interactions_%s.csv", Y)))
