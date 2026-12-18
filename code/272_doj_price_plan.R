# Does fentanyl's own price fall with the county's planned 1947 density? Methamphetamine's prices rise with remoteness, but only
# four or five fentanyl powder buys lie in counties with no interstate, too few for that contrast. This test does not need buys off
# the network: it reads price on the county's planned 1947 density (plan47, per SD), a continuous measure every buy carries, so all
# fentanyl buys enter.
# Unit: one buy, from the press-release panel as in 159 (159's own setup, with its filters, is evaluated first). Outcome: log price per
# gram or per pill. Model: lp ~ lq + plan47 + lpop + urban | state + year, SEs clustered by county; a second spec with US Attorney's
# office effects in place of state (as in 226); a third without size and urban, as a check of how much they take.
# PREDICTIONS:
#  F1. Fentanyl powder costs less per gram where planned density is higher, at the same quantity: plan47 below zero, 95% interval below zero.
#  F2. Fentanyl powder and pills together, with drug x unit effects, the same.
#  Known positive, read first: methamphetamine, whose prices rise with remoteness (+57%), should cost less where planned density is higher.
#  If methamphetamine's plan47 coefficient is not below zero, this measure cannot see the gradient that is known, and a fentanyl null says
#  nothing; it is then reported as uninformative, not as a failure.
#  Placebo: diverted oxycodone pills do not come down the trafficking chain; a slope as large for them would mark a general rural markup.
#  Heroin and cocaine are reported, not scored.
# Usage: [DOJ_EXCLUDE=FLAGS_CSV] Rscript code/272_doj_price_plan.R PANEL_CSV FRAME_CSV OUT_CSV PLAN_CSV
# Writes OUT_CSV: coefficients only.
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
src <- readLines(file.path(dirname(self), "159_doj_price_test.R"))
eval(parse(text = src[seq_len(grep("^specs <- ", src) - 1)]))   # 159's buys: d, with lp, lq, lpop, urban, st, year, drugset, fips
OUT <- a[3]
PL <- fread(a[4])[, .(fips = sprintf("%05d", fips), plan47)]
d <- merge(d, PL, by = "fips", all.x = TRUE)
cat("Buys without a plan value:", d[is.na(plan47), .N], "\n")
d[is.na(plan47), plan47 := min(PL$plan47)]   # counties absent from the plan file had no planned route
cp <- fcoalesce(as.character(d$component), "")
mo <- regexpr("USAO - [A-Za-z .]+?(, (Eastern|Western|Northern|Southern|Middle|Central))?(?=,|$)", cp, perl = TRUE)
d[, office := ifelse(mo > 0, substring(cp, mo, mo + attr(mo, "match.length") - 1), paste("state", st))]
d[, du := paste(drug, unit == "pill")]

SETS <- list("methamphetamine" = "methamphetamine", "fentanyl powder" = "fentanyl powder", "fentanyl pills" = "fentanyl pills",
             "fentanyl powder and pills" = c("fentanyl powder", "fentanyl pills"), "heroin" = "heroin", "cocaine" = "cocaine",
             "oxycodone pills" = "oxycodone pills",
             "trafficked drugs pooled" = c("fentanyl powder", "fentanyl pills", "heroin", "methamphetamine", "cocaine"))
FX <- list("state and year, size and urban" = "lp ~ lq + plan47 + lpop + urban | %s st + year",
           "office and year, size and urban" = "lp ~ lq + plan47 + lpop + urban | %s office + year",
           "state and year only" = "lp ~ lq + plan47 | %s st + year")
rows <- list()
for (s in names(SETS)) for (sp in names(FX)) {
  x <- d[drugset %in% SETS[[s]]]
  f <- sprintf(FX[[sp]], if (length(SETS[[s]]) > 1) "du +" else "")
  if (nrow(x) < 20) next
  m <- tryCatch(feols(as.formula(f), x, cluster = ~fips), error = function(e) NULL)
  if (is.null(m) || !"plan47" %in% names(coef(m))) next
  rows[[length(rows) + 1]] <- data.table(drug = s, spec = sp, est = coef(m)[["plan47"]], se = se(m)[["plan47"]], buys = nobs(m),
                                         counties = uniqueN(x$fips), sd_plan47_buys = sd(x$plan47), any_plan = mean(x$plan47 > min(PL$plan47)))
}
R <- rbindlist(rows)[, `:=`(z = est / se, pct = 100 * (exp(est) - 1), lo = 100 * (exp(est - 1.96 * se) - 1), hi = 100 * (exp(est + 1.96 * se) - 1))]
fwrite(R, OUT)
options(width = 220)
print(R[, .(drug, spec, cell = sprintf("%+.1f%% per SD (z %.1f; %+.0f%% to %+.0f%%)", pct, z, lo, hi), buys, counties)], row.names = FALSE)
