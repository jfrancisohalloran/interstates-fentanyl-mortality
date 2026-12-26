# code/263 with psychostimulant deaths (T43.6) found no plan x post term at either date. That term compares the
# plan's gradient before and after fentanyl's date in each state; if methamphetamine's gap on the planned routes opened earlier, as the
# drug spread east from about 2012, the term would miss it. This reads the plan's gradient year by year in calendar time instead:
# plan47 x i(year), 2010 the reference, with the same fixed effects, control slopes and censored-likelihood EM as 263, and the three
# groups held (named market x post, year slopes on 2010-2013 deaths and on 1950 size and growth). Fentanyl (synthetic opioids, T40.4)
# runs through the same model as the known positive: its gradient should rise after about 2015.
# Prediction: psychostimulants' plan gradient stays near zero in every year; a rise in some years would
# mean the routes' extra for them came earlier than fentanyl's date.
# Usage: OUTCOME_MCD=... OUTCOME_SR=... Rscript code/274_plan_year_profile.R IN_DIR UCD_TSV PLAN_CSV LAYER_CSV CENCOUNTS_CSV OUT_CSV LABEL
# Appends to OUT_CSV (one row per year), so the two outcomes share one file.
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
src <- readLines(file.path(dirname(self), "263_plan_height_em.R"))
eval(parse(text = src[seq_len(grep("^rows <- list\\(\\)", src) - 1)]))   # 263's d, em() and setup, at CLOCK (default 1%)
LABEL <- a[7]
d[, `:=`(t = year)]
x <- copy(d); x[, y := fifelse(supp, 5, dd)]; old <- Inf
fml <- as.formula(paste0("y ~ i(t, plan47, ref = 2010) + hubp + mp + cp | fips + sy + uy + year[", CT0, ", p_od, p_her, p_rx, l50, grow]"))
for (it in 1:3000) { m <- fepois(fml, x, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  mu <- predict(m, newdata = x); s <- x$supp & !is.na(mu); x[s, y := etrunc(mu[s])]
  b <- coef(m)[1]; if (abs(b - old) < 1e-8) break; old <- b }
ct <- coeftable(m); k <- grep("^t::", rownames(ct))
R <- data.table(outcome = LABEL, year = as.integer(sub("^t::([0-9]+):plan47$", "\\1", rownames(ct)[k])), b = ct[k, 1], se = ct[k, 2], n = nobs(m))
R <- rbind(data.table(outcome = LABEL, year = 2010L, b = 0, se = NA_real_, n = nobs(m)), R)
fwrite(R, OUT, append = file.exists(OUT)); print(R, digits = 3)
