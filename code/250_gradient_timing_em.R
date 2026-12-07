# When does the interstate gradient open?
#
# Two readings fit a gradient that rises before the dated arrival and is flat after it:
#   L (late dates): the gradient opens when fentanyl first appears in a state, and the paper's date, the first half-year at 1% of
#     reports that persists, falls after that. Then earlier dates should give larger estimates and move the rise to the date itself.
#   C (calendar): the gradient grew with the calendar in every state alike, whatever its arrival. Then states that fentanyl reached
#     late should show the gradient opening in the same calendar years as states it reached early.
# Plan and reading rules, written before any of these fits was run:
#   T1. EM estimate by arrival definition, with each definition's mean date. L predicts the estimate falls as the mean date gets later.
#   T2. EM event study under the earliest definition (hinge). L predicts pre-arrival coefficients near zero and a rise from year 0;
#       reads against L if the coefficients two or more years before the hinge date are still below zero by more than 2 SE.
#   T3. Calendar-year gradient (interstate x year, reference 2013) by third of states ordered by the main arrival date. C predicts the
#       three paths rise together; L predicts the late third's path rises later. Read on the year each path first exceeds +0.05.
#   T4. The estimate with interstate x year slopes under the hinge dates. Positive with its interval above zero supports L.
# Estimator: an EM for interval-censored Poisson counts (suppressed cells lie in 1 to 9), same fixed effects, slopes,
#   offset and state clusters as Table 1. Standard errors are the model's and understate uncertainty, as the review notes.
# Usage: Rscript code/250_gradient_timing_em.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; OUT <- a[2]; setFixest_nthreads(4)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
AR <- fread(file.path(I, "arrival_halfyear.csv"))
mk <- function(acol) {
  d <- merge(merge(w, base, by = "fips")[wpop > 0], AR[, .(st = st_fips, arrival = get(acol))], by = "st")[!is.na(arrival)]
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, ev = pmin(pmax(year - floor(arrival), -4), 5))]
  d }
CT <- "year[econ_distress, rx_log, ntl, urban, density]"
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
em <- function(d, fml, tol = 1e-5, maxit = 60) { d <- copy(d); d[, y := fifelse(supp, 5, dd)]; old <- Inf
  for (it in 1:maxit) { m <- fepois(fml, d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = d); s <- d$supp & !is.na(mu); d[s, y := etrunc(mu[s])]
    b <- coef(m); if (max(abs(b - old)) < tol) break; old <- b }
  m }
rows <- list()
add <- function(test, spec, m, pat) { ct <- coeftable(m); kk <- grep(pat, rownames(ct))
  rows[[length(rows) + 1]] <<- data.table(test = test, spec = spec, term = rownames(ct)[kk], b = ct[kk, 1], se = ct[kk, 2], n = nobs(m)) }
F0 <- as.formula(paste("y ~ ip + mp + cp | fips + sy + uy +", CT))
FS <- as.formula(paste("y ~ ip + mp + cp | fips + sy + uy +", CT, "+ year[interstate]"))
FE <- as.formula(paste("y ~ i(ev, interstate, ref = -1) + mp + cp | fips + sy + uy +", CT))
FC <- as.formula(paste("y ~ i(year, interstate, ref = 2013) | fips + sy + uy +", CT))
defs <- c("arr_hinge", "arr_p05", "arr_p1", "arr_p1_smooth", "arr_p1_persist", "arr_p2", "arr_zoorob")
for (ac in defs) { d <- mk(ac)
  add("T1 estimate by arrival definition", sprintf("%s (mean date %.2f, %d states)", ac, mean(unique(d[, .(st, arrival)])$arrival), uniqueN(d$st)), em(d, F0), "^ip$") }
for (ac in c("arr_hinge", "arr_p05", "arr_p1_persist")) add("T2 event study", ac, em(mk(ac), FE), "interstate")
d <- mk("arr_p1_persist")
ord <- unique(d[, .(st, arrival)])[order(arrival)]
ord[, third := cut(seq_len(.N), 3, labels = c("early", "middle", "late"))]
for (g in c("early", "middle", "late")) { s <- ord[third == g]
  add("T3 calendar gradient by third of states", sprintf("%s third (arrival %.2f to %.2f)", g, min(s$arrival), max(s$arrival)), em(d[st %in% s$st], FC), "interstate") }
for (ac in c("arr_hinge", "arr_p05", "arr_p1_persist")) add("T4 with interstate x year slopes", ac, em(mk(ac), FS), "^ip$")
R <- rbindlist(rows)[, z := b / se]
fwrite(R, OUT)
options(width = 200); print(R[test != "T3 calendar gradient by third of states"], digits = 3, nrows = 200)
T3 <- R[test == "T3 calendar gradient by third of states"][, year := as.integer(sub(".*::(\\d{4}):.*", "\\1", term))]
print(dcast(T3, year ~ spec, value.var = "b"), digits = 2)
