# Section 45: the stimulant split. Two readings of the step at the network's edge are left (44):
#   mix   places on the network get a more dangerous supply, with stimulants sold alongside fentanyl, so the step sits in fentanyl deaths
#         that also involve a stimulant;
#   pool  places on the network hold more people already using opioids than prior deaths capture, so the step sits in fentanyl deaths
#         at least as much without stimulants as with them.
# Outcomes (WONDER, as in section 21): fentanyl deaths (T40.4) that also involve psychostimulants (T43.6, mostly methamphetamine) or cocaine
#   (T40.5), suppressed cells at 5, 1 and 9; and fentanyl deaths without that stimulant, the total minus the AND count under section 21's
#   interval rules (midpoint and bounds). A death can involve both stimulants, so the two splits overlap.
# Model: Table 1's (77_table1.R), all states: interstate x post (ip), and 132's steps (any interstate and the nearer half against the farther
#   half, with the edge from the coefficient covariance). The difference between with and without is from separate models, with an SE that
#   treats them as independent, which overstates it when the two move together.
#
# PREDICTIONS (written 2026-11-04, before this ran):
#  M1. Mix: the edge step and ip are larger in fentanyl deaths with psychostimulants than without them (the difference's 95% interval above
#      zero at the midpoint); the same for cocaine, less clearly.
#  P1. Pool: the edge step and ip are at least as large without stimulants as with them.
#  The mix reading fails if the with-stimulant step is no larger than the without step (the difference's interval reaching zero or below).
#  Caveats: stimulant involvement rose everywhere over the window, so with-stimulant counts are small early; AND counts are suppressed more.
# Usage: ARRIVAL_CLOCK=halfyear Rscript code/168_stimulant_split.R IN_DIR X_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; X <- a[2]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(I, "county_volume.csv"))[, .(fips, present, near)], by = "fips")
base[, nearhalf := as.numeric(present == 0 & near > median(near[present == 0], na.rm = TRUE))]
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(dir, file, yrs) {
  x <- fread(file.path(dir, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed", dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
both <- function(dir, f1, f2) rbind(rd(dir, f1, 2010:2017), rd(dir, f2, 2018:2024))
panel <- function(d) { d <- merge(merge(d, base, by = "fips")[wpop > 0], h, by = "st")
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, onn = present * post, nrh = nearhalf * post)]; d }
D <- "year[econ_distress, rx_log, ntl, urban, density]"
fit <- function(d, outcome, fill) rbindlist(lapply(c("ip", "onn + nrh"), function(rhs) {
  m <- fepois(as.formula(paste("deaths ~", rhs, "+ mp + cp | fips + sy + uy +", D)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); V <- vcov(m); spec <- if (rhs == "ip") "ip" else "steps"
  r <- data.table(outcome = outcome, fill = fill, spec = spec, term = rownames(ct), b = ct[, 1], se = ct[, 2], n = nobs(m))
  if (spec == "steps") r <- rbind(r, data.table(outcome = outcome, fill = fill, spec = spec, term = "edge", b = coef(m)[["onn"]] - coef(m)[["nrh"]],
    se = sqrt(V["onn", "onn"] + V["nrh", "nrh"] - 2 * V["onn", "nrh"]), n = nobs(m)))
  r[term %in% c("ip", "onn", "nrh", "edge")] }))
fen <- both(I, "wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv")
out <- list(fit(panel(copy(fen))[, deaths := fifelse(supp, 5, dd)], "fentanyl, all", "5"))
for (s in list(c("psychostimulants", "wonder_mcd_stim_and_fent_t436_x_t404.tsv", "wonder_sr_stim_and_fent_2018_2024.tsv"),
               c("cocaine", "wonder_mcd_cocaine_and_fent_t405_x_t404.tsv", "wonder_sr_cocaine_and_fent_2018_2024.tsv"))) {
  w <- both(X, s[2], s[3])
  x <- merge(fen, w[, .(fips, year, a_supp = supp, a = dd)], by = c("fips", "year"))
  x[, `:=`(f_lo = fifelse(supp, 1, dd), f_hi = fifelse(supp, 9, dd), a_lo = fifelse(a_supp, 1, a), a_hi = fifelse(a_supp, 9, a))]
  x[, `:=`(lo = pmax(0, f_lo - pmin(a_hi, f_hi)), hi = pmax(0, f_hi - a_lo))]
  x <- panel(x)
  cat(s[1], ": share of fentanyl deaths with it, where both are shown, by period:\n")
  print(x[!supp & !a_supp & dd > 0, .(share = round(sum(a) / sum(dd), 3)), by = .(period = fcase(year <= 2013, "2010-13", year <= 2017, "2014-17", year <= 2020, "2018-20", default = "2021-24"))][order(period)])
  for (v in c(5, 1, 9)) out[[length(out) + 1]] <- fit(copy(x)[, deaths := fifelse(a_supp, v, a)], paste("fentanyl with", s[1]), as.character(v))
  for (v in c("mid", "lo", "hi")) out[[length(out) + 1]] <- fit(copy(x)[, deaths := if (v == "mid") (lo + hi) / 2 else if (v == "lo") lo else hi], paste("fentanyl without", s[1]), v) }
out <- rbindlist(out)[, z := b / se]
dif <- rbindlist(lapply(c("psychostimulants", "cocaine"), function(s) {
  w <- out[outcome == paste("fentanyl with", s) & fill == "5"]; o <- out[outcome == paste("fentanyl without", s) & fill == "mid"]
  m <- merge(w[, .(spec, term, b_with = b, se_with = se)], o[, .(spec, term, b_without = b, se_without = se)], by = c("spec", "term"))
  m[, .(outcome = paste("difference,", s), fill = "with at 5 minus without at the midpoint", spec, term, b = b_with - b_without, se = sqrt(se_with^2 + se_without^2), n = NA_integer_)] }))
out <- rbind(out, dif[, z := b / se])
fwrite(out, a[3])
print(out[, .(outcome, fill, spec, term, b = round(b, 3), se = round(se, 3), z = round(z, 2))], nrows = 200)
