# Section 44, check 2: did testing relabel deaths in connected counties? If labs serving connected counties added fentanyl to
# their screens sooner, deaths there would move out of "no drug named" and into T40.4 after arrival, so overdose deaths with no
# named drug would fall in connected counties, mirroring fentanyl's rise. A real rise in fentanyl deaths leaves them alone.
# Data: WONDER pulled 2026-11-04 (DATA_MANUAL), overdose deaths (underlying cause X40-X44, X60-X64, X85, Y10-Y14) by county and
# year: T50.9 mentioned (other and unspecified drugs), and any named drug mentioned (T36.0-T50.8), 2010-2020 (1999-2020
# database) and 2018-2024 (single race), spliced as the fentanyl files are; and all overdose deaths (the existing UCD and
# single-race totals). Outcomes:
#   unspec_only  overdose deaths with no named drug: all minus named, with section 21's interval rules for suppressed cells (midpoint, bounds);
#   t509         deaths with T50.9 mentioned (suppressed cells at 5, 1, 9);
#   named        deaths with a named drug (at 5);
#   named_share  named deaths with all overdose deaths as exposure, on county-years where both are shown. A real rise in fentanyl deaths
#                raises this share as surely as relabelling does, so it can't tell them apart; it is reported, not tested;
#   fentanyl     T40.4 (at 5), for reference on the same panel.
# Model: Table 1's (77_table1.R), all states: interstate x post (ip), and 132's steps (any interstate and the nearer half against the farther
#   half, with the edge from the coefficient covariance).
#
# PREDICTIONS (written 2026-11-04, before any of this ran):
#  U1. A testing artifact predicts that overdose deaths with no named drug fall in connected counties after arrival: ip below zero (95%
#      interval below zero at the midpoint and at both bounds), and a negative edge step.
#  U2. T50.9 mentions fall the same way.
#  R.  A real rise leaves deaths with no named drug flat or rising in connected counties: ip's interval reaching zero or above it.
#  The artifact is supported if U1 holds at the midpoint and both bounds.
# Usage: ARRIVAL_CLOCK=halfyear Rscript code/166_unspecified_test.R IN_DIR W_DIR OD_DIR OUT_CSV
#   IN_DIR as Table 1's (mech); W_DIR holds the four new extracts; OD_DIR holds wonder_ucd_od_county_year.tsv and wonder_sr_od_2018_2024.tsv.
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; W <- a[2]; OD <- a[3]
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
fit <- function(d, outcome, fill, offset = ~log(wpop)) rbindlist(lapply(c(ip = "ip", steps = "onn + nrh"), function(rhs) {
  m <- fepois(as.formula(paste("deaths ~", rhs, "+ mp + cp | fips + sy + uy +", D)), d, offset = offset, cluster = ~st, notes = FALSE)
  ct <- coeftable(m); V <- vcov(m); spec <- if (rhs == "ip") "ip" else "steps"
  r <- data.table(outcome = outcome, fill = fill, spec = spec, term = rownames(ct), b = ct[, 1], se = ct[, 2], n = nobs(m))
  if (spec == "steps") r <- rbind(r, data.table(outcome = outcome, fill = fill, spec = spec, term = "edge (onn - nrh)", b = coef(m)[["onn"]] - coef(m)[["nrh"]],
    se = sqrt(V["onn", "onn"] + V["nrh", "nrh"] - 2 * V["onn", "nrh"]), n = nobs(m)))
  r }))
fen <- panel(both(I, "wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv"))
t509 <- panel(both(W, "wonder_mcd_unspec_t509.tsv", "wonder_sr_unspec_t509_2018_2024.tsv"))
nam <- both(W, "wonder_mcd_named_t36_t508.tsv", "wonder_sr_named_t36_t508_2018_2024.tsv")
tot <- both(OD, "wonder_ucd_od_county_year.tsv", "wonder_sr_od_2018_2024.tsv")
x <- merge(tot, nam[, .(fips, year, n_supp = supp, n = dd)], by = c("fips", "year"))
stopifnot(x[!supp & !n_supp, all(n <= dd)])   # a named-drug count never exceeds all overdose deaths
x[, `:=`(t_lo = fifelse(supp, 1, dd), t_hi = fifelse(supp, 9, dd), n_lo = fifelse(n_supp, 1, n), n_hi = fifelse(n_supp, 9, n))]
x[, `:=`(lo = pmax(0, t_lo - pmin(n_hi, t_hi)), hi = pmax(0, t_hi - n_lo))]
x <- panel(x)
cat("county-years:", nrow(x), "| both shown:", x[!supp & !n_supp, .N], "| share with no named drug where both shown:",
    round(x[!supp & !n_supp, sum(dd - n) / sum(dd)], 3), "\n")
print(x[!supp & !n_supp, .(no_named_share = round(sum(dd - n) / sum(dd), 3)), by = year][order(year)])
out <- rbindlist(list(
  rbindlist(lapply(c("mid", "lo", "hi"), function(v) { d <- copy(x)[, deaths := if (v == "mid") (lo + hi) / 2 else if (v == "lo") lo else hi]; fit(d, "unspec_only", v) })),
  rbindlist(lapply(c(5, 1, 9), function(v) fit(copy(t509)[, deaths := fifelse(supp, v, dd)], "t509", as.character(v)))),
  fit(panel(copy(nam))[, deaths := fifelse(supp, 5, dd)], "named", "5"),
  fit(copy(x)[!supp & !n_supp & dd > 0][, deaths := n], "named_share", "shown", offset = ~log(dd)),
  fit(copy(fen)[, deaths := fifelse(supp, 5, dd)], "fentanyl", "5")))
out[, z := b / se]
fwrite(out, a[4])
print(out[!term %in% c("mp", "cp"), .(outcome, fill, spec, term, b = round(b, 3), se = round(se, 3), z = round(z, 2), n)], nrows = 200)
