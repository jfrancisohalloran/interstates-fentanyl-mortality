# Section 44, check 1 on WONDER: is the step at the network's edge a toxicology-testing artifact? If labs serving connected
# counties added fentanyl to their screens sooner or more fully, more deaths there would be coded T40.4. Where one state office
# runs death investigation for every county, testing is set the same way across the state, so within those states there should
# be no step. States (CDC/NCHS COMEC, "Medicolegal Death Investigation Systems, by County", compiled December 2023, Map 3):
# centralized state medical examiners: CT, DE, MA, MD, ME, NH, NM, RI, UT, VT (AK and DC aren't in the frame); as a variant,
# adding the two regional systems run by a state office, OK and VA (Florida's district examiners are left out).
# Model: Table 1's (77_table1.R) with 132's steps. Terms x post: ip (interstate density); steps onn (any interstate) and nrh (the nearer half
#   of counties with none) against the farther half, with the edge (onn - nrh) from the coefficient covariance. The same models on all other
#   states, and on all states with ip x centralized, which tests the difference directly.
# Outcomes: fentanyl (suppressed cells at 5, 1 and 9) and the placebo, prescription-opioid deaths without fentanyl (midpoint), as in 132.
#
# PREDICTIONS (written 2026-11-04, before this ran):
#  T1. A testing artifact predicts no interstate term and no edge step inside these states: estimates near zero, and below the other
#      states' (ip x centralized below zero).
#  R1. A real step holds inside them about as large as elsewhere: positive estimates, with ip x centralized near zero.
#  The artifact is supported if ip x centralized has its 95% interval below zero with the centralized estimate near zero. With ten small
#  states (156 counties) the intervals may be too wide to separate T1 from R1, which should then be said.
# Usage: ARRIVAL_CLOCK=halfyear RX_DIR=... Rscript code/164_me_states_table1.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; RX <- Sys.getenv("RX_DIR")
ME <- c(9, 10, 23, 24, 25, 33, 35, 44, 49, 50); ME2 <- c(ME, 40, 51)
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
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1), cen = as.numeric(st %in% ME))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, onn = present * post, nrh = nearhalf * post, ipc = interstate * post * cen)]; d }
D <- "year[econ_distress, rx_log, ntl, urban, density]"
SUB <- list(centralized = quote(st %in% ME), with_OK_VA = quote(st %in% ME2), other_states = quote(!st %in% ME2), all_states = quote(TRUE))
fit1 <- function(d, rhs) fepois(as.formula(paste("deaths ~", rhs, "+ mp + cp | fips + sy + uy +", D)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
fit <- function(d, outcome, fill) {
  res <- list()
  for (s in names(SUB)) { dd <- d[eval(SUB[[s]])]
    rhs <- if (s == "all_states") list(ip = "ip + ipc") else list(ip = "ip", steps = "onn + nrh")
    for (r in names(rhs)) { m <- tryCatch(fit1(dd, rhs[[r]]), error = function(e) NULL); if (is.null(m)) next
      ct <- coeftable(m); V <- vcov(m)
      res[[length(res) + 1]] <- data.table(outcome = outcome, fill = fill, subset = s, spec = r, term = rownames(ct), b = ct[, 1], se = ct[, 2], n = nobs(m), states = uniqueN(dd$st), counties = uniqueN(dd$fips))
      if (r == "steps") res[[length(res) + 1]] <- data.table(outcome = outcome, fill = fill, subset = s, spec = r, term = "edge (onn - nrh)", b = coef(m)[["onn"]] - coef(m)[["nrh"]],
        se = sqrt(V["onn", "onn"] + V["nrh", "nrh"] - 2 * V["onn", "nrh"]), n = nobs(m), states = uniqueN(dd$st), counties = uniqueN(dd$fips)) } }
  rbindlist(res) }
f <- panel(both(I, "wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv"))
out <- rbindlist(lapply(c(5, 1, 9), function(v) { d <- copy(f)[, deaths := fifelse(supp, v, dd)]; fit(d, "fentanyl", as.character(v)) }))
if (nzchar(RX)) { r <- both(RX, "wonder_mcd_rx_t402_t403.tsv", "wonder_sr_rx_2018_2024.tsv"); q <- both(RX, "wonder_mcd_rx_and_fent_t402t403_x_t404.tsv", "wonder_sr_rx_and_fent_2018_2024.tsv")
  x <- merge(r, q[, .(fips, year, q_supp = supp, q = dd)], by = c("fips", "year"))
  x[, `:=`(lo = pmax(0, fifelse(supp, 1, dd) - pmin(fifelse(q_supp, 9, q), fifelse(supp, 9, dd))), hi = pmax(0, fifelse(supp, 9, dd) - fifelse(q_supp, 1, q)))]
  x <- panel(x)[, deaths := (lo + hi) / 2]
  out <- rbind(out, fit(x, "rx_nofent", "mid")) }
out[, z := b / se]
fwrite(out, a[2])
print(out[!term %in% c("mp", "cp"), .(outcome, fill, subset, spec, term, b = round(b, 3), se = round(se, 3), z = round(z, 2), states, counties)], nrows = 300)
