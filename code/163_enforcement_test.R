# Section 43: the enforcement reading. Section 42 found that what steps up at the network's edge is policing, mostly drug
# possession on roads, already there in 2010-13 and not growing after arrival. The reading: enforcement that disrupts local
# supply turned deadlier once that supply was fentanyl, so fentanyl deaths rose more after arrival where road drug enforcement
# was heavier before it. Exposures (county, before arrival): NIBRS 2010-2013 from 170's agency-year file, agencies with an
# incident in each of the 12 months, serving a population, in one county or with a primary county (as 151 and 171), summed by
# county:
#   E  possession incidents on a road (poss_loc_road_all) per resident covered: road drug enforcement;
#   G  larceny incidents (larc_inc) per resident covered: general policing;
#   H  possession incidents at a residence (poss_loc_home_all) per resident covered: local use.
#   Each enters as log(1 + rate per 100,000 person-years), in SD units across the counties kept. Counties kept: those whose covered residents are
#   at least half their 2010-13 population (three quarters as a variant).
# Model: Table 1's (77_table1.R): half-year clock, WONDER 2010-2024, county + state x year + urban-rural x year effects, year slopes on
#   controls D, mail and courier x post, SEs clustered by state, on the counties kept. Terms x post: ip (interstate density), ep (E), gp (G),
#   hp (H), and iep (interstate density x E).
# Specifications: base (ip); E alone (ep); both (ip + ep); general policing (ip + gp; ip + ep + gp); local use (ip + ep + hp); interaction
#   (ip + ep + iep); prior deaths (ip + ep with year slopes on 2010-13 overdose deaths, as 106); coverage of three quarters (ip + ep).
# Outcomes: fentanyl (suppressed cells at 5, 1 and 9) and the placebo, prescription-opioid deaths without fentanyl (midpoint and bounds), as 132.
#
# PREDICTIONS (written 2026-11-04, before any of this ran):
#  E1. ep > 0: deaths after arrival rise with road drug enforcement before it (95% interval above zero at 5; the same sign at 1 and 9).
#  E2. With ep in, ip falls by at least a third: enforcement carries part of the interstate step.
#  E3. ep holds net of general policing (gp) and of local use (hp), and gp alone carries less than ep alone.
#  E4. The placebo, prescription-opioid deaths without fentanyl, shows no ep.
#  The reading fails if ep's 95% interval reaches zero at 5 with ip unchanged, if gp carries as much as ep (then it's policing in general, or
#   the places that have more of it), or if the placebo shows an ep as large.
#  Caveats to report: E is observed only where NIBRS reported in 2010-13 (about 35 states); enforcement follows drug problems, which the
#   prior-deaths variant holds only in part; "road" includes town streets; suppression's artifact isn't simulated here.
# Usage: ARRIVAL_CLOCK=halfyear RX_DIR=... OD_FILE=.../wonder_ucd_od_county_year.tsv \
#   Rscript code/163_enforcement_test.R IN_DIR AGENCY_YEAR_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; RX <- Sys.getenv("RX_DIR"); OD <- Sys.getenv("OD_FILE")
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(dir, file, yrs) {
  x <- fread(file.path(dir, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed", dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
both <- function(dir, f1, f2) rbind(rd(dir, f1, 2010:2017), rd(dir, f2, 2018:2024))
f0 <- both(I, "wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv")

# Exposures from NIBRS, 2010-2013
A <- fread(a[2])[!is.na(fips) & multi %in% 0:1 & months_i %in% 12 & population > 0 & year %in% 2010:2013]
X <- A[, .(cov = sum(population), road = sum(poss_loc_road_all), larc = sum(larc_inc), home = sum(poss_loc_home_all)), by = fips]
X <- merge(X, f0[year %in% 2010:2013, .(pop4 = sum(wpop)), by = fips], by = "fips")
X[, share := cov / pop4]
z <- function(v) (v - mean(v)) / sd(v)
X <- X[share >= 0.5][, `:=`(E = z(log1p(road / cov * 1e5)), G = z(log1p(larc / cov * 1e5)), H = z(log1p(home / cov * 1e5)), q75 = share >= 0.75)]
cat("counties kept:", nrow(X), "| states:", uniqueN(base[fips %in% X$fips, st]), "| three-quarter coverage:", sum(X$q75), "\n")
print(round(cor(X[, .(E, G, H)]), 2))

prior <- if (nzchar(OD)) { x <- rd(dirname(OD), basename(OD), 2010:2013)[, dd := fifelse(supp, 5, dd)]
  x[, .(p_od = log(1 + sum(dd, na.rm = TRUE) / sum(wpop, na.rm = TRUE) * 1e5)), by = fips] } else data.table(fips = integer(), p_od = numeric())
panel <- function(d) { d <- merge(merge(merge(d, base, by = "fips")[wpop > 0], h, by = "st"), X[, .(fips, E, G, H, q75)], by = "fips")
  d <- merge(d, prior, by = "fips", all.x = TRUE)
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, ep = E * post, gp = G * post, hp = H * post, iep = interstate * E * post)]; d }
D <- "year[econ_distress, rx_log, ntl, urban, density]"
S <- list(base = list("ip", D, FALSE), E_alone = list("ep", D, FALSE), both = list("ip + ep", D, FALSE), G = list("ip + gp", D, FALSE),
          G_alone = list("gp", D, FALSE), E_net_G = list("ip + ep + gp", D, FALSE), E_net_H = list("ip + ep + hp", D, FALSE),
          interaction = list("ip + ep + iep", D, FALSE), prior_deaths = list("ip + ep", paste(D, "+ year[p_od]"), FALSE),
          coverage75 = list("ip + ep", D, TRUE))
fit <- function(d, outcome, fill) rbindlist(lapply(names(S), function(s) { dd <- if (S[[s]][[3]]) d[q75 == TRUE] else d
  if (s == "prior_deaths") dd <- dd[!is.na(p_od)]
  m <- fepois(as.formula(paste("deaths ~", S[[s]][[1]], "+ mp + cp | fips + sy + uy +", S[[s]][[2]])), dd, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); data.table(outcome = outcome, fill = fill, spec = s, term = rownames(ct), b = ct[, 1], se = ct[, 2], z = ct[, 1] / ct[, 2], n = nobs(m)) }))
f <- panel(f0)
out <- rbindlist(lapply(c(5, 1, 9), function(v) { d <- copy(f)[, deaths := fifelse(supp, v, dd)]; fit(d, "fentanyl", as.character(v)) }))
if (nzchar(RX)) { r <- both(RX, "wonder_mcd_rx_t402_t403.tsv", "wonder_sr_rx_2018_2024.tsv"); q <- both(RX, "wonder_mcd_rx_and_fent_t402t403_x_t404.tsv", "wonder_sr_rx_and_fent_2018_2024.tsv")
  x <- merge(r, q[, .(fips, year, q_supp = supp, q = dd)], by = c("fips", "year"))
  x[, `:=`(r_lo = fifelse(supp, 1, dd), r_hi = fifelse(supp, 9, dd), q_lo = fifelse(q_supp, 1, q), q_hi = fifelse(q_supp, 9, q))]
  x[, `:=`(lo = pmax(0, r_lo - pmin(q_hi, r_hi)), hi = pmax(0, r_hi - q_lo))]
  x <- panel(x)
  out <- rbind(out, rbindlist(lapply(c("mid", "lo", "hi"), function(v) { d <- copy(x)[, deaths := if (v == "mid") (lo + hi) / 2 else if (v == "lo") lo else hi]; fit(d, "rx_nofent", v) }))) }
fwrite(out, a[3])
print(out[!term %in% c("mp", "cp"), .(outcome, fill, spec, term, b = round(b, 3), se = round(se, 3), z = round(z, 2), n)], nrows = 300)
