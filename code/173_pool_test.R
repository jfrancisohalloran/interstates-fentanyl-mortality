# Section 46: the pool test. Section 45 left one reading of the step at the network's edge standing:
#   pool  places on the network held more people already using opioids than prior deaths capture, so fentanyl killed more of them there.
# Exposure (county, before arrival): opioid treatment admissions per 100,000 person-years, 2010-2013, from 172's file (New York by program
#   location; New Jersey, Minnesota and Massachusetts by residence; Massachusetts fiscal years 2011-2014), over WONDER's 2010-2013 population.
#   Minnesota's suppressed cells (1-5) at 3; counties without all four years are dropped (Dukes, Nantucket). K = log(1 + rate), standardized
#   within each state, because the states count differently.
# Model: Table 1's (77_table1.R) on the four states' counties: half-year clock, WONDER 2010-2024, county + state x year + urban-rural x year
#   effects, year slopes on controls D, mail and courier x post; 132's steps (onn: interstate present; nrh: nearer half of the rest, split at
#   the national median as in 168; edge = onn - nrh) and ip; kp = K x post. Four states make state clusters useless, so SEs are clustered by
#   county, with state-clustered SEs alongside.
# Specifications: steps; steps + kp; kp alone; steps and steps + kp with year slopes on 2010-13 overdose deaths (as 163); ip; ip + kp.
# Samples: the four states; without New York (program location); without Massachusetts counties whose banded towns hold over a tenth of
#   admissions (banded_share_est > 0.1); without Minnesota counties with a suppressed year; K standardized across all counties.
# Outcomes: fentanyl (suppressed cells at 5, 1 and 9) and the placebo, prescription-opioid deaths without fentanyl (midpoint and bounds), as 163.
#
# PREDICTIONS (written 2026-11-04, before any of this ran):
#  P1. The pool sits on the network: within states, K is higher where an interstate is present than in the nearer half.
#  P2. kp > 0: fentanyl deaths rose more after arrival where more people were in opioid treatment before it (95% interval above zero at 5;
#      the same sign at 1 and 9), and it holds with prior deaths' year slopes.
#  P3. With kp in, the edge step falls by at least a third.
#  The pool reading fails if kp's interval reaches zero at 5 with the edge unchanged, or if K is no higher on the network than in the nearer half.
#  Caveats to report: four states, about 180 counties, so check first that the edge step shows here at all; admissions are episodes, not
#   people, and rise with treatment capacity; New York counts where programs are, not where patients live.
# Usage: ARRIVAL_CLOCK=halfyear RX_DIR=... OD_FILE=.../wonder_ucd_od_county_year.tsv \
#   Rscript code/173_pool_test.R IN_DIR ADMISSIONS_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)}); options(width = 220)
a <- commandArgs(TRUE); I <- a[1]; RX <- Sys.getenv("RX_DIR"); OD <- Sys.getenv("OD_FILE")
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(I, "county_volume.csv"))[, .(fips, present, near)], by = "fips")
base[, nearhalf := as.numeric(present == 0 & near > median(near[present == 0], na.rm = TRUE))]
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(dir, file, yrs) {
  x <- fread(file.path(dir, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed", dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
both <- function(dir, f1, f2) rbind(rd(dir, f1, 2010:2017), rd(dir, f2, 2018:2024))
f0 <- both(I, "wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv")

# The pool, 2010-2013
T <- fread(a[2], colClasses = c(fips = "integer"))[(state != "MA" & year %in% 2010:2013) | (state == "MA" & year %in% 2011:2014)]
T[, adm := as.numeric(opioid_adm)][state == "MN" & is.na(adm) & opioid_suppressed %in% 1, adm := 3]
P <- T[, .(adm = sum(adm), mn_supp = any(state == "MN" & opioid_suppressed %in% 1),
           banded = if (all(is.na(banded_share_est))) 0 else max(banded_share_est, na.rm = TRUE)), by = .(state, fips)][!is.na(adm)]
P <- merge(P, f0[year %in% 2010:2013, .(pop4 = sum(wpop, na.rm = TRUE)), by = fips], by = "fips")
z <- function(v) (v - mean(v)) / sd(v)
P[, rate := adm / pop4 * 1e5][, Kp := z(log1p(rate))][, K := z(log1p(rate)), by = state]
cat("counties with the pool:", nrow(P), "\n"); print(P[, .(counties = .N, rate_per_100k = round(sum(adm) / sum(pop4) * 1e5)), by = state])

prior <- if (nzchar(OD)) { x <- rd(dirname(OD), basename(OD), 2010:2013)[, dd := fifelse(supp, 5, dd)]
  x[, .(p_od = log(1 + sum(dd, na.rm = TRUE) / sum(wpop, na.rm = TRUE) * 1e5)), by = fips] } else data.table(fips = integer(), p_od = numeric())

# P1: where the pool sits, within states
G <- merge(P, base, by = "fips")[, grp := fifelse(present == 1, "on the network", fifelse(nearhalf == 1, "nearer half", "farther half"))]
cat("\nP1. Mean K (within-state SD units) by place on the network:\n"); print(G[, .(counties = .N, K = round(mean(K), 2)), by = grp])
g <- feols(K ~ present + nearhalf | st, G, vcov = "hetero"); V <- vcov(g)
cat("Within states, K on the network minus the nearer half:", round(coef(g)[["present"]] - coef(g)[["nearhalf"]], 3),
    "SE", round(sqrt(V["present", "present"] + V["nearhalf", "nearhalf"] - 2 * V["present", "nearhalf"]), 3), "\n")
if (nrow(prior)) { x <- merge(G, prior, by = "fips"); cat("Within-state correlation of K with 2010-13 overdose deaths:",
  round(x[, cor(K, p_od), by = st][, mean(V1)], 2), "(mean over states)\n") }

panel <- function(d, keep) { d <- merge(merge(merge(d, base, by = "fips")[wpop > 0], h, by = "st"), keep[, .(fips, K)], by = "fips")
  d <- merge(d, prior, by = "fips", all.x = TRUE)
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, onn = present * post, nrh = nearhalf * post, kp = K * post)]; d }
D <- "year[econ_distress, rx_log, ntl, urban, density]"
S <- list(steps = c("onn + nrh", D), steps_pool = c("onn + nrh + kp", D), pool = c("kp", D),
          steps_prior = c("onn + nrh", paste(D, "+ year[p_od]")), steps_pool_prior = c("onn + nrh + kp", paste(D, "+ year[p_od]")),
          ip = c("ip", D), ip_pool = c("ip + kp", D))
fit <- function(d, outcome, fill, sample, specs = names(S)) rbindlist(lapply(specs, function(s) {
  dd <- if (grepl("prior", s)) d[!is.na(p_od)] else d
  if (grepl("prior", s) && !nrow(dd)) return(NULL)
  m <- fepois(as.formula(paste("deaths ~", S[[s]][1], "+ mp + cp | fips + sy + uy +", S[[s]][2])), dd, offset = ~log(wpop), cluster = ~fips, notes = FALSE)
  V <- vcov(m); W <- vcov(m, cluster = ~st); b <- coef(m); k <- intersect(names(b), c("onn", "nrh", "ip", "kp"))
  r <- data.table(outcome, fill, sample, spec = s, term = k, b = b[k], se = sqrt(diag(V)[k]), se_st = sqrt(diag(W)[k]), n = nobs(m))
  if (all(c("onn", "nrh") %in% k)) { e <- c(onn = 1, nrh = -1)
    r <- rbind(r, data.table(outcome, fill, sample, spec = s, term = "edge", b = sum(e * b[names(e)]),
      se = sqrt(drop(e %*% V[names(e), names(e)] %*% e)), se_st = sqrt(drop(e %*% W[names(e), names(e)] %*% e)), n = nobs(m))) }
  r }))
f <- copy(f0)
samples <- list(all = P, without_ny = P[state != "NY"], ma_banded_le_10pct = P[!(state == "MA" & banded > 0.1)],
                mn_no_suppressed = P[mn_supp == FALSE], k_across_states = copy(P)[, K := Kp])
out <- list()
for (v in c(5, 1, 9)) out[[length(out) + 1]] <- fit(panel(copy(f)[, deaths := fifelse(supp, v, dd)], P), "fentanyl", as.character(v), "all")
for (s in names(samples)[-1]) out[[length(out) + 1]] <- fit(panel(copy(f)[, deaths := fifelse(supp, 5, dd)], samples[[s]]), "fentanyl", "5", s,
                                                             c("steps", "steps_pool", "pool"))
if (nzchar(RX)) { r <- both(RX, "wonder_mcd_rx_t402_t403.tsv", "wonder_sr_rx_2018_2024.tsv"); q <- both(RX, "wonder_mcd_rx_and_fent_t402t403_x_t404.tsv", "wonder_sr_rx_and_fent_2018_2024.tsv")
  x <- merge(r, q[, .(fips, year, q_supp = supp, q = dd)], by = c("fips", "year"))
  x[, `:=`(r_lo = fifelse(supp, 1, dd), r_hi = fifelse(supp, 9, dd), q_lo = fifelse(q_supp, 1, q), q_hi = fifelse(q_supp, 9, q))]
  x[, `:=`(lo = pmax(0, r_lo - pmin(q_hi, r_hi)), hi = pmax(0, r_hi - q_lo))]
  for (v in c("mid", "lo", "hi")) out[[length(out) + 1]] <- fit(panel(copy(x)[, deaths := if (v == "mid") (lo + hi) / 2 else if (v == "lo") lo else hi], P),
                                                                "rx_nofent", v, "all", c("steps", "steps_pool", "pool")) }
out <- rbindlist(out)[, z := b / se]
fwrite(out, a[3])
print(out[, .(outcome, fill, sample, spec, term, b = round(b, 3), se = round(se, 3), se_st = round(se_st, 3), z = round(z, 2), n)], nrows = 300)
e <- dcast(out[term == "edge" & spec %in% c("steps", "steps_pool", "steps_prior", "steps_pool_prior")], outcome + fill + sample ~ spec, value.var = "b")
cat("\nP3. The edge step without and with the pool (share of the step the pool removes):\n")
print(e[, .(outcome, fill, sample, steps = round(steps, 3), steps_pool = round(steps_pool, 3), removed = round(1 - steps_pool / steps, 2))])
