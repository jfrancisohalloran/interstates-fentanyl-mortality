# The layer test. The effective-price reading: retail price is mostly markup added at each layer of dealing, and the effective
# price includes the time spent finding a seller, so counties where the network lands, a layer closer to wholesale and with
# more sellers, face a cheaper dose. In network terms: not latency or bandwidth, but hops. Predictions, written before this
# runs:
#   L1  Named drug-market counties (hubs) run higher than other counties with an interstate, with size held.
#   L2  Other counties with an interstate run higher than counties with none.
#   L3  Among counties with none, the nearer half runs no higher than the farther half: no gradient off the network.
#   P   Prescription-opioid deaths without fentanyl show none of it.
# The reading fails if hubs are no higher than other interstate counties with size held (L1), or if counties with none show a gradient (L3).
# Hubs are big places, so size is held three ways, and the result says how much rests on that.
# Groups from county_layer.csv (137_county_layer.py): hub, conn, near; the reference is the far half of counties with no interstate.
# Designs: Table 1's model (half-year clock; county, state x year and urban-rural x year effects; year slopes on controls D; state clusters), with
#   size held as is, by year slopes on log population, and by population-decile x year effects; and 2021-23 levels (Poisson with state effects:
#   log population and urbanicity; then prior overdose deaths, 2010-13; then all of Table 1's controls; then population-decile effects as well).
#   Suppressed cells at 5, 1 and 9; the placebo at its midpoint and bounds. And primary against secondary markets, in the seven states with both.
# LAYER_SIM=1 fits fentanyl at 5 only (Table 1 as is and with log-population slopes; levels with prior deaths), for 80_validate_table1.R's model layer.
# Usage: ARRIVAL_CLOCK=halfyear RX_DIR=... Rscript 138_layer_test.R IN_DIR WONDER_UCD_TSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; RX <- Sys.getenv("RX_DIR"); SIM <- nzchar(Sys.getenv("LAYER_SIM"))
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(I, "county_layer.csv")), by = "fips")
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(dir, file, yrs) { x <- fread(file.path(dir, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed", dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
both <- function(dir, f1, f2) rbind(rd(dir, f1, 2010:2017), rd(dir, f2, 2018:2024))
od <- fread(a[2], colClasses = c(fips = "integer", deaths = "character"))
od <- od[as.integer(year) %in% 2010:2013, .(d = sum(fifelse(deaths == "Suppressed", 5, suppressWarnings(as.numeric(deaths))), na.rm = TRUE), p = mean(suppressWarnings(as.numeric(population)), na.rm = TRUE)), by = fips][, prior := log1p(d / 4 / p * 1e5)]
panel <- function(d) { d <- merge(merge(d, base, by = "fips")[wpop > 0], h, by = "st")
  p13 <- d[year == 2013, .(fips, lp13 = log(wpop))]; d <- merge(d, p13, by = "fips")
  d[, pdec := cut(lp13, quantile(p13$lp13, 0:10 / 10), include.lowest = TRUE, labels = FALSE)]
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), py = paste(pdec, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(hp = hub * post, onp = conn * post, nrp = near * post, prp = hub_primary * post, scp = hub_secondary * post, mp = mail_near * post, cp = courier * post)]; d }
D <- "econ_distress, rx_log, ntl, urban, density"
diff_hub <- function(m, a1 = "hp", a2 = "onp") { V <- vcov(m); data.table(term = paste(a1, "minus", a2), b = coef(m)[a1] - coef(m)[a2], se = sqrt(V[a1, a1] + V[a2, a2] - 2 * V[a1, a2])) }
fit1 <- function(d, size) { fe <- switch(size, as_is = "fips + sy + uy", log_pop = "fips + sy + uy", deciles = "fips + sy + uy + py")
  sl <- if (size == "log_pop") paste0("year[", D, ", lp13]") else paste0("year[", D, "]")
  m <- fepois(as.formula(paste("deaths ~ hp + onp + nrp + mp + cp |", fe, "+", sl)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); rbind(data.table(term = rownames(ct), b = ct[, 1], se = ct[, 2]), diff_hub(m), diff_hub(m, "onp", "nrp"))[, n := nobs(m)] }
fitL <- function(d, ctl) { e <- d[year %in% 2021:2023, .(y = sum(deaths), wp = sum(wpop)), by = .(fips, st, hub, conn, near, hub_primary, hub_secondary, econ_distress, rx_log, ntl, urban, density, pdec)]
  e <- merge(e, od[, .(fips, prior)], by = "fips")[, lpop := log(wp / 3)]
  rhs <- switch(ctl, size_urban = "lpop + urban", prior = "lpop + urban + prior", all = "lpop + urban + prior + econ_distress + rx_log + ntl + density", deciles = "lpop + urban + prior + econ_distress + rx_log + ntl + density + i(pdec)")
  m <- fepois(as.formula(paste("y ~ hub + conn + near +", rhs, "| st")), e, offset = ~log(wp), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); k <- c("hub", "conn", "near"); rbind(data.table(term = k, b = ct[k, 1], se = ct[k, 2]), diff_hub(m, "hub", "conn"), diff_hub(m, "conn", "near"))[, n := nobs(m)] }
fitPS <- function(d) { dd <- d[st %in% unique(d[hub_primary == 1 | hub_secondary == 1, st])]
  m <- fepois(as.formula(paste0("deaths ~ prp + scp + onp + nrp + mp + cp | fips + sy + uy + year[", D, ", lp13]")), dd, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); rbind(data.table(term = rownames(ct), b = ct[, 1], se = ct[, 2]), diff_hub(m, "prp", "scp"))[, n := nobs(m)] }
run <- function(d, outcome, fill) {
  sizes <- if (SIM) c("as_is", "log_pop") else c("as_is", "log_pop", "deciles"); ctls <- if (SIM) "prior" else c("size_urban", "prior", "all", "deciles")
  r <- rbind(rbindlist(lapply(sizes, function(s) fit1(d, s)[, `:=`(design = "table1", size = s)])),
             rbindlist(lapply(ctls, function(s) fitL(d, s)[, `:=`(design = "levels 2021-23", size = s)])))
  if (!SIM) r <- rbind(r, fitPS(d)[, `:=`(design = "table1, primary against secondary (seven states)", size = "log_pop")])
  r[, `:=`(outcome = outcome, fill = fill)] }
f <- panel(both(I, "wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv"))
out <- rbindlist(lapply(if (SIM) 5 else c(5, 1, 9), function(v) run(copy(f)[, deaths := fifelse(supp, v, dd)], "fentanyl", as.character(v))))
if (!SIM) { r <- both(RX, "wonder_mcd_rx_t402_t403.tsv", "wonder_sr_rx_2018_2024.tsv"); q <- both(RX, "wonder_mcd_rx_and_fent_t402t403_x_t404.tsv", "wonder_sr_rx_and_fent_2018_2024.tsv")
  x <- merge(r, q[, .(fips, year, q_supp = supp, q = dd)], by = c("fips", "year"))
  x[, `:=`(r_lo = fifelse(supp, 1, dd), r_hi = fifelse(supp, 9, dd), q_lo = fifelse(q_supp, 1, q), q_hi = fifelse(q_supp, 9, q))]
  x[, `:=`(lo = pmax(0, r_lo - pmin(q_hi, r_hi)), hi = pmax(0, r_hi - q_lo))]; x <- panel(x)
  out <- rbind(out, rbindlist(lapply(c("mid", "lo", "hi"), function(v) run(copy(x)[, deaths := if (v == "mid") (lo + hi) / 2 else if (v == "lo") lo else hi], "rx_nofent", v)))) }
out[, z := b / se]; fwrite(out, a[3])
if (!SIM) print(out[!term %in% c("mp", "cp"), .(outcome, fill, design, size, term, b = round(b, 3), se = round(se, 3), z = round(z, 2))], nrows = 400)
