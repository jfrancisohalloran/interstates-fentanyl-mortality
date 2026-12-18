# Does the volume on the interstates erode the less networked places around them?
# If it does, then among counties with no interstate of their own, those nearer one should run deeper, and the gap between
# near and far should close over time as supply reaches outward. The exposure: road travel time from the county to the
# nearest county with an interstate (T.bin, minutes), in SD units across all counties with none. Negative b: nearer is deeper.
# Three versions, counties with no interstate only:
#   table1   77_table1.R's main specification (half-year clock, WONDER 2010-2024, county + state x year + urban-rural x year
#            effects, year slopes on controls D, state clusters) with travel time x post; suppressed cells at 5, 1 and 9.
#   plateau  WONDER's 2021-23 deaths (the same fills), Poisson with state effects: log population, then prior overdose
#            deaths (2010-13, suppressed at 5), then Table 1's controls.
#   state    the same plateau model in the six states' unsuppressed county counts (hidden counts at the midpoint), in
#            2016-17, 2018-20 and 2021-23, with source effects and robust SEs, to see whether the gradient closes.
# Usage: ARRIVAL_CLOCK=halfyear Rscript 128_spillover_depth.R MECH_DIR SPREAD_DIR UNSUP_DIR WONDER_UCD_TSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; SP <- a[2]; U <- a[3]; OD <- a[4]
cn <- fread(file.path(SP, "counties.csv")); n <- nrow(cn)
Tm <- matrix(readBin(file.path(SP, "T.bin"), "numeric", n * n, size = 4), n, n, byrow = TRUE)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
imin <- min(base$interstate)
ix <- which(cn$fips %in% base[interstate > imin + 1e-9, fips])
cn[, tt := apply(Tm[, ix, drop = FALSE], 1, min)]; rm(Tm)
base <- merge(base, cn[, .(fips, tt)], by = "fips")
none <- base[interstate <= imin + 1e-9 & is.finite(tt)]
none[, tt_z := (tt - mean(tt)) / sd(tt)]
cat("counties with no interstate:", nrow(none), "| travel time to the nearest with one, minutes: median", median(none$tt), "SD", round(sd(none$tt), 1), "\n")
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed", dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
w <- merge(merge(w, none, by = "fips")[wpop > 0], h, by = "st")
w[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
w[, `:=`(tp = tt_z * post, mp = mail_near * post, cp = courier * post)]
D <- "year[econ_distress, rx_log, ntl, urban, density]"
od <- fread(OD, colClasses = c(fips = "integer", deaths = "character"))
od <- od[as.integer(year) %in% 2010:2013, .(d = sum(fifelse(deaths == "Suppressed", 5, suppressWarnings(as.numeric(deaths))), na.rm = TRUE), p = mean(suppressWarnings(as.numeric(population)), na.rm = TRUE)), by = fips]
od[, prior := log1p(d / 4 / p * 1e5)]
none <- merge(none, od[, .(fips, prior)], by = "fips", all.x = TRUE)
out <- list()
add <- function(m, term, ...) { ct <- coeftable(m); data.table(..., term = term, b = ct[term, 1], se = ct[term, 2], n = m$nobs) }
for (fill in c(5, 1, 9)) {
  w[, deaths := fifelse(supp, fill, dd)]
  m <- fepois(as.formula(paste("deaths ~ tp + mp + cp | fips + sy + uy +", D)), w, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  out[[length(out) + 1]] <- add(m, "tp", sample = "WONDER, no interstate", model = "table1", era = "post", controls = "Table 1", fill = fill)
  e <- w[year %in% 2021:2023, .(d = sum(deaths), wp = sum(wpop)), by = fips]
  e <- merge(e, none, by = "fips")[, lpop := log(wp / 3)]
  for (ctl in list(c("base", "lpop"), c("prior", "lpop + prior"), c("all", "lpop + prior + econ_distress + rx_log + ntl + urban + density"))) {
    m <- fepois(as.formula(paste("d ~ tt_z +", ctl[2], "| st")), e, offset = ~log(wp), cluster = ~st, notes = FALSE)
    out[[length(out) + 1]] <- add(m, "tt_z", sample = "WONDER, no interstate", model = "plateau", era = "2021-23", controls = ctl[1], fill = fill) } }
pl <- fread(file.path(U, "places.csv"), colClasses = c(place = "character"))[source %in% c("TN", "VA", "WI", "KY", "MN", "MD")]
an <- fread(file.path(U, "annual.csv"), colClasses = c(place = "character"))[source %in% pl$source]
pl[, fips := as.integer(place)]
pn <- merge(pl[any_interstate == 0, .(source, place, fips, pop)], none, by = "fips")
for (er in list(c("2016-17", 2016, 2017), c("2018-20", 2018, 2020), c("2021-23", 2021, 2023))) {
  e <- an[year >= as.integer(er[2]) & year <= as.integer(er[3]), .(y = sum((lo + hi) / 2), yrs = .N), by = .(source, place)]
  e <- merge(pn, e, by = c("source", "place"))[, `:=`(lpop = log(pop), expo = pop * yrs)]
  for (ctl in list(c("base", "lpop"), c("prior", "lpop + prior"), c("all", "lpop + prior + econ_distress + rx_log + ntl + urban + density"))) {
    m <- fepois(as.formula(paste("y ~ tt_z +", ctl[2], "| source")), e, offset = ~log(expo), vcov = "hetero", notes = FALSE)
    out[[length(out) + 1]] <- add(m, "tt_z", sample = "six states, no interstate", model = "state", era = er[1], controls = ctl[1], fill = NA_real_) } }
r <- rbindlist(out)[, `:=`(z = b / se, pct = 100 * (exp(b) - 1))]
fwrite(r, a[5]); print(r[, .(sample, model, era, controls, fill, b = round(b, 3), se = round(se, 3), z = round(z, 2), pct = round(pct, 1), n)])
