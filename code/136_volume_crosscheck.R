# Why do the two sources of check 3 disagree? On WONDER (132), truck traffic takes the interstate's depth; in the six states'
# unsuppressed 2021-23 levels (134), it doesn't. Two differences: the sample (all counties against six states) and the design (the change after
# arrival, in Table 1's model, against levels in 2021-23). This crosses them, on WONDER:
#   table1, all states / six states: Table 1's model with interstate and truck traffic (tv) x post;
#   levels, all states / six states: 2021-23 deaths (suppressed at 5, 1, 9) on interstate density and tv, log population, prior overdose deaths (2010-13,
#   suppressed at 5) and Table 1's controls, Poisson with state effects, state clusters.
# Usage: ARRIVAL_CLOCK=halfyear Rscript 136_volume_crosscheck.R IN_DIR WONDER_UCD_TSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
SIX <- c(21, 24, 27, 47, 51, 55)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(I, "county_volume.csv"))[, .(fips, tv)], by = "fips")
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(file, yrs) { x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed", dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- merge(merge(rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024)), base, by = "fips")[wpop > 0], h, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(ip = interstate * post, tvp = tv * post, mp = mail_near * post, cp = courier * post)]
od <- fread(a[2], colClasses = c(fips = "integer", deaths = "character"))
od <- od[as.integer(year) %in% 2010:2013, .(d = sum(fifelse(deaths == "Suppressed", 5, suppressWarnings(as.numeric(deaths))), na.rm = TRUE), p = mean(suppressWarnings(as.numeric(population)), na.rm = TRUE)), by = fips][, prior := log1p(d / 4 / p * 1e5)]
D <- "year[econ_distress, rx_log, ntl, urban, density]"
out <- list()
for (v in c(5, 1, 9)) for (smp in c("all states", "six states")) {
  d <- copy(f)[, deaths := fifelse(supp, v, dd)]; if (smp == "six states") d <- d[st %in% SIX]
  m <- fepois(as.formula(paste("deaths ~ ip + tvp + mp + cp | fips + sy + uy +", D)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); out[[length(out) + 1]] <- data.table(design = "table1", sample = smp, fill = v, term = c("interstate", "truck"), b = ct[c("ip", "tvp"), 1], se = ct[c("ip", "tvp"), 2], n = nobs(m))
  e <- d[year %in% 2021:2023, .(y = sum(deaths), wp = sum(wpop)), by = .(fips, st, interstate, tv, econ_distress, rx_log, ntl, urban, density)]
  e <- merge(e, od[, .(fips, prior)], by = "fips")[, `:=`(lpop = log(wp / 3), iz = interstate)]
  for (ctl in list(c("size", "lpop"), c("prior", "lpop + prior"), c("all", "lpop + prior + econ_distress + rx_log + ntl + urban + density"))) {
    m <- fepois(as.formula(paste("y ~ iz + tv +", ctl[2], "| st")), e, offset = ~log(wp), cluster = ~st, notes = FALSE)
    ct <- coeftable(m); out[[length(out) + 1]] <- data.table(design = paste("levels", ctl[1]), sample = smp, fill = v, term = c("interstate", "truck"), b = ct[c("iz", "tv"), 1], se = ct[c("iz", "tv"), 2], n = nobs(m)) } }
r <- rbindlist(out)[, z := b / se]
fwrite(r, a[3]); print(dcast(r, design + sample + fill ~ term, value.var = c("b", "se")), digits = 3)
