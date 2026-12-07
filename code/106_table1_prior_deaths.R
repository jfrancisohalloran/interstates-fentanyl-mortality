# Section 35: does Table 1's interstate term survive the county's drug deaths before fentanyl? 77_table1.R's main specification
# (half-year clock, suppressed fentanyl cells at 5) with one more control: the county's log death rate in 2010-2013 from all
# drug overdoses (WONDER underlying cause), from heroin (T40.1) or from prescription opioids (T40.2-T40.3), suppressed years at
# 5, entered either as year-specific slopes (year[...], like Table 1's other controls) or as one term interacted with post.
# Usage: ARRIVAL_CLOCK=halfyear Rscript 106_table1_prior_deaths.R IN_DIR OD_FILE OUT_CSV   (the heroin and Rx files sit
#        beside OD_FILE: data/wonder_ucd_od_county_year.tsv)
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
stopifnot(unname(tools::md5sum(file.path(I, "arrival_halfyear.csv"))) == "4ffd730e501b3e06a5986967a2dfdaa5")
rd <- function(file, yrs) {
  x <- fread(file, colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd(file.path(I, "wonder_mcd_synth_t404.tsv"), 2010:2017), rd(file.path(I, "wonder_sr_synth_2018_2024.tsv"), 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], h, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)][supp == TRUE, deaths := 5]
prior <- function(file, nm) {   # log deaths per 100,000 in 2010-2013, suppressed years at 5
  x <- rd(file, 2010:2013)[, deaths := fifelse(supp, 5, deaths)]
  x[, .(v = log(1 + sum(deaths, na.rm = TRUE) / sum(wpop, na.rm = TRUE) * 1e5)), by = fips][, setnames(.SD, "v", nm)] }
W <- dirname(a[2])   # the WONDER extracts' folder
f <- Reduce(function(x, y) merge(x, y, by = "fips", all.x = TRUE), list(f, prior(a[2], "p_od"),
  prior(file.path(W, "wonder_mcd_heroin_t401.tsv"), "p_her"), prior(file.path(W, "wonder_mcd_rx_t402_t403.tsv"), "p_rx")))
D <- "year[econ_distress, rx_log, ntl, urban, density]"
fit <- function(rhs, fe, d = f) {
  m <- fepois(as.formula(paste("deaths ~ ip + mp + cp", rhs, "| fips + sy + uy +", fe)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); data.table(term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m)) }
d0 <- f[!is.na(p_od) & !is.na(p_her) & !is.na(p_rx)]
out <- rbindlist(list(
  fit("", D, d0)[, variant := "Table 1 main, same counties"],
  fit("", paste(D, "+ year[p_od]"), d0)[, variant := "+ year slopes on prior overdose deaths"],
  fit("", paste(D, "+ year[p_her]"), d0)[, variant := "+ year slopes on prior heroin deaths"],
  fit("", paste(D, "+ year[p_rx]"), d0)[, variant := "+ year slopes on prior Rx-opioid deaths"],
  fit("", paste(D, "+ year[p_od, p_her, p_rx]"), d0)[, variant := "+ year slopes on all three"],
  fit("+ p_od:post", D, d0)[, variant := "+ prior overdose deaths x post"]))
fwrite(out, a[3])
print(dcast(out[term %in% c("ip", "mp", "cp", "p_od:post")], variant ~ term, value.var = c("b", "se")), digits = 3)
cat("correlation of interstate with prior overdose, heroin and Rx-opioid death rates:",
    round(unique(f[, .(fips, interstate, p_od, p_her, p_rx)])[, cor(interstate, cbind(p_od, p_her, p_rx), use = "complete")], 3), "\n")
