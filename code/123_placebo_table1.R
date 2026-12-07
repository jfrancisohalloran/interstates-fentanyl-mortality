# The placebo-road test on Table 1 (SCOPING_theory_tests.md): does the depth term belong to interstates, or to any major
# highway? 77_table1.R's main specification (half-year clock, WONDER synthetic-opioid deaths 2010-2024 with suppressed cells at
# 5, county + state x year + urban-rural x year effects, year slopes on controls D, SEs clustered by state) with the density of
# limited-access highways that are not interstates (county_roads.csv's highway, 122_county_roads.py) x post: alone, and
# alongside interstate x post. A supply-corridor reading needs the interstate term to hold and the placebo to fade when both
# are in.
# Usage: ARRIVAL_CLOCK=halfyear Rscript 123_placebo_table1.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(I, "county_roads.csv"))[, .(fips, highway)], by = "fips")
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], h, by = "st")[supp == TRUE, deaths := 5]
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(ip = interstate * post, hp = highway * post, mp = mail_near * post, cp = courier * post)]
D <- "year[econ_distress, rx_log, ntl, urban, density]"
fit <- function(rhs, v) {
  m <- fepois(as.formula(paste("deaths ~", rhs, "| fips + sy + uy +", D)), f, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); data.table(variant = v, term = rownames(ct), b = ct[, 1], se = ct[, 2]) }
out <- rbind(fit("ip + mp + cp", "interstate (Table 1 main)"), fit("hp + mp + cp", "placebo highways alone"),
             fit("ip + hp + mp + cp", "both"))[, z := b / se]
fwrite(out, a[2]); print(out[term %in% c("ip", "hp")], digits = 3)
