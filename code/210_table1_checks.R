# Three checks in Table 1's setting. Predictions:
#  A1. The 2023-24 fall. If the fall was a shock reaching every market in proportion, interstate x 2024 is near zero within
#      states: we expect that. A negative term would mean connected counties fell more. Either way it is reported.
#  A4. The step at the network's edge without the six states whose arrival date has an SD above a year: we expect it to stay
#      near +0.18, since those states hold few counties with deaths.
#  A5. The interstate gap before fentanyl, net of the urban controls: drug deaths in 2010-2013 per SD of interstate density,
#      within states. We expect a positive gap with population only that shrinks towards zero once night lights, urban share and density
#      are held.
# Writes OUT_CSV (estimates only).  Usage: Rscript 210_table1_checks.R IN_DIR UCD_TSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(I, "county_volume.csv"))[, .(fips, present, near)], by = "fips")
base[, nearhalf := as.numeric(present == 0 & near > median(near[present == 0], na.rm = TRUE))]
hf <- file.path(I, "arrival_halfyear.csv"); stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
h <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist, sd = arr_p1_persist_sd)]
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], h, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, onn = present * post, nrh = nearhalf * post)]
D <- "year[econ_distress, rx_log, ntl, urban, density]"
out <- list()
add <- function(part, variant, m, keep) { ct <- coeftable(m); ct <- ct[rownames(ct) %in% keep, , drop = FALSE]
  out[[length(out) + 1]] <<- data.table(part = part, variant = variant, term = rownames(ct), b = ct[, 1], se = ct[, 2], n = nobs(m)) }

# A1. the 2023-24 fall
g <- f[year %in% 2023:2024]; g[, `:=`(y24 = as.numeric(year == 2024))]
g[, `:=`(i24 = interstate * y24, on24 = present * y24)]
for (v in c(5, 1, 9)) { d <- copy(g); d[supp == TRUE, deaths := v]
  add("A1 fall 2023-24", paste0("density, fill ", v), fepois(as.formula(paste("deaths ~ i24 | fips + sy + uy +", D)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE), "i24")
  add("A1 fall 2023-24", paste0("any interstate, fill ", v), fepois(as.formula(paste("deaths ~ on24 | fips + sy + uy +", D)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE), "on24") }
w <- dcast(g[supp == FALSE], fips + st + urbrur + interstate + present + econ_distress + rx_log + ntl + urban + density ~ year, value.var = "deaths")
setnames(w, c("2023", "2024"), c("d23", "d24")); w <- w[!is.na(d23) & !is.na(d24) & d23 >= 20 & d24 > 0]
w[, dl := log(d24 / d23)]
add("A1 fall 2023-24", "log change, counties with 20 or more deaths in 2023: density", feols(dl ~ interstate + econ_distress + rx_log + ntl + urban + density | st + urbrur, w, cluster = ~st, notes = FALSE), "interstate")
add("A1 fall 2023-24", "log change, counties with 20 or more deaths in 2023: any interstate", feols(dl ~ present + econ_distress + rx_log + ntl + urban + density | st + urbrur, w, cluster = ~st, notes = FALSE), "present")

# A4. the step at the edge, all states and without the six least certain dates
for (drop in c(FALSE, TRUE)) for (v in c(5, 1, 9)) { d <- copy(if (drop) f[sd <= 1] else f); d[supp == TRUE, deaths := v]
  add("A4 step", paste0(if (drop) "without six states" else "all states", ", fill ", v),
      fepois(as.formula(paste("deaths ~ onn + nrh + mp + cp | fips + sy + uy +", D)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE), c("onn", "nrh")) }

# A5. the gap before fentanyl: all drug deaths, 2010-2013, cross-section within states
u <- fread(a[2], colClasses = c(fips = "integer", deaths = "character"))[population != "Missing" & as.integer(year) %in% 2010:2013]
u <- u[, .(fips, supp = deaths == "Suppressed", deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))]
for (v in c(5, 1, 9)) { d <- copy(u); d[supp == TRUE, deaths := v]
  d <- merge(d[, .(deaths = sum(deaths), wpop = sum(wpop)), by = fips], base, by = "fips")[wpop > 0]
  add("A5 gap 2010-13", paste0("population only, fill ", v), fepois(deaths ~ interstate | st, d, offset = ~log(wpop), cluster = ~st, notes = FALSE), "interstate")
  add("A5 gap 2010-13", paste0("urban-rural class, distress, prescribing, fill ", v), fepois(deaths ~ interstate + econ_distress + rx_log | st + urbrur, d, offset = ~log(wpop), cluster = ~st, notes = FALSE), "interstate")
  add("A5 gap 2010-13", paste0("all controls, fill ", v), fepois(deaths ~ interstate + econ_distress + rx_log + ntl + urban + density | st + urbrur, d, offset = ~log(wpop), cluster = ~st, notes = FALSE), "interstate") }
out <- rbindlist(out); fwrite(out, a[3]); print(out, digits = 3, nrows = 200)
cat("A1 log-change sample:", nrow(w), "counties\n")
