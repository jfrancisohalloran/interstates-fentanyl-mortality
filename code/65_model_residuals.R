# Pearson residuals of the main section 17 model, for the road-clustering check (section 29b, D).
# The model is 60_channel_timing.R's main variant: 2010-2024 WONDER synthetic-opioid deaths,
# section 14 arrival dates, Poisson with county + state x year + urban-rural x year FE, interstate, mail
# and courier x post, controls D, suppressed cells = 5. One model, light enough for a personal computer.
# Inputs: 57_mech_inputs.py (data/mechanism_inputs/). OUT_CSV holds fips, year, resid: keep it under data/
# (git-ignored), since it is built from the WONDER extracts.
# Usage: Rscript 65_model_residuals.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]

base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
arr <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = as.integer(year >= arrival))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
f[supp == TRUE, deaths := 5]

m <- fepois(deaths ~ ip + cp + mp | fips + sy + uy + year[econ_distress, rx_log, ntl, urban, density], f,
            offset = ~log(wpop), cluster = ~st, notes = FALSE)
print(coeftable(m), digits = 3)
u <- f[obs(m)][, resid := resid(m, type = "pearson")]
fwrite(u[, .(fips, year, resid)], a[2])
cat("county-years:", nrow(u), "| counties:", uniqueN(u$fips), "of", uniqueN(f$fips), "\n")
