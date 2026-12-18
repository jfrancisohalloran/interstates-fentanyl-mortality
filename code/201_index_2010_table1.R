# Economic distress measured in 2008-2012 instead of 2000. Table 1's main specification, as in 123_placebo_table1.R's
# "interstate (Table 1 main)": half-year clock, WONDER synthetic-opioid deaths 2010-2024, county + state x year + urban-rural x
# year effects, year slopes on the controls, interstate, mail-facility and courier terms x post, SEs clustered by state.
# Suppressed cells at 1, 5 and 9. The year slopes on distress use the 2000 index (frame.csv's econ_distress), the 2008-2012
# index, or both, which also holds the change between them. The 2008-2012 index (index_2010.csv) is the same first principal
# component of the same six measures, rebuilt from the American Community Survey's 2008-2012 summary files and SAIPE 2010 for
# the same 3,055 counties (both from the Census Bureau), with index_2000 the rebuilt 2000 index.
# Usage: Rscript 201_index_2010_table1.R IN_DIR INDEX_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
ix <- fread(a[2], colClasses = c(fips = "character"))[, .(fips = as.integer(fips), index_2000, index_2010)]
base <- merge(base, ix, by = "fips", all.x = TRUE)
cat(sprintf("counties %d, without the 2008-2012 index %d; r(rebuilt 2000 index, frame's distress) = %.4f; r(frame's distress, 2008-2012) = %.3f\n",
            nrow(base), base[is.na(index_2010), .N], base[, cor(index_2000, econ_distress, use = "complete.obs")],
            base[, cor(econ_distress, index_2010, use = "complete.obs")]))
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f0 <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f0 <- merge(merge(f0, base, by = "fips")[wpop > 0], h, by = "st")
f0[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f0[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
D <- c(`2000` = "year[econ_distress, rx_log, ntl, urban, density]",
       `2008-2012` = "year[index_2010, rx_log, ntl, urban, density]",
       both = "year[econ_distress, index_2010, rx_log, ntl, urban, density]")
out <- rbindlist(lapply(c(1, 5, 9), function(k) {
  f <- copy(f0)[supp == TRUE, deaths := k]
  rbindlist(lapply(names(D), function(v) {
    m <- fepois(as.formula(paste("deaths ~ ip + mp + cp | fips + sy + uy +", D[[v]])), f, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    ct <- coeftable(m)
    data.table(suppressed_at = k, index = v, term = rownames(ct), b = ct[, 1], se = ct[, 2], n = nobs(m)) }))
}))[, z := b / se]
fwrite(out, a[3]); print(out[term == "ip"], digits = 3)
