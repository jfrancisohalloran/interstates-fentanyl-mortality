# Puts NFLIS's half-year counts together as the state series that arrival_halfyear.R reads.
# Input, in EXTRACT_DIR: fentanyl_state_halfyear.csv (st_fips, state, year, half, fent_category_reports, fent_named_reports)
#   and top50_state_halfyear.csv (st_fips, state, year, half, top50_reports), each summed from the query system's result to
#   state and half-year. README.txt gives the queries.
# Output: one row per location and half-year with a report on the 50-drug list: st_fips, state, year, half, fent (reports in
#   the "Fentanyl and Fentanyl-related" category, 0 where the query returned none), fent_named (substances named fentanyl)
#   and denom (reports of the 50 drugs). Every location is kept, territories and an unknown state (st_fips 0) included;
#   arrival_halfyear.R keeps the 50 states and DC.
# Usage: Rscript code/nflis_halfyear_series.R EXTRACT_DIR OUT_CSV
suppressMessages(library(data.table))
a <- commandArgs(TRUE)
f <- fread(file.path(a[1], "fentanyl_state_halfyear.csv")); d <- fread(file.path(a[1], "top50_state_halfyear.csv"))
k <- c("st_fips", "year", "half")
stopifnot(!anyDuplicated(f, by = k), !anyDuplicated(d, by = k), nrow(f[!d, on = k]) == 0)
x <- merge(d, f, by = c(k, "state"), all.x = TRUE)
x[is.na(fent_category_reports), `:=`(fent_category_reports = 0L, fent_named_reports = 0L)]
out <- x[, .(st_fips, state, year, half, fent = fent_category_reports, fent_named = fent_named_reports, denom = top50_reports)]
setorder(out, st_fips, year, half)
fwrite(out, a[2], eol = "\n")   # the same line endings on every system
cat(nrow(out), "rows,", uniqueN(out$st_fips), "locations,", out[, paste(min(year), "to", max(year))], "\n")
