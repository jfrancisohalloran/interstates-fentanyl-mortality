# The urban gradient for 80_validate_table1.R's nullurb worlds: a Poisson regression of each county's synthetic-opioid deaths
# in 2021-23 (WONDER, suppressed cells set to FILL, default 5) on night lights, urban share, population density and log
# population (z-scored, as 80's zpop), with state effects and log population as offset, and no interstate term. The
# coefficients become the true plateau's gradient in worlds where connectivity has no effect.
# Writes OUT_CSV (term, b, se): only four coefficients, no county values.
# Usage: Rscript 220_urban_gradient.R IN_DIR OUT_CSV [FILL]
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; FILL <- if (length(a) > 2) as.numeric(a[3]) else 5
fr <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, ntl, urban, density)])
x <- fread(file.path(I, "wonder_sr_synth_2018_2024.tsv"), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
x <- x[as.integer(year) %in% 2021:2023, .(fips, year = as.integer(year), d = fifelse(deaths == "Suppressed", FILL, suppressWarnings(as.numeric(deaths))),
                                           pop = suppressWarnings(as.numeric(population)))][pop > 0]
p13 <- rbind(fread(file.path(I, "wonder_mcd_synth_t404.tsv"), colClasses = c(fips = "integer", population = "character")))
p13 <- p13[as.integer(year) == 2013, .(fips, zpop = as.numeric(scale(log(suppressWarnings(as.numeric(population))))))]
c3 <- merge(merge(x[, .(d = sum(d), pop = sum(pop)), by = fips], fr, by = "fips"), p13, by = "fips")
m <- fepois(d ~ ntl + urban + density + zpop | st, c3, offset = ~log(pop), cluster = ~st, notes = FALSE)
ct <- coeftable(m)
out <- data.table(term = rownames(ct), b = ct[, 1], se = ct[, 2], fill = FILL, n = nobs(m))
fwrite(out, a[2]); print(out)
