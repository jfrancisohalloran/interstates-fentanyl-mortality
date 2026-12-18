# A check: the ports-of-entry control of 83_table1_extensions.R (E2) with the border-supply measure's ports
# weighted by heroin seized (NDIC's Southwest Border seizure supplement, January 2006 to March 2010) instead of personal
# vehicles 2013-15. Same model, same years, suppressed cells at 5. The measure comes from 214_poe_heroin_f1.py.
# Usage: Rscript 214_poe_heroin_table1.R IN_DIR F1_CSV GROWTH_CSV OUT_CSV      (ARRIVAL_CLOCK=halfyear for the paper's clock)
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density, f1_border_flow)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
h <- fread(a[2]); n0 <- nrow(base); base <- merge(base, h, by = "fips"); cat("counties:", n0, "with the new measure:", nrow(base), "\n")
cat("frame's measure against the rebuilt vehicle-weighted one, r =", cor(base$f1_border_flow, base$f1_vehicles_z), "\n")
cat("heroin-weighted against frame's, r =", cor(base$f1_border_flow, base$f1_heroin_z), "\n")
has_g <- file.exists(a[3])
if (has_g) { g <- fread(a[3])[, .(fips, growth)]; base <- merge(base, g, by = "fips", all.x = TRUE)
  base[, growth_z := as.numeric(scale(fifelse(is.na(growth), median(growth, na.rm = TRUE), growth)))] }
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"
arr <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
if (HY) { hf <- file.path(I, "arrival_halfyear.csv"); stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
  arr <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist)] }
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, bp = f1_border_flow * post, hp = f1_heroin_z * post)]
f[supp == TRUE, deaths := 5]
SL <- c(D = "year[econ_distress, rx_log, ntl, urban, density]", DG = "year[econ_distress, rx_log, ntl, urban, density, growth_z]")
out <- list()
for (sl in if (has_g) c("D", "DG") else "D") for (w in c("none", "bp", "hp")) {
  rhs <- paste("ip + mp + cp", if (w != "none") paste("+", w) else "")
  m <- fepois(as.formula(paste("deaths ~", rhs, "| fips + sy + uy +", SL[[sl]])), f, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m)
  out[[length(out) + 1]] <- data.table(controls = c(D = "main", DG = "with 2000-2010 growth")[[sl]],
    port_weights = c(none = "no port term", bp = "personal vehicles", hp = "heroin seized")[[w]],
    term = rownames(ct), b = ct[, 1], se = ct[, 2], z = ct[, 1] / ct[, 2], n = nobs(m)) }
out <- rbindlist(out); out[, clock := if (HY) "halfyear" else "annual"]
fwrite(out, a[4]); print(out[term %in% c("ip", "bp", "hp")], digits = 4)
