# Build one analysis frame per outcome: WONDER county-year counts joined to the panel
# covariates, arrival timing, and all county measures (standardised).
# Used by 22 (censored MI), 23 (multiverse) and 25 (map).
# Usage: Rscript 21_frame.R OUT_DIR
suppressMessages(library(data.table))
O <- commandArgs(TRUE)[1]
z <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
files <- c(all_overdose = "wonder_ucd_od_county_year.tsv", synthetic = "wonder_mcd_synth_t404.tsv",
           prescription = "wonder_mcd_rx_t402_t403.tsv", heroin = "wonder_mcd_heroin_t401.tsv")
w <- rbindlist(lapply(names(files), function(g) {
  x <- fread(file.path(O, files[[g]]), colClasses = c(fips = "integer"))[population != "Missing"]
  x[, .(fips, year = as.integer(year), outcome = g, supp = deaths == "Suppressed",
        deaths = suppressWarnings(as.numeric(deaths)), wpop = as.numeric(population))] }))
p <- fread(file.path(O, "panel.csv"))[year <= 2020,
  .(fips, year, st, sy, uy, urbrur, econ_distress, rx_log, arrival, interstate, rail, f1_border_flow, f3_gravity_btw)]
r <- fread(file.path(O, "rail_measures.csv"))[, .(fips, rail_freight = z(log1p(rail_freight_only_density)),
  rail_amtrak = z(log1p(rail_amtrak_density)), rail_inactive = z(log1p(rail_inactive_density)), f1r = z(log1p(f1r_flow_2400)))]
cb <- fread(file.path(O, "cbp_transport.csv"))[, .(fips, courier = z(log1p(courier_share)),
  truck = z(log1p(truck_share)), warehouse = z(log1p(warehouse_share)))]
ma <- fread(file.path(O, "market_access.csv"))[, .(fips, ma60 = z(log(market_access_60)),
  ma180 = z(log(market_access_180)), ma540 = z(log(market_access_540)),
  hub_near = -z(log1p(tt_express_hub)), mail_near = -z(log1p(tt_mail_facility)))]
f <- Reduce(function(a, b) merge(a, b, by = "fips"), list(p, r, cb, ma))
nl <- file.path(O, "urban_measures.csv")
if (file.exists(nl)) f <- merge(f, fread(nl), by = "fips", all.x = TRUE)
f <- merge(f, w, by = c("fips", "year"))
f[, `:=`(post = as.integer(year >= arrival), k = pmin(pmax(year - arrival, -4L), 5L))]
fwrite(f, file.path(O, "frame.csv"))
cat(nrow(f), "rows;", uniqueN(f$fips), "counties;", paste(unique(f$outcome), collapse = ", "), "\n")
