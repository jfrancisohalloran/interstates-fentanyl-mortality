# Table 1's model (77_table1.R) with a binned exposure in place of the linear term in interstate density: any interstate x
# post, plus the middle and top tercile of density among counties with one x post (so a1p is the lowest tercile against
# counties with none, and t2p, t3p are further steps). Suppressed cells set to 5, 1 and 9; the imputed version is
# 84_table1_mi.R with MI_SPEC=binned. Mail and courier terms as in 77.
# Writes OUT_CSV (estimates only, with the tercile cut points in the exposure's own z-units).
# Usage: [ARRIVAL_CLOCK=halfyear] Rscript 217_table1_binned.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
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
imin <- min(base$interstate); cut <- quantile(base$interstate[base$interstate > imin + 1e-9], c(1, 2) / 3)
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(a1p = (interstate > imin + 1e-9) * post, t2p = (interstate > cut[1]) * post, t3p = (interstate > cut[2]) * post,
         mp = mail_near * post, cp = courier * post)]
out <- rbindlist(lapply(c(5, 1, 9), function(v) { d <- copy(f)[supp == TRUE, deaths := v]
  m <- fepois(deaths ~ a1p + t2p + t3p + mp + cp | fips + sy + uy + year[econ_distress, rx_log, ntl, urban, density], d,
              offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); data.table(fill = v, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m)) }))
out[, `:=`(cut_t2 = cut[1], cut_t3 = cut[2], share_with_interstate = mean(base$interstate > imin + 1e-9))]
fwrite(out, a[2]); print(out, digits = 3)
