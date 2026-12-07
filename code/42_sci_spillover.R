# Social-network spillover control (the main threat in the literature check: Cutler and
# Donahoe 2024; Maeckle and Ruenzi 2026).
# Social exposure: S_it = sum_{j != i} w_ij * r_j,t-1, with w_ij = SCI_ij / sum_{j != i} SCI_ij
# (Meta Social Connectedness Index, county pairs, HDX "us_counties.csv") and r the
# synthetic-opioid death rate per 100k (suppressed cells = 5). Spatial exposure: mean
# rate of queen-contiguous neighbours in t-1. Both enter as controls (log1p) in the
# phase model (section 14 arrival dates, 2011-2024, county + state x year +
# urban-rural x year FE, controls C and D). They are conservative controls: if
# connectivity speeds spread through either network, they absorb part of the true effect.
# Usage: Rscript 42_sci_spillover.R OUT_DIR SCI_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); O <- a[1]
base <- unique(fread(file.path(O, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(O, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
arr <- fread(file.path(O, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
rd <- function(file, yrs, g) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), outcome = g, supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = as.numeric(population))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017, "synthetic"), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024, "synthetic"),
           rd("wonder_mcd_rx_t402_t403.tsv", 2010:2017, "prescription"), rd("wonder_sr_rx_2018_2024.tsv", 2018:2024, "prescription"))
w[supp == TRUE, deaths := 5]
f <- merge(merge(w, base, by = "fips")[wpop > 0], arr, by = "st")
ids <- sort(unique(base$fips)); n <- length(ids)

# synthetic-opioid rate matrix, counties x years 2010-2024
rt <- dcast(f[outcome == "synthetic", .(fips, year, r = deaths / wpop * 1e5)], fips ~ year, value.var = "r")
rt <- rt[match(ids, fips)]; Rm <- as.matrix(rt[, -1]); Rm[is.na(Rm)] <- 0
# SCI weights
sci <- fread(a[2], select = c("user_region", "friend_region", "scaled_sci"))
sci <- sci[user_region %in% ids & friend_region %in% ids & user_region != friend_region]
Wm <- matrix(0, n, n); Wm[cbind(match(sci$user_region, ids), match(sci$friend_region, ids))] <- sci$scaled_sci
Wm <- Wm / rowSums(Wm)
cat("SCI pairs used:", nrow(sci), "| counties with SCI weights:", sum(is.finite(rowSums(Wm))), "of", n, "\n")
# queen-neighbour weights
nb <- fread(file.path(O, "neighbours_queen.csv"))[i %in% ids & j %in% ids]
Nm <- matrix(0, n, n); Nm[cbind(match(nb$i, ids), match(nb$j, ids))] <- 1
Nm <- Nm / pmax(rowSums(Nm), 1)
yrs <- as.integer(colnames(Rm))
S <- Wm %*% Rm; G <- Nm %*% Rm                     # exposure in year t from rates in year t
lagdt <- function(M, nm) data.table(fips = rep(ids, length(yrs)), year = rep(yrs + 1L, each = n), v = log1p(as.vector(M)))[, setnames(.SD, "v", nm)]
f <- merge(f, lagdt(S, "sci_lag"), by = c("fips", "year"))
f <- merge(f, lagdt(G, "nbr_lag"), by = c("fips", "year"))
f <- f[year >= 2011]
cat("corr(sci_lag, nbr_lag) =", round(cor(f$sci_lag, f$nbr_lag), 3), "\n")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year),
         phase = fifelse(year < arrival, "pre", fifelse(year - arrival <= 2, "early", fifelse(year - arrival <= 5, "middle", "late"))))]
SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
ph <- "i(phase, interstate, ref = 'pre') + i(phase, mail_near, ref = 'pre') + i(phase, courier, ref = 'pre')"
specs <- c(none = ph, spatial = paste(ph, "+ nbr_lag"), social = paste(ph, "+ sci_lag"), both = paste(ph, "+ nbr_lag + sci_lag"))
R <- rbindlist(lapply(c("synthetic", "prescription"), function(g) rbindlist(lapply(c("C", "D"), function(ctl)
  rbindlist(lapply(names(specs), function(sp) {
    m <- fepois(as.formula(paste("deaths ~", specs[[sp]], "| fips + sy + uy +", SL[[ctl]])), f[outcome == g],
                offset = ~log(wpop), cluster = ~st, notes = FALSE)
    ct <- coeftable(m); data.table(outcome = g, controls = ctl, spec = sp, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4])
  }))))))
fwrite(R, file.path(O, "sci_spillover.csv"))
R[, est := sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))]
R[, term := sub("phase::", "", term)]
for (ctl in c("C", "D")) {
  cat(sprintf("\n== Synthetic-opioid deaths, controls %s: connectivity by phase, with spillover controls ==\n", ctl))
  print(dcast(R[outcome == "synthetic" & controls == ctl], term ~ spec, value.var = "est"))
}
cat("\n== Prescription (placebo), D: spillover terms ==\n"); print(R[outcome == "prescription" & controls == "D" & grepl("lag", term), .(spec, term, est)])
