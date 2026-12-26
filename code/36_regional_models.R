# Regional-market exposure models (section 15).
# Panel 2011-2024, CDC WONDER counts (bridged race 2011-17, single race 2018-24),
# Poisson with log population offset, suppressed cells = 5 (bounds 1 and 9 for R1-R2).
# Exposure terms are in percentage points of fentanyl share, so coefficients are log
# rate ratios per 1 percentage point.
# Usage: Rscript 36_regional_models.R OUT_DIR
suppressMessages({library(data.table); library(fixest)})
O <- commandArgs(TRUE)[1]
base <- unique(fread(file.path(O, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(O, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
ex <- fread(file.path(O, "regional_exposure.csv"))
sa <- fread(file.path(O, "arrival_dqs.csv"))[, .(st, state_arrival = arr_share1)]
rd <- function(file, yrs, g) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), outcome = g, supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = as.numeric(population))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2011:2017, "synthetic"), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024, "synthetic"),
           rd("wonder_mcd_rx_t402_t403.tsv", 2011:2017, "prescription"), rd("wonder_sr_rx_2018_2024.tsv", 2018:2024, "prescription"))
f <- merge(merge(merge(w, base, by = "fips")[wpop > 0], ex, by = c("fips", "year")), sa, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post_s = as.integer(year >= state_arrival),
         phase = fifelse(year < county_arrival, "pre", fifelse(year - county_arrival <= 2, "early",
                 fifelse(year - county_arrival <= 5, "middle", "late"))))]
cat("own-state market weight, median (10th pct): tau60", round(median(unique(f[, .(fips, wown60)])$wown60), 3),
    "| tau120", round(median(unique(f[, .(fips, wown120)])$wown120), 3), "| tau240", round(median(unique(f[, .(fips, wown240)])$wown240), 3), "\n")
SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
fill <- function(d, v) copy(d)[supp == TRUE, deaths := v]
fit <- function(rhs, fe, d, cl = ~st) fepois(as.formula(paste("deaths ~", rhs, "|", fe)), d, offset = ~log(wpop), cluster = cl, notes = FALSE)
tid <- function(m, ...) { ct <- coeftable(m); data.table(..., term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4]) }
star <- function(b, se, p) sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))
R <- list()
for (g in c("synthetic", "prescription")) for (ctl in c("C", "D")) for (v in c(5, if (g == "synthetic") c(1, 9))) {
  d <- fill(f[outcome == g], v)
  # R1: regional exposure vs own-state share, county + year FE
  for (tau in c(60, 120, 240))
    R[[length(R) + 1]] <- tid(fit(sprintf("E%d + own_share", tau), paste("fips + year + uy +", SL[[ctl]]), d),
                              test = "R1", tau = tau, outcome = g, controls = ctl, fill = v)
  # R2: cross-border exposure within state-year
  for (tau in c(60, 120, 240))
    R[[length(R) + 1]] <- tid(fit(sprintf("Eother%d", tau), paste("fips + sy + uy +", SL[[ctl]]), d),
                              test = "R2", tau = tau, outcome = g, controls = ctl, fill = v)
}
# R4: connectivity phases from county-specific arrival
ph <- "i(phase, interstate, ref = 'pre') + i(phase, mail_near, ref = 'pre') + i(phase, courier, ref = 'pre')"
for (g in c("synthetic", "prescription")) for (ctl in c("C", "D"))
  R[[length(R) + 1]] <- tid(fit(ph, paste("fips + sy + uy +", SL[[ctl]]), fill(f[outcome == g], 5)),
                            test = "R4", tau = 120, outcome = g, controls = ctl, fill = 5)
# R3: border pairs with regional exposure and own-state arrival
nb <- fread(file.path(O, "neighbours_queen.csv"))
stmap <- unique(f[, .(fips, st)])
nb <- merge(merge(nb, stmap[, .(i = fips, st_i = st)], by = "i"), stmap[, .(j = fips, st_j = st)], by = "j")
pairs <- unique(nb[st_i != st_j & i < j, .(i, j)])[, pair := .I]
stk <- rbind(merge(pairs[, .(pair, fips = i)], f, by = "fips", allow.cartesian = TRUE),
             merge(pairs[, .(pair, fips = j)], f, by = "fips", allow.cartesian = TRUE))
stk[, py := paste(pair, year)]
gap <- stk[outcome == "synthetic", .(gapE = diff(range(E120)), gapPost = diff(range(post_s))), by = .(pair, year)]
cat("border pairs: mean within-pair gap in E120 =", round(mean(gap$gapE), 2), "pp; pair-years where own-state arrival differs =",
    round(100 * mean(gap$gapPost > 0), 1), "%\n")
for (g in c("synthetic", "prescription")) for (ctl in c("C", "D"))
  R[[length(R) + 1]] <- tid(fit("E120 + post_s", paste("fips + py + uy +", SL[[ctl]]), fill(stk[outcome == g], 5), cl = ~st + pair),
                            test = "R3", tau = 120, outcome = g, controls = ctl, fill = 5)
R <- rbindlist(R); fwrite(R, file.path(O, "regional_models.csv"))
R[, est := star(b, se, p)]
cat("\n== R1: regional exposure vs own-state share (county + year FE), per 1 pp ==\n")
print(dcast(R[test == "R1"], outcome + controls + fill + tau ~ term, value.var = "est"))
cat("\n== R2: cross-border exposure within state-year ==\n")
print(dcast(R[test == "R2"], outcome + controls + fill ~ paste0("tau", tau), value.var = "est"))
cat("\n== R3: border pairs, regional exposure and own-state arrival ==\n")
print(dcast(R[test == "R3"], outcome + controls ~ term, value.var = "est"))
cat("\n== R4: connectivity phases from county-specific arrival ==\n")
print(dcast(R[test == "R4"], term ~ outcome + controls, value.var = "est"))
