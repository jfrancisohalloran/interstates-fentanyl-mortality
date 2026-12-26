# Rebuilds fentanyl arrival dates from the NFLIS Public Data Query System and repeats the
# border check (P6) and the main models with them. The old dates are those that
# 07_nflis_state_year.R gives. Source: NFLIS-Drug Public DQS, queried 2026-10-27.
#   Base Drugs List, annual, submission date, 1/1/2011-12/31/2024, all 58 states/territories.
#   Numerator: NFLIS "Fentanyl and Fentanyl-related" category (122 substances,
#     incl. 4-ANPP precursors), plus a fentanyl-named-only version.
#   Denominator: the 50 most-reported base drugs nationally, 2011-2024 (94.0% of all
#     drug reports); the full list exceeds the DQS query limit.
# Arrival rules:
#   main: first year fentanyl share of reports >= 1%;  sensitivity: 0.5%, 2%;
#   old-style: first year fentanyl reports >= 1 per 100,000 residents.
# Tests: (1) border pairs: does own-state arrival raise deaths relative to the
# cross-border neighbour (P6, re-run)?  (2) main post-arrival models with the new dates.
# Usage: Rscript 34_arrival_dqs.R OUT_DIR DQS_DIR
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); O <- a[1]; Q <- a[2]
fen <- fread(file.path(Q, "fentanyl_state_year_2011_2024.csv"))
tot <- fread(file.path(Q, "top50_state_year_2011_2024.csv"))
rd <- function(file, yrs) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), outcome = NA_character_, supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = as.numeric(population))] }
pop <- rbind(rd("wonder_ucd_od_county_year.tsv", 2010:2017), rd("wonder_sr_od_2018_2024.tsv", 2018:2024))[
  , .(spop = sum(wpop, na.rm = TRUE)), by = .(st_fips = fips %/% 1000L, year)]
s <- merge(tot, fen, by = c("st_fips", "state", "year"), all.x = TRUE)
s[is.na(fent_category_reports), `:=`(fent_category_reports = 0, fent_named_reports = 0)]
s <- merge(s, pop, by = c("st_fips", "year"), all.x = TRUE)
s[, `:=`(share = fent_category_reports / top50_reports * 100, per100k = fent_category_reports / spop * 1e5)]
first <- function(y, ok) if (any(ok, na.rm = TRUE)) min(y[ok %in% TRUE]) else NA_integer_
arr <- s[st_fips <= 56, .(arr_share1 = first(year, share >= 1), arr_share05 = first(year, share >= 0.5),
                          arr_share2 = first(year, share >= 2), arr_pc1 = first(year, per100k >= 1)), by = .(st = st_fips, state)]
old <- unique(fread(file.path(O, "panel.csv"))[, .(st, arr_old = arrival)])
arr <- merge(arr, old, by = "st", all.x = TRUE)
fwrite(arr, file.path(O, "arrival_dqs.csv")); fwrite(s, file.path(O, "nflis_dqs_state_year.csv"))
cat("Arrival years, 48 states + DC (share >= 1%):\n"); print(arr[!is.na(arr_old), .N, by = arr_share1][order(arr_share1)])
cat("\nNew (share 1%) minus old (1 per 100k, 2011-17 FOIA data):\n"); print(arr[!is.na(arr_old), .N, by = .(diff = arr_share1 - arr_old)][order(diff)])
cat("\nNational fentanyl share of top-50 reports by year (%):\n")
print(s[st_fips <= 56, .(share = round(100 * sum(fent_category_reports) / sum(top50_reports), 2)), by = year][order(year)])

# ---- panel ---------------------------------------------------------------------------------
base <- unique(fread(file.path(O, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(O, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
rdo <- function(file, yrs, g) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), outcome = g, supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = as.numeric(population))] }
w <- rbind(rdo("wonder_mcd_synth_t404.tsv", 2010:2017, "synthetic"), rdo("wonder_sr_synth_2018_2024.tsv", 2018:2024, "synthetic"),
           rdo("wonder_mcd_rx_t402_t403.tsv", 2010:2017, "prescription"), rdo("wonder_sr_rx_2018_2024.tsv", 2018:2024, "prescription"))
f <- merge(merge(w, base, by = "fips")[wpop > 0], arr[, .(st, arr_share1, arr_share05, arr_share2, arr_pc1, arr_old)], by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year))]
SLOPES <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
fill5 <- function(d) copy(d)[supp == TRUE, deaths := 5]
star <- function(b, se, p) sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))
setpost <- function(d, rule) { d <- copy(d); d[, arrival := get(rule)]; d <- d[!is.na(arrival)]
  d[, `:=`(post = as.integer(year >= arrival), phase = fifelse(year < arrival, "pre", fifelse(year - arrival <= 2, "early",
           fifelse(year - arrival <= 5, "middle", "late"))))]; d }

# (1) border pairs, own-state arrival
nb <- fread(file.path(O, "neighbours_queen.csv"))
stmap <- unique(f[, .(fips, st)])
nb <- merge(merge(nb, stmap[, .(i = fips, st_i = st)], by = "i"), stmap[, .(j = fips, st_j = st)], by = "j")
pairs <- unique(nb[st_i != st_j & i < j, .(i, j)])[, pair := .I]
stk0 <- rbind(merge(pairs[, .(pair, fips = i)], f, by = "fips", allow.cartesian = TRUE),
              merge(pairs[, .(pair, fips = j)], f, by = "fips", allow.cartesian = TRUE))
stk0[, py := paste(pair, year)]
res <- list()
for (rule in c("arr_old", "arr_pc1", "arr_share05", "arr_share1", "arr_share2")) for (g in c("synthetic", "prescription")) for (ctl in c("C", "D")) {
  d <- fill5(setpost(stk0[outcome == g], rule))
  m <- fepois(as.formula(paste("deaths ~ post + interstate:post + mail_near:post + courier:post | fips + py + uy +", SLOPES[[ctl]])),
              d, offset = ~log(wpop), cluster = ~st + pair, notes = FALSE)
  ct <- coeftable(m); res[[length(res) + 1]] <- data.table(test = "border pairs", rule, outcome = g, controls = ctl,
                                                           term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4])
}
# (2) main models: phases after arrival, all counties
ph <- "i(phase, interstate, ref = 'pre') + i(phase, mail_near, ref = 'pre') + i(phase, courier, ref = 'pre')"
for (rule in c("arr_old", "arr_share1")) for (g in c("synthetic", "prescription")) for (ctl in c("C", "D")) {
  d <- fill5(setpost(f[outcome == g], rule))
  m <- fepois(as.formula(paste("deaths ~", ph, "| fips + sy + uy +", SLOPES[[ctl]])), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); res[[length(res) + 1]] <- data.table(test = "phases", rule, outcome = g, controls = ctl,
                                                           term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4])
}
R <- rbindlist(res); fwrite(R, file.path(O, "arrival_dqs_tests.csv"))
R[, est := star(b, se, p)]
cat("\n== Border pairs: own-state arrival (post) and connectivity x post, synthetic ==\n")
print(dcast(R[test == "border pairs" & outcome == "synthetic"], term + controls ~ rule, value.var = "est"))
cat("\n== Border pairs, prescription (placebo), post term ==\n")
print(dcast(R[test == "border pairs" & outcome == "prescription" & term == "post"], controls ~ rule, value.var = "est"))
cat("\n== Phases after arrival, synthetic: old vs new dates ==\n")
print(dcast(R[test == "phases" & outcome == "synthetic"], term ~ rule + controls, value.var = "est"))
