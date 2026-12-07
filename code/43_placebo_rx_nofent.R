# Cleaner prescription placebo (report section 21; predictions PL1-PL2 in 21a).
# rx_nf = prescription-opioid overdose deaths without fentanyl
#       = deaths with T40.2/T40.3 minus deaths with (T40.2/T40.3) AND T40.4.
# Suppressed cells (1-9) become intervals; the main fill is the midpoint, bounds at the ends.
# Same model as section 17: 2010-2024 panel, section 14 arrival dates, Poisson with county +
# state x year + urban-rural x year FE, controls C and D, SEs clustered by state.
# Usage: Rscript 43_placebo_rx_nofent.R OUT_DIR
suppressMessages({library(data.table); library(fixest)})
O <- commandArgs(TRUE)[1]
base <- unique(fread(file.path(O, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(O, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
arr <- fread(file.path(O, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
rd <- function(file, yrs) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), deaths, wpop = suppressWarnings(as.numeric(population)))] }
both <- function(f1, f2) rbind(rd(f1, 2010:2017), rd(f2, 2018:2024))
syn <- both("wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv")
rx  <- both("wonder_mcd_rx_t402_t403.tsv", "wonder_sr_rx_2018_2024.tsv")
rxf <- both("wonder_mcd_rx_and_fent_t402t403_x_t404.tsv", "wonder_sr_rx_and_fent_2018_2024.tsv")
# interval [lo, hi] for a WONDER cell: shown count, 0, or suppressed (1-9)
lo <- function(d) fifelse(d == "Suppressed", 1, suppressWarnings(as.numeric(d)))
hi <- function(d) fifelse(d == "Suppressed", 9, suppressWarnings(as.numeric(d)))
x <- merge(rx[, .(fips, year, wpop, r = deaths)], rxf[, .(fips, year, q = deaths)], by = c("fips", "year"))
x[, `:=`(r_lo = lo(r), r_hi = hi(r), q_lo = lo(q), q_hi = hi(q))]
stopifnot(nrow(x) == nrow(rx), x[, all(q_lo <= r_hi, na.rm = TRUE)])
# rx_nf bounds; rx_f can't exceed rx, and rx_nf can't be negative
x[, `:=`(nf_lo = pmax(0, r_lo - pmin(q_hi, r_hi)), nf_hi = pmax(0, r_hi - q_lo))]
x[r_lo == r_hi & q_lo == q_hi, nf_lo := r_lo - q_lo]
cat("rx_nf cells: exact", x[nf_lo == nf_hi, .N], "| interval", x[nf_lo < nf_hi, .N],
    "| share of rx deaths (shown cells) involving fentanyl by year:\n")
print(x[r_lo == r_hi & q_lo == q_hi & r_lo > 0, .(rx = sum(r_lo), with_fent = sum(q_lo), pct = round(100 * sum(q_lo) / sum(r_lo), 1)), by = year][order(year)])

long <- rbind(
  syn[, .(fips, year, wpop, outcome = "synthetic", fill = "5", deaths = fifelse(deaths == "Suppressed", 5, suppressWarnings(as.numeric(deaths))))],
  rx[, .(fips, year, wpop, outcome = "prescription", fill = "5", deaths = fifelse(deaths == "Suppressed", 5, suppressWarnings(as.numeric(deaths))))],
  rxf[, .(fips, year, wpop, outcome = "rx_with_fent", fill = "5", deaths = fifelse(deaths == "Suppressed", 5, suppressWarnings(as.numeric(deaths))))],
  x[, .(fips, year, wpop, outcome = "rx_no_fent", fill = "mid", deaths = (nf_lo + nf_hi) / 2)],
  x[, .(fips, year, wpop, outcome = "rx_no_fent", fill = "lo", deaths = nf_lo)],
  x[, .(fips, year, wpop, outcome = "rx_no_fent", fill = "hi", deaths = nf_hi)])
f <- merge(merge(long, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = as.integer(year >= arrival),
         phase = fifelse(year < arrival, "pre", fifelse(year - arrival <= 2, "early", fifelse(year - arrival <= 5, "middle", "late"))))]
SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
fit <- function(rhs, d, ctl) fepois(as.formula(paste("deaths ~", rhs, "| fips + sy + uy +", SL[[ctl]])), d,
                                    offset = ~log(wpop), cluster = ~st, notes = FALSE)
tid <- function(m, ...) { ct <- coeftable(m); data.table(..., term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4]) }
star <- function(b, se, p) sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))
pooled <- "interstate:post + mail_near:post + courier:post"
phases <- "i(phase, interstate, ref = 'pre') + i(phase, mail_near, ref = 'pre') + i(phase, courier, ref = 'pre')"
cells <- unique(f[, .(outcome, fill)])
R <- rbindlist(lapply(seq_len(nrow(cells)), function(i) rbindlist(lapply(c("C", "D"), function(ctl) {
  d <- f[outcome == cells$outcome[i] & fill == cells$fill[i]]
  rbind(tid(fit(pooled, d, ctl), outcome = cells$outcome[i], fill = cells$fill[i], controls = ctl, spec = "pooled"),
        tid(fit(phases, d, ctl), outcome = cells$outcome[i], fill = cells$fill[i], controls = ctl, spec = "phases")) }))))
R[, est := star(b, se, p)]
fwrite(R, file.path(O, "placebo_rx_nofent.csv"))
cat("\n== Pooled post-arrival effects (log rate ratio per SD) ==\n")
print(dcast(R[spec == "pooled"], outcome + fill ~ controls + term, value.var = "est"))
cat("\n== Phases, controls D ==\n")
print(dcast(R[spec == "phases" & controls == "D" & fill %in% c("5", "mid")], term ~ outcome, value.var = "est"))

# PL1 stacked test: synthetic minus rx_nf (drug-specific FE and slopes), rx_nf at each fill
S <- rbindlist(lapply(c("mid", "lo", "hi"), function(fl) rbindlist(lapply(c("C", "D"), function(ctl) {
  st <- rbind(f[outcome == "synthetic"], f[outcome == "rx_no_fent" & fill == fl])[, syn := as.integer(outcome == "synthetic")]
  m <- fepois(as.formula(paste("deaths ~ interstate:post + mail_near:post + courier:post + interstate:post:syn + mail_near:post:syn + courier:post:syn |",
                               paste0("fips^outcome + sy^outcome + uy^outcome + outcome^", SL[[ctl]]))),
              st, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  tid(m, rx_nf_fill = fl, controls = ctl) }))))
S[, `:=`(est = star(b, se, p), z = b / se)]
fwrite(S, file.path(O, "placebo_rx_nofent_stacked.csv"))
cat("\n== Stacked: rx_nf baseline and synthetic-minus-rx_nf difference (one-sided p for difference = p/2 when b > 0) ==\n")
print(dcast(S, term ~ controls + rx_nf_fill, value.var = "est"))
