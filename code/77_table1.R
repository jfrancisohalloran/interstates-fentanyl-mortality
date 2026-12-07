# Table 1 of the paper (PAPER_OUTLINE.md): the three channels under the final specification and its main
# robustness variants, on one sample. Specification as in 65_model_residuals.R and 60_channel_timing.R: 2010-2024
# WONDER synthetic-opioid deaths, section 14 arrival dates, Poisson with county + state x year + urban-rural x year
# FE, interstate, mail and courier x post, SEs clustered by state.
# Variants: main (controls D, suppressed cells = 5); suppressed = 1 and 9; controls C; 2010-2019; and (added 2026-11-03 for the window decision)
# 2010-2020 at suppressed = 5, 1 and 9.
# Writes OUT_CSV (estimates only). TABLE1_OUTCOME=heroin fits the same model to heroin deaths (T40.1; section 34), and
# TABLE1_OUTCOME=heroin_nofent to heroin deaths without fentanyl, T40.1 minus T40.1 AND T40.4, under section 21's interval
# rules: a suppressed cell is [1, 9], the difference's bounds are [max(0, lo - min(and_hi, hi)), max(0, hi - and_lo)],
# and the main fill is their midpoint ("fill1" and "fill9" take the lower and upper bounds).
# Usage: Rscript 77_table1.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"   # section 33a: ds-core v5 half-year dates (arr_p1_persist)
arr_read <- function(I, keep_state = FALSE) {
  a <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, state, arrival = arr_share1)]
  if (HY) { hf <- Sys.getenv("ARRIVAL_FILE", file.path(I, "arrival_halfyear.csv"))   # ARRIVAL_FILE: one set of drawn dates (88)
    if (!nzchar(Sys.getenv("ARRIVAL_FILE"))) stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
    h <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist, sd = arr_p1_persist_sd)]
    if (nzchar(Sys.getenv("ARRIVAL_DROP_SD"))) h <- h[sd <= 1]   # sensitivity: drop the six states with SD above a year
    a <- merge(a[, .(st, state)], h[, .(st, arrival)], by = "st") }
  if (keep_state) a else a[, .(st, arrival)] }
arr <- arr_read(I)
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
NF <- Sys.getenv("TABLE1_OUTCOME") == "heroin_nofent"
OUTF <- if (Sys.getenv("TABLE1_OUTCOME") %in% c("heroin", "heroin_nofent")) c("wonder_mcd_heroin_t401.tsv", "wonder_sr_heroin_2018_2024.tsv") else
  c("wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv")
f <- rbind(rd(OUTF[1], 2010:2017), rd(OUTF[2], 2018:2024))
if (NF) { q <- rbind(rd("wonder_mcd_heroin_and_fent_t401_x_t404.tsv", 2010:2017), rd("wonder_sr_heroin_and_fent_2018_2024.tsv", 2018:2024))
  f <- merge(f, q[, .(fips, year, q_supp = supp, q = deaths)], by = c("fips", "year"))
  f[, `:=`(r_lo = fifelse(supp, 1, deaths), r_hi = fifelse(supp, 9, deaths), q_lo = fifelse(q_supp, 1, q), q_hi = fifelse(q_supp, 9, q))]
  f[, `:=`(lo = pmax(0, r_lo - pmin(q_hi, r_hi)), hi = pmax(0, r_hi - q_lo))]
  f[, `:=`(supp = lo < hi, deaths = (lo + hi) / 2)] }
f <- merge(merge(f, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
V <- list(main = list(ctl = "D", v = 5, to = 2024), fill1 = list(ctl = "D", v = 1, to = 2024), fill9 = list(ctl = "D", v = 9, to = 2024),
          controls_C = list(ctl = "C", v = 5, to = 2024), to2019 = list(ctl = "D", v = 5, to = 2019),
          to2020 = list(ctl = "D", v = 5, to = 2020), fill1_to2020 = list(ctl = "D", v = 1, to = 2020), fill9_to2020 = list(ctl = "D", v = 9, to = 2020))
out <- rbindlist(lapply(names(V), function(vn) { s <- V[[vn]]; d <- copy(f[year <= s$to])
  if (!NF) d[supp == TRUE, deaths := s$v] else if (s$v != 5) d[, deaths := if (s$v == 1) lo else hi]
  m <- fepois(as.formula(paste("deaths ~ ip + mp + cp | fips + sy + uy +", SL[[s$ctl]])), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); data.table(variant = vn, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m)) }))
fwrite(out, a[2])
print(dcast(out, variant ~ term, value.var = c("b", "se")), digits = 3)
