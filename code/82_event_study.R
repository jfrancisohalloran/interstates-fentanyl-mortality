# An event study of connectivity by years since the state's
# fentanyl arrival. Table 1's specification otherwise: 2010-2024 WONDER synthetic-opioid deaths, section 14 arrival
# dates, Poisson with county + state x year + urban-rural x year FE, year slopes on controls D, SEs clustered by
# state. Interstate, mail and courier density each x event-time bin: -5 (5 or more years before), -4, -3, -2,
# [-1 reference], 0, 1, 2, 3, 4, 5 (5 or more after).
# Summaries per exposure: pre = mean of bins -5..-2 (a pre-trend); post = mean of bins 0..5; late - early = bin 5
# minus the mean of bins 0..2 (positive if the gap builds, as when connected counties climb higher; negative if it
# closes, as when they are ahead and the rest catch up).
# Variants: main (suppressed = 5), fill1, fill9, 2010-2020.
# Writes OUT_DIR/event_study.csv (every coefficient) and event_study_summary.csv.
# Usage: Rscript 82_event_study.R IN_DIR OUT_DIR
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; O <- a[2]; dir.create(O, showWarnings = FALSE, recursive = TRUE)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"   # half-year arrival dates (arr_p1_persist)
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
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), kb = pmin(pmax(as.integer(round(year - arrival)), -5L), 5L))]
SL <- "year[econ_distress, rx_log, ntl, urban, density]"
RHS <- "i(kb, interstate, ref = -1) + i(kb, mail_near, ref = -1) + i(kb, courier, ref = -1)"
V <- list(main = list(v = 5, to = 2024), fill1 = list(v = 1, to = 2024), fill9 = list(v = 9, to = 2024), to2020 = list(v = 5, to = 2020))
B <- list(); S <- list()
for (vn in names(V)) { s <- V[[vn]]; d <- copy(f[year <= s$to]); d[supp == TRUE, deaths := s$v]
  m <- fepois(as.formula(paste("deaths ~", RHS, "| fips + sy + uy +", SL)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); B[[vn]] <- data.table(variant = vn, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m))
  for (x in c("interstate", "mail_near", "courier")) {
    nm <- function(k) sprintf("kb::%d:%s", k, x)
    W <- list(pre = setNames(rep(1 / 4, 4), nm(-5:-2)), post = setNames(rep(1 / 6, 6), nm(0:5)),
              late_minus_early = setNames(c(1, rep(-1 / 3, 3)), nm(c(5, 0:2))))
    for (w in names(W)) { ww <- W[[w]][names(W[[w]]) %in% names(coef(m))]
      S[[length(S) + 1]] <- data.table(variant = vn, exposure = x, stat = w, b = sum(ww * coef(m)[names(ww)]),
                                       se = sqrt(drop(t(ww) %*% vcov(m)[names(ww), names(ww)] %*% ww)), k_used = length(ww)) } } }
B <- rbindlist(B); S <- rbindlist(S)[, z := b / se]
fwrite(B, file.path(O, "event_study.csv")); fwrite(S, file.path(O, "event_study_summary.csv"))
print(dcast(B[grepl("interstate", term)], term ~ variant, value.var = "b"), digits = 3)
print(S, digits = 3)
