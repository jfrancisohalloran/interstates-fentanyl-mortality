# Section 34's item 3(b): within each state, do the counties with an interstate show fentanyl's rise before the counties
# without one, and how well does each group's signal forecast the labs' dating? A group's pooled synthetic-opioid (T40.4) death
# rate counts suppressed cells as FILL (1, their lower bound; 3 as a
# sensitivity: the midpoint, 5, inflates the pooled rate of a group of small counties several-fold).
# Signal year: the first year the pooled rate reaches a threshold, either absolute (TH per 100,000: "abs3") or relative
# to the group's own peak over 2010-2024 (TH x the peak: "rel50"). The relative signal times the rise without its
# height, so a deeper epidemic in the connected counties doesn't move it; the absolute one is what a monitor could use.
# States where either group has no counties, never signals or signals in 2010 (already past it) are left out (n_states).
# Groups: any interstate or none; and ("_adj") size-adjusted, the counties above their state's median of interstate density
# residualised on log population (2013) within the state, against those below, so that size alone can't make one first.
#   Eb2 = mean within-state signal(rest) - signal(connected): > 0 if the connected counties rise first.
#   Leaving one state out, the median offset of the other states turns a predictor into a forecast of a target:
#   Eb1 = MAE(arrival from rest) - MAE(arrival from connected): > 0 if the connected counties forecast the labs' date better;
#   Eb3 = MAE(rest from arrival) - MAE(rest from connected): > 0 if they forecast the rest of the state's rise better than
#   the labs' date does. lead = mean(arrival - signal(connected)): > 0 if they cross before the labs' date.
# Writes OUT_CSV. Usage: Rscript 89_early_warning.R IN_DIR OUT_CSV   (ARRIVAL_CLOCK=halfyear for the shared clock;
#   ARRIVAL_FILE swaps in other dates, as 80's simulation does with dates carrying 2A's dating error)
suppressMessages(library(data.table))
a <- commandArgs(TRUE); I <- a[1]
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"   # section 33a: ds-core v5 half-year dates (arr_p1_persist)
arr_read <- function(I, keep_state = FALSE) {
  a <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, state, arrival = arr_share1)]
  if (HY) { hf <- Sys.getenv("ARRIVAL_FILE", file.path(I, "arrival_halfyear.csv"))
    if (!nzchar(Sys.getenv("ARRIVAL_FILE"))) stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
    h <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist)]
    a <- merge(a[, .(st, state)], h, by = "st") }
  if (keep_state) a else a[, .(st, arrival)] }
arr <- arr_read(I)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, interstate)])
base[, grp := fifelse(interstate > min(interstate) + 1e-9, "connected", "rest")]   # any interstate, or none
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
base <- merge(base, f[year == 2013 & wpop > 0, .(fips, lpop = log(wpop))], by = "fips")
base[, adj := { r <- if (.N > 2) residuals(lm(interstate ~ lpop)) else rep(0, .N); fifelse(r > median(r), "connected", "rest") }, by = st]
f <- merge(f, base, by = "fips")[wpop > 0 & (supp | !is.na(deaths))]
V <- data.table(rule = c("abs", "abs", "abs", "abs", "rel", "rel", "rel", "rel", "rel"), th = c(3, 2, 5, 3, .5, .25, .5, .25, .5),
                fill = c(1, 1, 1, 3, 1, 1, 3, 1, 1), by = c(rep("grp", 7), "adj", "adj"))
out <- rbindlist(lapply(seq_len(nrow(V)), function(k) { v <- V[k]
  lab <- sprintf("%s%g_fill%g%s", v$rule, if (v$rule == "rel") 100 * v$th else v$th, v$fill, if (v$by == "adj") "_adj" else "")
  p <- f[, .(rate = sum(fifelse(supp, v$fill, deaths)) / sum(wpop) * 1e5), by = .(st, grp = get(v$by), year)]
  if (v$rule == "rel") p[, rate := rate / max(rate), by = .(st, grp)]
  w <- dcast(p[rate >= v$th, .(signal = min(year)), by = .(st, grp)], st ~ grp, value.var = "signal")
  if (!all(c("connected", "rest") %in% names(w))) return(data.table(variant = lab, n_states = 0))
  w <- merge(w, arr, by = "st")[!is.na(connected) & !is.na(rest) & connected > 2010 & rest > 2010]
  loso <- function(x, y) mean(vapply(seq_len(nrow(w)), function(i)
    abs(w[[x]][i] + median(w[[y]][-i] - w[[x]][-i]) - w[[y]][i]), numeric(1)))
  data.table(variant = lab, n_states = nrow(w), Eb2 = mean(w$rest - w$connected),
             mae_arr_conn = loso("connected", "arrival"), mae_arr_rest = loso("rest", "arrival"),
             Eb1 = loso("rest", "arrival") - loso("connected", "arrival"),
             mae_rest_conn = loso("connected", "rest"), mae_rest_arr = loso("arrival", "rest"),
             Eb3 = loso("arrival", "rest") - loso("connected", "rest"), lead = mean(w$arrival - w$connected)) }), fill = TRUE)
fwrite(out, a[2]); print(out, digits = 3)
