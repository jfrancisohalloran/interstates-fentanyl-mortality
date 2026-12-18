# Simulation checks, on synthetic data only, of three tests meant for exact county counts (V5, V6 and V7 below). Run by
# 80_validate_table1.R as model "nvss" on each replicate, with T1SIM_EXACT=1 so that the replicate's files hold exact counts,
# as the restricted-use NVSS files do. It can also be run on any folder with those files.
#
# What it computes, on exact counts, per replicate:
#   V5  D, the event study's late minus early contrast for interstate density: the coefficient five or more years after
#       arrival minus the mean of years 0 to 2 (82_event_study.R's model and bins). Also the mean of years -5 to -2 (V3).
#   V6  the onset hazard: onset is the first year at or after arrival with at least 10 deaths per 100,000 and at least 3
#       deaths, among counties with at least 20,000 people; complementary log-log hazard on interstate density, mail,
#       courier, controls D and log population, with state and year effects (58_mech_models.R's T1 plus log population).
#       Beside it, the same without the 3-death floor and without log population, to see what each does.
#   V7  take-off against a county's own peak: the date yearly deaths first reach Q of the county's largest yearly count,
#       interpolated between years as 127_timing_variance.py does, for Q = 25% and 50% and for counties whose peak is at
#       least P deaths, P = 4, 8, 12, 20, 40. Counties already past the line in 2010 are dropped. Within states, take-off on
#       interstate density and log population, standard errors clustered by state. The test passes when
#       b - 1.645 se lies above -0.22 years per SD.
#       The restricted files are monthly and these replicates are yearly, so this check is the coarser version of the test.
# Output: OUT_CSV with model-free rows (stat, variant, b, se, p, n). No counts.
# Usage: Rscript 233_nvss_checks.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; O <- a[2]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"
arr <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
if (HY) { hf <- Sys.getenv("ARRIVAL_FILE", file.path(I, "arrival_halfyear.csv"))
  if (!nzchar(Sys.getenv("ARRIVAL_FILE"))) stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
  arr <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist)] }
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), deaths = suppressWarnings(as.numeric(deaths)),
                                 wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
if (anyNA(f$deaths)) stop("233 needs exact counts: a cell is hidden. Run 80 with T1SIM_EXACT=1.")
f <- merge(merge(f, base, by = "fips")[wpop > 0], arr, by = "st")
R <- list(); add <- function(stat, variant, b, se, n) R[[length(R) + 1]] <<- data.table(stat = stat, variant = variant, b = b, se = se, p = pnorm(-b / se), n = n)

# V5 and V3: the event study on exact counts ---------------------------------------------------------------------------
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), kb = pmin(pmax(as.integer(round(year - arrival)), -5L), 5L))]
m <- tryCatch(fepois(deaths ~ i(kb, interstate, ref = -1) + i(kb, mail_near, ref = -1) + i(kb, courier, ref = -1) |
                       fips + sy + uy + year[econ_distress, rx_log, ntl, urban, density], f, offset = ~log(wpop), cluster = ~st, notes = FALSE),
              error = function(e) { cat("event study failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(m)) { nm <- function(k) sprintf("kb::%d:interstate", k)
  W <- list("V5 D late minus early" = setNames(c(1, rep(-1 / 3, 3)), nm(c(5, 0:2))), "V3 mean before arrival" = setNames(rep(1 / 4, 4), nm(-5:-2)),
            "event mean after arrival" = setNames(rep(1 / 6, 6), nm(0:5)))
  for (w in names(W)) { ww <- W[[w]]
    if (all(names(ww) %in% names(coef(m)))) add(w, "exact", sum(ww * coef(m)[names(ww)]), sqrt(drop(t(ww) %*% vcov(m)[names(ww), names(ww)] %*% ww)), nobs(m)) } }

# V6: onset at a fixed line ---------------------------------------------------------------------------------------------
cv <- unique(f[, .(fips, st, interstate, mail_near, courier, econ_distress, rx_log, ntl, urban, density)])
cv <- merge(cv, f[, .(lpop = log(mean(wpop)), pop = mean(wpop)), by = fips], by = "fips")
XD <- "interstate + mail_near + courier + econ_distress + rx_log + ntl + urban + density"
hazard <- function(floor3, big, lp, vn) {
  lo <- f[year >= floor(arrival)]
  on <- lo[deaths / wpop * 1e5 >= 10 & (!floor3 | deaths >= 3), .(onset = min(year)), by = fips]
  h <- merge(lo[, .(fips, year)], on, by = "fips", all.x = TRUE)[is.na(onset) | year <= onset]
  h <- merge(h[, event := as.integer(!is.na(onset) & year == onset)], cv, by = "fips")
  if (big) h <- h[pop >= 20000]
  mm <- tryCatch(feglm(as.formula(paste("event ~", XD, if (lp) "+ lpop", "| st + year")), h, family = binomial(link = "cloglog"), cluster = ~st, notes = FALSE),
                 error = function(e) NULL)
  if (!is.null(mm) && "interstate" %in% names(coef(mm))) add("V6 onset hazard, interstate", vn, coef(mm)[["interstate"]], se(mm)[["interstate"]], uniqueN(h$fips)) }
hazard(TRUE, TRUE, TRUE, "main: 3 deaths, 20,000 people, log population")
hazard(FALSE, TRUE, TRUE, "no 3-death floor")
hazard(TRUE, TRUE, FALSE, "no log population")
hazard(FALSE, FALSE, FALSE, "rate line alone, all counties")

# V7: take-off against the county's own peak ---------------------------------------------------------------------------
setkey(f, fips, year)
tk <- function(y, yr, q) {   # 127's take_off for one place: first year at or above q x peak, interpolated; NA if already there in the first year
  thr <- q * max(y); i <- which(y >= thr)[1]
  if (is.na(i) || i == 1) return(NA_real_)
  (yr[i - 1] + .5) + min(max((thr - y[i - 1]) / max(y[i] - y[i - 1], 1e-9), 0), 1) * (yr[i] - yr[i - 1]) }
tt <- f[, .(peak = max(deaths), t25 = tk(deaths, year, .25), t50 = tk(deaths, year, .5)), by = fips]
tt <- merge(tt, cv[, .(fips, st, interstate, lpop)], by = "fips")
for (q in c(25, 50)) for (P in c(4, 8, 12, 20, 40)) {
  d <- tt[peak >= P & is.finite(get(paste0("t", q)))][, y := get(paste0("t", q))]
  if (nrow(d) < 60) next
  mm <- tryCatch(feols(y ~ interstate + lpop | st, d, cluster = ~st, notes = FALSE), error = function(e) NULL)
  if (is.null(mm)) next
  add("V7 take-off slope, interstate", sprintf("q%d peak%d", q, P), coef(mm)[["interstate"]], se(mm)[["interstate"]], nrow(d))
  add("V7 take-off slope, log population", sprintf("q%d peak%d", q, P), coef(mm)[["lpop"]], se(mm)[["lpop"]], nrow(d)) }
fwrite(rbindlist(R), O)
print(rbindlist(R), digits = 3)
