# Section 30 test R: roads against social ties, by heroin-market type.
# Section 29's N model (68_network_race.R: onset hazard, state and year
# FE, controls D, the four standardized exposures) with each exposure also interacted with a black-tar-state
# indicator (section 17 coding; main: Minnesota and Louisiana black tar).
# R1 [b(road) + b(road:bt)] - [b(soc) + b(soc:bt)] > 0; R2 b(road:bt) - b(soc:bt) > 0 (one-sided).
# Sensitivities: N's except the single-exposure fits (tau 60 and 240, controls C, onset thresholds 5 and 20,
# 2010-2019); MN and LA white powder; the straddle states dropped; each exposure also x (year >= 2019), where R1 and
# R2 are read for the years before 2019 (the reference period).
# Also: N's joint model, without BT terms, within each Census region; road-social correlation by market type.
# Inputs: 67_spread_inputs.py (data/spread/), 57_mech_inputs.py (data/mechanism_inputs/), the SCI file, heroin_market_state.csv.
# Usage: Rscript 71_race_by_market.R SPREAD_DIR MECH_DIR SCI_CSV HEROIN_MARKET_CSV OUT_DIR
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); S <- a[1]; I <- a[2]; O <- a[5]
dir.create(O, showWarnings = FALSE, recursive = TRUE)

cn <- fread(file.path(S, "counties.csv")); n <- nrow(cn); ix <- setNames(seq_len(n), cn$fips)
ROB <- Sys.getenv("ONSET_RULE") == "robust"   # section 32a: size-robust onsets, counties of 20,000+ only
mask <- if (ROB) as.numeric(cn$pop2013 >= 20000) else rep(1, n)   # exposures count only counties that can have an onset
Tm <- matrix(readBin(file.path(S, "T.bin"), "numeric", n * n, size = 4), n, n, byrow = TRUE)
rown <- function(W) { diag(W) <- 0; rs <- rowSums(W); W / ifelse(rs > 0, rs, 1) }
road <- function(tau) rown(sweep(exp(-Tm / tau), 2, cn$pop2013 * mask, `*`))
long <- function(d, i, j, w) {
  d <- d[get(i) %in% cn$fips & get(j) %in% cn$fips & get(i) != get(j)]
  W <- matrix(0, n, n); W[cbind(ix[as.character(d[[i]])], ix[as.character(d[[j]])])] <- d[[w]]; rown(sweep(W, 2, mask, `*`)) }
W <- list(road = road(120),
          comm = long(fread(file.path(I, "commute_shares.csv")), "res_fips", "work_fips", "s"),
          mig = long(fread(file.path(I, "migration_shares.csv")), "dest_fips", "orig_fips", "s"))
sci <- fread(a[3], select = c("user_region", "friend_region", "scaled_sci"))
sci[, sw := as.numeric(scaled_sci) * cn$pop2013[ix[as.character(friend_region)]]]
W$soc <- long(sci, "user_region", "friend_region", "sw"); rm(sci); invisible(gc())

base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"   # half-year arrival dates (arr_p1_persist)
arr_read <- function(I, keep_state = FALSE) {
  a <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, state, arrival = arr_share1)]
  if (HY) { hf <- file.path(I, "arrival_halfyear.csv")
    stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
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
lo <- f[, .(fips, year, arrival, rate_lo = fifelse(supp, 1, deaths) / wpop * 1e5, shown = !supp, cnt_lo = fifelse(supp, 1, deaths))]
lo[, elig := mask[ix[as.character(fips)]] > 0]
onset_of <- function(th) lo[year >= floor(arrival) & rate_lo >= th & (!ROB | (shown & cnt_lo >= 2 & elig)), .(onset = min(year)), by = fips]
if (nzchar(Sys.getenv("FAKE_ONSET"))) {   # dry runs only: random onset years, no real outcomes
  set.seed(1); onset_of <- function(th) { u <- unique(lo[, .(fips, arrival)])
    u[, onset := arrival + sample(0:9, .N, TRUE)][runif(.N) < 0.5 & onset <= 2024, .(fips, onset)] } }
hm <- fread(a[4])
cv <- unique(f[, .(fips, st, urbrur, interstate, mail_near, courier, econ_distress, rx_log, ntl, urban, density)])
cv <- merge(cv, hm, by = "st")
cv[, `:=`(bt = 1L - white, bt_alt = as.integer(white == 0 & straddle == 0), region = cn$region[ix[as.character(fips)]])]

YRS <- 2010:2024
Emat <- function(Wm, ov) Wm %*% sapply(YRS - 1L, function(t) as.numeric(!is.na(ov) & ov <= t))
z <- function(x) (x - mean(x)) / sd(x)
build <- function(th, Ws) {
  on <- onset_of(th)
  h <- merge(lo[year >= floor(arrival) & elig, .(fips, year)], on, by = "fips", all.x = TRUE)[is.na(onset) | year <= onset]
  h <- merge(h[, event := as.integer(!is.na(onset) & year == onset)], cv, by = "fips")
  ov <- on$onset[match(cn$fips, on$fips)]
  pos <- cbind(ix[as.character(h$fips)], h$year - 2009L)
  for (k in names(Ws)) h[, (k) := z(Emat(Ws[[k]], ov)[pos])]
  h }

XS <- c(D = "interstate + mail_near + courier + econ_distress + rx_log + ntl + urban + density",
        C = "interstate + mail_near + courier + econ_distress + rx_log")
EX <- c("road", "comm", "mig", "soc")
fit <- function(h, rhs, ctl = "D") feglm(as.formula(paste("event ~", rhs, "+", XS[[ctl]], "| st + year")), h,
                                         family = binomial(link = "cloglog"), cluster = ~st, notes = FALSE)
M_ <- list(); S_ <- list()
add <- function(m, test, vn) { ct <- coeftable(m)
  M_[[length(M_) + 1]] <<- data.table(test = test, variant = vn, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4],
                                      n = nobs(m), events = sum(m$y)) }
lstat <- function(label, vn, m, w, dir = "+") {
  b <- sum(w * coef(m)[names(w)]); s <- sqrt(drop(t(w) %*% vcov(m)[names(w), names(w)] %*% w))
  S_[[length(S_) + 1]] <<- data.table(stat = label, variant = vn, b = b, se = s, p_one_sided = pnorm(b / s, lower.tail = dir == "-"), predicted = dir) }
race <- function(h, vn, btvar = "bt", ctl = "D", late = FALSE) {   # late: each exposure also x (year >= 2019)
  h <- copy(h)[, btx := get(btvar)]
  for (k in EX) h[, (paste0(k, "_bt")) := get(k) * btx]
  rhs <- c(EX, paste0(EX, "_bt"))
  if (late) { for (k in EX) h[, (paste0(k, "_late")) := get(k) * as.integer(year >= 2019)]; rhs <- c(rhs, paste0(EX, "_late")) }
  m <- fit(h, paste(rhs, collapse = " + "), ctl); add(m, "R by market type", vn)
  lstat("R1 road minus social, black-tar states", vn, m, c(road = 1, road_bt = 1, soc = -1, soc_bt = -1))
  lstat("R2 (road minus social) black tar minus white powder", vn, m, c(road_bt = 1, soc_bt = -1))
  lstat("road, black-tar states (descriptive)", vn, m, c(road = 1, road_bt = 1))
  lstat("social, black-tar states (descriptive)", vn, m, c(soc = 1, soc_bt = 1))
  lstat("road minus social, white-powder states (descriptive)", vn, m, c(road = 1, soc = -1)); m }

h <- build(10, W)
cat("risk set:", nrow(h), "county-years |", uniqueN(h$fips), "counties |", sum(h$event), "onsets | black-tar counties:",
    uniqueN(h[bt == 1, fips]), "| black-tar onsets:", sum(h[bt == 1, event]), "\n")
for (g in 0:1) { r <- cor(h[bt == g, road], h[bt == g, soc]); cat("road-social correlation, bt =", g, ":", round(r, 3), "\n")
  S_[[length(S_) + 1]] <- data.table(stat = "road-social exposure correlation in the risk set",
                                     variant = if (g == 1) "black tar" else "white powder", b = r) }
m0 <- race(h, "main"); print(coeftable(m0), digits = 3)
# sensitivities: all of N's, the market coding, and the late period
for (tau in c(60, 240)) { Wt <- W; Wt$road <- road(tau); race(build(10, Wt), paste0("tau", tau)) }
race(h, "controls_C", ctl = "C")
for (th in c(5, 20)) race(build(th, W), paste0("threshold", th))
race(h[year <= 2019], "to2019")
race(h, "MN_LA_white", "bt_alt")
race(h[straddle == 0], "straddle_dropped")
race(h, "late_period_terms", late = TRUE)
# the joint race within each Census region
for (r in c("Northeast", "Midwest", "South", "West")) {
  m <- tryCatch(fit(h[region == r], paste(EX, collapse = " + ")), error = function(e) NULL)
  if (!is.null(m)) { add(m, "joint race within region", r)
    lstat("road minus social within region", r, m, c(road = 1, soc = -1)) } }

M_ <- rbindlist(M_); S_ <- rbindlist(S_, fill = TRUE)
fwrite(M_, file.path(O, "followup_R_models.csv")); fwrite(S_, file.path(O, "followup_R_tests.csv"))
cat("\n== Statistics ==\n"); print(S_, digits = 3, nrows = 100)
