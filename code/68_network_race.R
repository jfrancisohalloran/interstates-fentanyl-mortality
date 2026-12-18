# Section 29 test N: which network carried fentanyl? Onset hazard as section 26's T1 (58_mech_models.R): complementary log-log
# over county-years from the state's arrival year until onset (10 synthetic-opioid deaths per 100,000, lower bound); state and
# year FE; interstate, mail closeness, couriers, distress, prescribing, night lights, urban share and density; SEs clustered by
# state. Four exposures enter together, E_L(i, t) = sum_j w_L(i, j) O(j, t - 1), with O(j, t - 1) = 1 if county j had reached
# onset by t - 1 and each row of w summing to 1:
#   road  pop(j) exp(-T(i, j) / tau), tau = 120 minutes (60 and 240 as sensitivities)
#   comm  share of i's resident workers working in j (ACS 2011-2015)      mig  share of i's in-migrants from j (IRS)
#   soc   SCI(i, j) pop(j) (Meta Social Connectedness Index)
# Each exposure is standardized over the risk set.
# N1 beta(road) > 0; N2 beta(road) - beta(soc) > 0; N3 beta(road) above the 95th percentile of 200 placebo estimates,
# each with the road exposure rebuilt after permuting onset years within state x urban-rural class.
# Inputs: 67_spread_inputs.py (data/spread/), 57_mech_inputs.py (data/mechanism_inputs/), the SCI county-pairs file.
# Usage: Rscript 68_network_race.R SPREAD_DIR MECH_DIR SCI_CSV OUT_DIR
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); S <- a[1]; I <- a[2]; O <- a[4]
dir.create(O, showWarnings = FALSE, recursive = TRUE)
set.seed(20261028)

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

# panel, onset and risk set exactly as in 58_mech_models.R (test T)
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
cv <- unique(f[, .(fips, st, urbrur, interstate, mail_near, courier, econ_distress, rx_log, ntl, urban, density)])
cv[, lpop := log(cn$pop2013[ix[as.character(fips)]])]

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
  list(h = h, ov = ov, pos = pos) }

XS <- c(D = "interstate + mail_near + courier + econ_distress + rx_log + ntl + urban + density",
        C = "interstate + mail_near + courier + econ_distress + rx_log")
fit <- function(h, rhs, ctl = "D") feglm(as.formula(paste("event ~", rhs, "+", XS[[ctl]], "| st + year")), h,
                                         family = binomial(link = "cloglog"), cluster = ~st, notes = FALSE)
M_ <- list(); S_ <- list()
add <- function(m, test, vn) { ct <- coeftable(m)
  M_[[length(M_) + 1]] <<- data.table(test = test, variant = vn, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4],
                                      n = nobs(m), events = sum(m$y)) }
lstat <- function(label, vn, m, w, dir = "+") {
  b <- sum(w * coef(m)[names(w)]); s <- sqrt(drop(t(w) %*% vcov(m)[names(w), names(w)] %*% w))
  S_[[length(S_) + 1]] <<- data.table(stat = label, variant = vn, b = b, se = s, p_one_sided = pnorm(b / s, lower.tail = dir == "-"), predicted = dir) }
JOINT <- "road + comm + mig + soc"
race <- function(h, vn, ctl = "D") { m <- fit(h, JOINT, ctl); add(m, "N joint", vn)
  lstat("N1 road exposure", vn, m, c(road = 1)); lstat("N2 road minus social exposure", vn, m, c(road = 1, soc = -1)); m }

B <- build(10, W); h <- B$h
cat("risk set:", nrow(h), "county-years |", uniqueN(h$fips), "counties |", sum(h$event), "onsets\n")
print(round(cor(h[, .(road, comm, mig, soc)]), 2))
m0 <- race(h, "main")
print(coeftable(m0), digits = 3)
if (nzchar(Sys.getenv("SPREAD_FAST"))) {   # simulation checks: the main race only
  fwrite(rbindlist(M_), file.path(O, "spread_N_models.csv")); fwrite(rbindlist(S_, fill = TRUE), file.path(O, "spread_N_tests.csv")); quit(save = "no") }

# N3: placebo road exposure from onset years permuted within state x urban-rural class
grp <- cv$st[match(cn$fips, cv$fips)] * 10 + match(cv$urbrur, unique(cv$urbrur))[match(cn$fips, cv$fips)]
perm <- function(ov) { p <- ov; for (g in unique(grp)) { k <- which(grp == g & mask > 0); if (length(k) > 1) p[k] <- ov[k][sample.int(length(k))] }; p }
pb <- vapply(1:200, function(r) { hp <- copy(h); hp[, road := z(Emat(W$road, perm(B$ov))[B$pos])]
  coef(fit(hp, JOINT))[["road"]] }, numeric(1))
b0 <- coef(m0)[["road"]]
S_[[length(S_) + 1]] <- data.table(stat = "N3 road exposure against 200 within-state permutations", variant = "main", b = b0,
                                   se = NA_real_, p_one_sided = (1 + sum(pb >= b0)) / (1 + length(pb)), predicted = "+",
                                   placebo_p95 = quantile(pb, 0.95), placebo_mean = mean(pb))
fwrite(data.table(draw = seq_along(pb), b_road = pb), file.path(O, "spread_N_perm.csv"))

# sensitivities
for (tau in c(60, 240)) { Wt <- W; Wt$road <- road(tau); race(build(10, Wt)$h, paste0("tau", tau)) }
race(h, "controls_C", "C")
for (th in c(5, 20)) race(build(th, W)$h, paste0("threshold", th))
race(h[year <= 2019], "to2019")
for (k in names(W)) { m <- fit(h, k); add(m, "N alone", k); if (k == "road") lstat("N1 road exposure", "road_alone", m, c(road = 1)) }
# city-size hierarchy
m <- fit(h, paste(JOINT, "+ lpop + I(lpop^2)")); add(m, "N hierarchy", "main")
lstat("road exposure with log population and its square", "main", m, c(road = 1))

M_ <- rbindlist(M_); S_ <- rbindlist(S_, fill = TRUE)
fwrite(M_, file.path(O, "spread_N_models.csv")); fwrite(S_, file.path(O, "spread_N_tests.csv"))
cat("\n== Statistics ==\n"); print(S_, digits = 3, nrows = 100)
cat("\nplacebo road coefficients: mean", round(mean(pb), 3), "| 95th percentile", round(quantile(pb, 0.95), 3), "| real", round(b0, 3), "\n")
