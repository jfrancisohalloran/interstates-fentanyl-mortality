# Section 32: further checks on Table 1's model (77_table1.R).
#   E2  ports-of-entry access x post (f1_border_flow) and suburbanisation (year slopes on 2000-2010 population growth)
#   H3  interstate x post with SCI, queen-neighbour, inverse-distance (<= 300 km) and road-travel-time lags of last
#       year's synthetic-opioid rate (log1p; road weights 2013 population x exp(-minutes / 120); all row-normalized,
#       excluding the county itself; rates with suppressed cells = 5)
#   H5  the planned-1947 measure: reduced form x post (H5a), a reduced-form event study with the pre-arrival bins
#       tested jointly (H5b), and 2SLS on asinh(rate) with interstate x post instrumented by planned-1947 x post (H5c)
# Writes OUT_DIR/extension_models.csv (every coefficient) and extension_tests.csv (the test statistics).
# Usage: Rscript 83_table1_extensions.R IN_DIR SPREAD_DIR SCI_CSV CENPOP_TXT PLAN1947_CSV GROWTH_CSV OUT_DIR
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; SP <- a[2]; O <- a[7]; dir.create(O, showWarnings = FALSE, recursive = TRUE)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density, f1_border_flow)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(a[5])[, .(fips, plan47)], by = "fips")
g <- fread(a[6])[, .(fips, growth)]; base <- merge(base, g, by = "fips", all.x = TRUE)
base[, growth_z := as.numeric(scale(fifelse(is.na(growth), median(growth, na.rm = TRUE), growth)))]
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
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1), kb = pmin(pmax(as.integer(round(year - arrival)), -5L), 5L))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, bp = f1_border_flow * post, pp = plan47 * post)]
f[, d5 := fifelse(supp, 5, deaths)]

# H3 lags: weights over the counties of the spread matrix, rates of year t - 1 ------------------------------------------
cn <- fread(file.path(SP, "counties.csv")); ids <- cn$fips; n <- length(ids)
rown <- function(M) { s <- rowSums(M); M / ifelse(s > 0, s, 1) }
rt <- dcast(f[, .(fips, year, r = d5 / wpop * 1e5)], fips ~ year, value.var = "r")[match(ids, fips)]
Rm <- as.matrix(rt[, -1]); Rm[is.na(Rm)] <- 0; yrs <- as.integer(colnames(Rm))
sci <- fread(a[3], select = c("user_region", "friend_region", "scaled_sci"))[user_region %in% ids & friend_region %in% ids & user_region != friend_region]
Ws <- matrix(0, n, n); Ws[cbind(match(sci$user_region, ids), match(sci$friend_region, ids))] <- as.numeric(sci$scaled_sci); Ws <- rown(Ws)
nb <- fread(file.path(I, "neighbours_queen.csv"))[i %in% ids & j %in% ids]
Wn <- matrix(0, n, n); Wn[cbind(match(nb$i, ids), match(nb$j, ids))] <- 1; Wn <- rown(Wn)
cp0 <- fread(a[4], colClasses = c(STATEFP = "character", COUNTYFP = "character"))[, .(fips = as.integer(paste0(STATEFP, COUNTYFP)), LATITUDE, LONGITUDE)]
cp0 <- cp0[match(ids, fips)]; la <- cp0$LATITUDE * pi / 180; lo <- cp0$LONGITUDE * pi / 180
Dk <- 6371 * acos(pmin(outer(sin(la), sin(la)) + outer(cos(la), cos(la)) * cos(outer(lo, lo, "-")), 1))   # matrix first: pmin keeps its dim
# Rounding gives some counties a tiny distance to themselves, so each county's weight on itself is set to zero.
Wd <- ifelse(Dk > 0 & Dk <= 300, 1 / Dk, 0); Wd[is.na(Wd)] <- 0; diag(Wd) <- 0; Wd <- rown(Wd); rm(Dk)
Tm <- matrix(readBin(file.path(SP, "T.bin"), "numeric", n * n, size = 4), n, n, byrow = TRUE)
Wr <- sweep(exp(-Tm / 120), 2, cn$pop2013, `*`); diag(Wr) <- 0; Wr[!is.finite(Wr)] <- 0; Wr <- rown(Wr); rm(Tm)
lagdt <- function(W, nm) data.table(fips = rep(ids, length(yrs)), year = rep(yrs + 1L, each = n), v = log1p(as.vector(W %*% Rm)))[, setnames(.SD, "v", nm)]
for (L in list(list(Ws, "sci_lag"), list(Wn, "nbr_lag"), list(Wd, "idist_lag"), list(Wr, "road_lag"))) f <- merge(f, lagdt(L[[1]], L[[2]]), by = c("fips", "year"), all.x = TRUE)
cat("lag correlations (2011-2024):\n"); print(round(cor(f[year >= 2011, .(sci_lag, nbr_lag, idist_lag, road_lag)], use = "complete.obs"), 2))

# models ---------------------------------------------------------------------------------------------------------------
SL <- c(D = "year[econ_distress, rx_log, ntl, urban, density]", DG = "year[econ_distress, rx_log, ntl, urban, density, growth_z]")
fit <- function(rhs, d, fill = 5, sl = "D") { d <- copy(d); d[supp == TRUE, deaths := fill]
  fepois(as.formula(paste("deaths ~", rhs, "| fips + sy + uy +", SL[[sl]])), d, offset = ~log(wpop), cluster = ~st, notes = FALSE) }
M_ <- list(); T_ <- list()
add <- function(m, model, vn) { ct <- coeftable(m)
  M_[[length(M_) + 1]] <<- data.table(model = model, variant = vn, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m)) }
tst <- function(stat, vn, b, se, p, extra = NA_real_, reg = FALSE)
  T_[[length(T_) + 1]] <<- data.table(stat = stat, variant = vn, primary = reg, b = b, se = se, p = p, extra = extra)
one <- function(m, term) c(coef(m)[[term]], se(m)[[term]])
CH <- "ip + mp + cp"
# E2: ports and suburbanisation (robustness)
for (fill in c(5, 1)) { fv <- if (fill == 5) "main" else "fill1"
  for (sp in list(list("table1", CH, "D"), list("ports", paste(CH, "+ bp"), "D"), list("suburb", CH, "DG"), list("both", paste(CH, "+ bp"), "DG"))) {
    m <- fit(sp[[2]], f, fill, sp[[3]]); add(m, paste("E2", sp[[1]]), fv)
    for (x in c("ip", "mp", "cp")) { e <- one(m, x); tst(paste("E2", sp[[1]], x), fv, e[1], e[2], pnorm(-e[1] / e[2])) } } }
# H3: contagion lags (2011-2024, so a table1 fit on the same years is reported beside it)
h <- f[year >= 2011]
for (fill in c(5, 1, 9)) { fv <- c(`5` = "main", `1` = "fill1", `9` = "fill9")[[as.character(fill)]]
  m0 <- fit(CH, h, fill); add(m0, "H3 no lags, 2011-2024", fv)
  m <- fit(paste(CH, "+ sci_lag + nbr_lag + idist_lag + road_lag"), h, fill); add(m, "H3 all lags", fv)
  for (x in c("ip", "mp", "cp")) { e <- one(m, x)
    tst(paste("H3 all lags", x), fv, e[1], e[2], pnorm(-e[1] / e[2]), extra = coef(m0)[[x]], reg = fv == "main" && x == "ip") } }
m <- fit(paste(CH, "+ road_lag"), h); add(m, "H3 road lag only", "main")
# H5a: reduced form
for (fill in c(5, 1, 9)) { fv <- c(`5` = "main", `1` = "fill1", `9` = "fill9")[[as.character(fill)]]
  m <- fit("pp + mp + cp", f, fill); add(m, "H5a reduced form", fv); e <- one(m, "pp")
  tst("H5a planned-1947 x post (reduced form)", fv, e[1], e[2], pnorm(-e[1] / e[2]), reg = fv == "main") }
# H5b: reduced-form event study, pre-arrival bins jointly zero
m <- fit("i(kb, plan47, ref = -1) + mp + cp", f); add(m, "H5b reduced-form event study", "main")
pre <- sprintf("kb::%d:plan47", -5:-2); pre <- pre[pre %in% names(coef(m))]
wt <- wald(m, keep = paste0("^", gsub("([:])", "\\\\\\1", pre), "$", collapse = "|"), print = FALSE)
tst("H5b pre-arrival planned-1947 bins jointly zero (Wald)", "main", NA, NA, wt$p, extra = wt$stat, reg = TRUE)
# H5c: 2SLS on asinh(rate), suppressed = 5
f[, ya := asinh(d5 / wpop * 1e5)]
iv <- feols(as.formula(paste("ya ~ mp + cp | fips + sy + uy +", SL[["D"]], "| ip ~ pp")), f, cluster = ~st, notes = FALSE)
ols <- feols(as.formula(paste("ya ~ ip + mp + cp | fips + sy + uy +", SL[["D"]])), f, cluster = ~st, notes = FALSE)
add(iv, "H5c 2SLS", "main"); add(ols, "H5c OLS", "main")
fsF <- fitstat(iv, "ivwald")[[1]]$stat; e <- one(iv, "fit_ip")   # first-stage Wald F with the clustered VCOV
tst("H5c 2SLS interstate x post (asinh rate)", "main", e[1], e[2], pnorm(-e[1] / e[2]), extra = fsF, reg = TRUE)
e <- one(ols, "ip"); tst("H5c OLS interstate x post (asinh rate)", "main", e[1], e[2], pnorm(-e[1] / e[2]))

M_ <- rbindlist(M_); T_ <- rbindlist(T_)
fwrite(M_, file.path(O, "extension_models.csv")); fwrite(T_, file.path(O, "extension_tests.csv"))
cat("\n== Statistics (p one-sided unless a Wald test; extra = first-stage F, Wald stat, or the no-lag estimate) ==\n")
print(T_, digits = 3, nrows = 200)
