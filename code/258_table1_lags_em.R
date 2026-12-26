# Table 1's lags row under the censored likelihood, the row code/252, 254 and 257 left. The lags are code/83's H3: last year's
# synthetic-opioid rate among Facebook-connected counties (SCI), queen neighbours, counties within 300 km by inverse distance,
# and counties by road time (2013 population x exp(-minutes / 120)), each row-normalized without the county itself, log1p, with
# suppressed cells at 5 in the lagged rates as in 83. Only the outcome's suppressed cells are treated as lying in [1, 9], by
# the same EM as code/252, with its stopping rule. Panel 2011-2024, as in 83, with the same model without lags beside it. Under
# the 1%-persist date and the 0.5% date.
# Usage: Rscript code/258_table1_lags_em.R IN_DIR SPREAD_DIR SCI_CSV CENPOP_TXT OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; SP <- a[2]; OUT <- a[5]; setFixest_nthreads(4)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- merge(rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024)), base, by = "fips")[wpop > 0]
# lags, as in code/83 lines 38-53
cn <- fread(file.path(SP, "counties.csv")); ids <- cn$fips; n <- length(ids)
rown <- function(M) { s <- rowSums(M); M / ifelse(s > 0, s, 1) }
rt <- dcast(w[, .(fips, year, r = fifelse(supp, 5, dd) / wpop * 1e5)], fips ~ year, value.var = "r")[match(ids, fips)]
Rm <- as.matrix(rt[, -1]); Rm[is.na(Rm)] <- 0; yrs <- as.integer(colnames(Rm))
sci <- fread(a[3], select = c("user_region", "friend_region", "scaled_sci"))[user_region %in% ids & friend_region %in% ids & user_region != friend_region]
Ws <- matrix(0, n, n); Ws[cbind(match(sci$user_region, ids), match(sci$friend_region, ids))] <- as.numeric(sci$scaled_sci); Ws <- rown(Ws); rm(sci)
nb <- fread(file.path(I, "neighbours_queen.csv"))[i %in% ids & j %in% ids]
Wn <- matrix(0, n, n); Wn[cbind(match(nb$i, ids), match(nb$j, ids))] <- 1; Wn <- rown(Wn)
cp0 <- fread(a[4], colClasses = c(STATEFP = "character", COUNTYFP = "character"))[, .(fips = as.integer(paste0(STATEFP, COUNTYFP)), LATITUDE, LONGITUDE)]
cp0 <- cp0[match(ids, fips)]; la <- cp0$LATITUDE * pi / 180; lo <- cp0$LONGITUDE * pi / 180
Dk <- 6371 * acos(pmin(outer(sin(la), sin(la)) + outer(cos(la), cos(la)) * cos(outer(lo, lo, "-")), 1))
# Rounding gives some counties a tiny distance to themselves, so each county's weight on itself is set to zero.
Wd <- ifelse(Dk > 0 & Dk <= 300, 1 / Dk, 0); Wd[is.na(Wd)] <- 0; diag(Wd) <- 0; Wd <- rown(Wd); rm(Dk)
Tm <- matrix(readBin(file.path(SP, "T.bin"), "numeric", n * n, size = 4), n, n, byrow = TRUE)
Wr <- sweep(exp(-Tm / 120), 2, cn$pop2013, `*`); diag(Wr) <- 0; Wr[!is.finite(Wr)] <- 0; Wr <- rown(Wr); rm(Tm)
lagdt <- function(W, nm) data.table(fips = rep(ids, length(yrs)), year = rep(yrs + 1L, each = n), v = log1p(as.vector(W %*% Rm)))[, setnames(.SD, "v", nm)]
for (L in list(list(Ws, "sci_lag"), list(Wn, "nbr_lag"), list(Wd, "idist_lag"), list(Wr, "road_lag"))) w <- merge(w, lagdt(L[[1]], L[[2]]), by = c("fips", "year"), all.x = TRUE)
rm(Ws, Wn, Wd, Wr); invisible(gc())
AR <- fread(file.path(I, "arrival_halfyear.csv"))
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
CT <- "year[econ_distress, rx_log, ntl, urban, density]"
em <- function(d, rhs, tol = 1e-8, maxit = 3000) { d <- copy(d); d[, y := fifelse(supp, 5, dd)]; old <- Inf
  fml <- as.formula(paste("y ~", rhs, "| fips + sy + uy +", CT))
  for (it in 1:maxit) { m <- fepois(fml, d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = d); s <- d$supp & !is.na(mu); d[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  m }
fill5 <- function(d, rhs) { d <- copy(d); d[, y := fifelse(supp, 5, dd)]
  fepois(as.formula(paste("y ~", rhs, "| fips + sy + uy +", CT)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE) }
rows <- list(); LAGS <- "+ sci_lag + nbr_lag + idist_lag + road_lag"
add <- function(clock, row, m) rows[[length(rows) + 1]] <<- data.table(clock = clock, row = row, b = coef(m)["ip"], se = se(m)["ip"], n = nobs(m))
for (ac in c("arr_p1_persist", "arr_p05")) {
  d <- merge(w, AR[, .(st = st_fips, arrival = get(ac))], by = "st")[!is.na(arrival) & year >= 2011]
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
  if (ac == "arr_p1_persist") { add(ac, "fill 5, no lags, 2011-2024 (check against code/83)", fill5(d, "ip + mp + cp"))
    add(ac, "fill 5, all lags, 2011-2024 (check against code/83)", fill5(d, paste("ip + mp + cp", LAGS))) }
  add(ac, "censored likelihood, no lags, 2011-2024", em(d, "ip + mp + cp"))
  add(ac, "censored likelihood, all lags, 2011-2024", em(d, paste("ip + mp + cp", LAGS)))
}
R <- rbindlist(rows)[, z := b / se]; fwrite(R, OUT); options(width = 200); print(R, digits = 3)
