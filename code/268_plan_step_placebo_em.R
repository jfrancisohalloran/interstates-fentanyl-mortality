# Nationally, by code/263's EM at the 1%-persist date: (a) does the plan's gap open at arrival? An event study of plan x event
# time (ref -1, ends binned at -4 and 5); the step is the mean of years 0 to 5 less the mean of years -4 to -2; (b) plan x post
# with plan x linear-year slopes, so a steady divergence cannot pass for a step; (c) heroin deaths without fentanyl on plan x
# post (code/259's interval-censored EM, with the plan in place of the interstate). Each with code/263's main controls, and (a)
# and (b) also with all three groups held (named market, prior deaths, 1950 size).
# Predictions written before the run: if the 1947 routes' extra height is fentanyl's arrival, (a) shows a step above zero with
# flat years before, (b) keeps most of +0.047, and (c) is near zero or below.
# Added after (a) had been read at the 1% date, where the plan's gap rose in the years before the date and was level after it, as
# the interstate gap does at that date (Supplement S6): with CLOCK=arr_p05 the same rows run at fentanyl's first appearance, 0.5%
# of a state's reports, where the interstate gap steps up and holds with slopes.
# Usage: [CLOCK=arr_p05] Rscript code/268_plan_step_placebo_em.R IN_DIR UCD_TSV PLAN_CSV LAYER_CSV CENCOUNTS_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; OUT <- a[6]; setFixest_nthreads(4)
CLOCK <- Sys.getenv("CLOCK", "arr_p1_persist")
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(a[3])[, .(fips, plan47)], by = "fips")
base <- merge(base, fread(a[4])[, .(fips, hub)], by = "fips")
cen <- fread(a[5], colClasses = c(fips = "character"))[!grepl("000$", fips) & !grepl("\\.", fips)]
cen <- cen[, .(fips = as.integer(fips), p50 = suppressWarnings(as.numeric(pop1950)))]
cen[fips == 12025, fips := 12086L]
base <- merge(base, cen, by = "fips", all.x = TRUE)
rd <- function(file, yrs) {
  x <- fread(file, colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
prior <- function(file, nm) rd(file, 2010:2013)[, dd := fifelse(supp, 5, dd)][, .(v = log(1 + sum(dd, na.rm = TRUE) / sum(wpop, na.rm = TRUE) * 1e5)), by = fips][, setnames(.SD, "v", nm)]
P <- Reduce(function(x, y) merge(x, y, by = "fips"), list(prior(a[2], "p_od"), prior(file.path(I, "wonder_mcd_heroin_t401.tsv"), "p_her"),
                                                          prior(file.path(I, "wonder_mcd_rx_t402_t403.tsv"), "p_rx")))
AR <- fread(file.path(I, "arrival_halfyear.csv"))
prep <- function(d) {
  d <- merge(merge(merge(d, base, by = "fips"), P, by = "fips")[wpop > 0], AR[, .(st = st_fips, arrival = get(CLOCK))], by = "st")[!is.na(arrival)]
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, lpm := log(mean(wpop)), by = fips]
  d[, `:=`(l50 = log(p50), grow = lpm - log(p50))]
  d <- d[is.finite(l50)]
  d[, `:=`(pp = plan47 * post, mp = mail_near * post, cp = courier * post, hubp = hub * post,
           ev = pmin(pmax(year - floor(arrival), -4), 5), t = year - 2017)]
  d }
CT0 <- "econ_distress, rx_log, ntl, urban, density"; PRI <- ", p_od, p_her, p_rx"; POP <- ", l50, grow"
k <- 1:9; lfk <- lgamma(k + 1)
etr <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
etrI <- function(mu, lo, hi) { K <- max(hi - lo); kk <- outer(lo, 0:K, `+`); ok <- kk <= hi
  lp <- kk * log(pmax(mu, 1e-10)) - lgamma(kk + 1); lp[!ok] <- -Inf
  lp <- lp - apply(lp, 1, max); p <- exp(lp); rowSums(p * kk) / rowSums(p) }
em <- function(d, rhs, extra = "", interval = FALSE, tol = 1e-5, maxit = 60) { x <- copy(d)
  if (interval) x[, y := (lo + hi) / 2] else x[, y := fifelse(supp, 5, dd)]; old <- Inf
  fml <- as.formula(paste0("y ~ ", rhs, " | fips + sy + uy + year[", CT0, extra, "]"))
  s <- if (interval) x$lo < x$hi else x$supp
  for (it in 1:maxit) { m <- fepois(fml, x, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = x); ss <- s & !is.na(mu)
    v <- if (interval) etrI(mu[ss], x$lo[ss], x$hi[ss]) else etr(mu[ss]); x[ss, y := v]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  m }
rows <- list()
add <- function(row, term, b, se, n) { rows[[length(rows) + 1]] <<- data.table(row = row, term = term, b = b, se = se, n = n); print(rows[[length(rows)]], digits = 3) }
evrows <- function(tag, m) { ct <- coeftable(m); i <- grep("plan47", rownames(ct)); ev <- as.integer(sub("ev::(-?\\d+):plan47", "\\1", rownames(ct)[i]))
  for (j in seq_along(i)) add(paste(tag, "event year", ev[j]), "ev", ct[i[j], 1], ct[i[j], 2], nobs(m))
  V <- vcov(m)[i, i]; wv <- ifelse(ev >= 0, 1 / sum(ev >= 0), ifelse(ev <= -2, -1 / sum(ev <= -2), 0))
  add(paste(tag, "step (0 to 5 less -4 to -2)"), "step", sum(wv * ct[i, 1]), sqrt(drop(t(wv) %*% V %*% wv)), nobs(m)) }
d <- prep(rbind(rd(file.path(I, "wonder_mcd_synth_t404.tsv"), 2010:2017), rd(file.path(I, "wonder_sr_synth_2018_2024.tsv"), 2018:2024)))
for (spec in list(c("main", ""), c("all three", paste0(PRI, POP)))) {
  hb <- if (spec[1] == "all three") " + hubp" else ""
  evrows(paste("(a)", spec[1]), em(d, paste0("i(ev, plan47, ref = -1)", hb, " + mp + cp"), spec[2]))
  m <- em(d, paste0("pp + plan47:t", hb, " + mp + cp"), spec[2]); ct <- coeftable(m)
  add(paste("(b)", spec[1], "plan x post with plan x year slope"), "pp", ct["pp", 1], ct["pp", 2], nobs(m)) }
# (c) heroin without fentanyl, interval-censored as code/259
f <- rbind(rd(file.path(I, "wonder_mcd_heroin_t401.tsv"), 2010:2017), rd(file.path(I, "wonder_sr_heroin_2018_2024.tsv"), 2018:2024))
q <- rbind(rd(file.path(I, "wonder_mcd_heroin_and_fent_t401_x_t404.tsv"), 2010:2017), rd(file.path(I, "wonder_sr_heroin_and_fent_2018_2024.tsv"), 2018:2024))
f <- merge(f, q[, .(fips, year, q_supp = supp, q = dd)], by = c("fips", "year"))
f[, `:=`(r_lo = fifelse(supp, 1, dd), r_hi = fifelse(supp, 9, dd), q_lo = fifelse(q_supp, 1, q), q_hi = fifelse(q_supp, 9, q))]
f[, `:=`(lo = pmax(0, r_lo - pmin(q_hi, r_hi)), hi = pmax(0, r_hi - q_lo))]
f <- prep(f[, .(fips, year, supp, dd, wpop, lo, hi)])
for (spec in list(c("main", ""), c("all three", paste0(PRI, POP)))) {
  hb <- if (spec[1] == "all three") " + hubp" else ""
  m <- em(f, paste0("pp", hb, " + mp + cp"), spec[2], interval = TRUE); ct <- coeftable(m)
  add(paste("(c)", spec[1], "heroin deaths without fentanyl"), "pp", ct["pp", 1], ct["pp", 2], nobs(m)) }
R <- rbindlist(rows)[, z := b / se]
fwrite(R, OUT); options(width = 200); print(R, digits = 3)
