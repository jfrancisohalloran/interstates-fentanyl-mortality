# Does code/263's national height estimate for the 1947 interstate plan survive worlds with no connectivity effect? code/253
# found that the same EM's interstate estimate at the 1% date, +0.052, is reached by 8-16% of zero-effect worlds (SD about
# 0.053, three times the model SE), so the model SE overstates the precision; this script gives the plan the same test. Worlds:
# code/80_validate_table1.R's zero-effect scenarios (T1SIM_MODELS=none, T1SIM_KEEP=1): null, null0, nullm1, null2, 25 each. On
# each world, by code/263's EM at the 1%-persist date: (a) plan x post with the main controls; (b) the same with all three
# groups held (named market x post; year slopes on 2010-2013 overdose, heroin and prescription death rates; year slopes on log
# 1950 population and growth since 1950). The prior rates and the 1950 counts are the real ones, as county traits; only the
# 2010-2024 fentanyl counts are simulated. Reading rule, set before the run: an estimate survives if it lies above the 95th
# percentile of its zero-effect estimates in every world. Real values: +0.0472 (a) and +0.0612 (b). Expectation written before
# the run: with a spread like code/253's, (a) will probably not pass and (b) may not either.
# With CLOCK=arr_p05 (added after code/268 read the plan's event study at the 1% date) the worlds are refitted at the 0.5% date;
# the real values there are passed as REAL_MAIN and REAL_ALL. With STEP=1 each world also gives the event study's step with all
# three groups held (mean of years 0 to 5 less mean of years -4 to -2, code/268), real value REAL_STEP.
# Usage: [CLOCK=arr_p05 REAL_MAIN=.. REAL_ALL=..] Rscript code/266_plan_height_null.R WORLDS_DIR REAL_IN_DIR UCD_TSV PLAN_CSV LAYER_CSV CENCOUNTS_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); W <- a[1]; I0 <- a[2]; OUT <- a[7]; setFixest_nthreads(4)
CLOCK <- Sys.getenv("CLOCK", "arr_p1_persist"); STEP <- Sys.getenv("STEP") == "1"
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
rd <- function(file, yrs) {
  x <- fread(file, colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
# real county traits, fixed across worlds
prior <- function(file, nm) rd(file, 2010:2013)[, dd := fifelse(supp, 5, dd)][, .(v = log(1 + sum(dd, na.rm = TRUE) / sum(wpop, na.rm = TRUE) * 1e5)), by = fips][, setnames(.SD, "v", nm)]
P <- Reduce(function(x, y) merge(x, y, by = "fips"), list(prior(a[3], "p_od"), prior(file.path(I0, "wonder_mcd_heroin_t401.tsv"), "p_her"),
                                                          prior(file.path(I0, "wonder_mcd_rx_t402_t403.tsv"), "p_rx")))
X <- merge(fread(a[4])[, .(fips, plan47)], fread(a[5])[, .(fips, hub)], by = "fips")
cen <- fread(a[6], colClasses = c(fips = "character"))[!grepl("000$", fips) & !grepl("\\.", fips)]
cen <- cen[, .(fips = as.integer(fips), p50 = suppressWarnings(as.numeric(pop1950)))]
cen[fips == 12025, fips := 12086L]
X <- merge(merge(X, P, by = "fips"), cen, by = "fips", all.x = TRUE)
CT0 <- "econ_distress, rx_log, ntl, urban, density"
em <- function(d, rhs, extra = "", tol = 1e-4, maxit = 40) { x <- copy(d); x[, y := fifelse(supp, 5, dd)]; old <- Inf
  fml <- as.formula(paste0("y ~ ", rhs, " | fips + sy + uy + year[", CT0, extra, "]"))
  for (it in 1:maxit) { m <- fepois(fml, x, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = x); s <- x$supp & !is.na(mu); x[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  coef(m)[1] }
emm <- function(d, rhs, extra = "", tol = 1e-4, maxit = 40) { x <- copy(d); x[, y := fifelse(supp, 5, dd)]; old <- Inf
  fml <- as.formula(paste0("y ~ ", rhs, " | fips + sy + uy + year[", CT0, extra, "]"))
  for (it in 1:maxit) { m <- fepois(fml, x, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = x); s <- x$supp & !is.na(mu); x[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  m }
stepf <- function(d) { d <- copy(d)[, ev := pmin(pmax(year - floor(arrival), -4), 5)]
  ce <- coef(emm(d, "i(ev, plan47, ref = -1) + hubp + mp + cp", ", p_od, p_her, p_rx, l50, grow")); ce <- ce[grep("plan47", names(ce))]
  ev <- as.integer(sub("ev::(-?\\d+):plan47", "\\1", names(ce))); mean(ce[ev >= 0]) - mean(ce[ev <= -2]) }
one <- function(dir) {
  base <- unique(fread(file.path(dir, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
  base <- merge(base, fread(file.path(dir, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
  base <- merge(base, X, by = "fips")
  w <- rbind(rd(file.path(dir, "wonder_mcd_synth_t404.tsv"), 2010:2017), rd(file.path(dir, "wonder_sr_synth_2018_2024.tsv"), 2018:2024))
  AR <- fread(file.path(dir, "arrival_halfyear.csv"))
  d <- merge(merge(w, base, by = "fips")[wpop > 0], AR[, .(st = st_fips, arrival = get(CLOCK))], by = "st")[!is.na(arrival)]
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, lpm := log(mean(wpop)), by = fips]
  d[, `:=`(l50 = log(p50), grow = lpm - log(p50))]
  d <- d[is.finite(l50)]
  d[, `:=`(pp = plan47 * post, mp = mail_near * post, cp = courier * post, hubp = hub * post)]
  data.table(world = sub("_\\d+$", "", basename(dir)), id = basename(dir),
             plan_main = em(d, "pp + mp + cp"),
             plan_all = em(d, "pp + hubp + mp + cp", ", p_od, p_her, p_rx, l50, grow"),
             step_all = if (STEP) stepf(d) else NA_real_) }
dirs <- sort(list.dirs(W, recursive = FALSE))
done <- if (file.exists(OUT)) fread(OUT) else NULL
for (dr in dirs) { if (!is.null(done) && basename(dr) %in% done$id) next
  r <- tryCatch(one(dr), error = function(e) { message(basename(dr), ": ", conditionMessage(e)); NULL }); if (is.null(r)) next
  done <- rbind(done, r); fwrite(done, OUT); cat(basename(dr), round(unlist(r[, 3:5]), 3), "\n") }
real <- c(plan_main = as.numeric(Sys.getenv("REAL_MAIN", "0.0472")), plan_all = as.numeric(Sys.getenv("REAL_ALL", "0.0612")))
if (STEP) real <- c(real, step_all = as.numeric(Sys.getenv("REAL_STEP")))
for (v in names(real)) { cat("\n", v, "real", real[v], "\n")
  print(done[, .(n = .N, mean = round(mean(get(v)), 3), sd = round(sd(get(v)), 3), p95 = round(quantile(get(v), .95), 3), max = round(max(get(v)), 3),
                 share_at_or_above = round(mean(get(v) >= real[v]), 3)), by = world])
  cat("all worlds: share at or above", round(mean(done[[v]] >= real[v]), 3), "\n") }
