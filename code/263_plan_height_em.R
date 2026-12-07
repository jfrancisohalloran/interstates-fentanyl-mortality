# Does the 1947 interstate plan, drawn before construction, predict how high fentanyl deaths ran after arrival, and does that
# run through what gathered along the routes before fentanyl? Same censored-likelihood EM and controls as code/252 and
# code/255, at the paper's 1%-persist date.
# Predictions, written before it ran: the plan x post term is above zero (it was +0.084 at a fill of 5, Supplement K-H5a); it
# shrinks when the named drug markets of 2007 x post are held, when year slopes on 2010-2013 overdose, heroin and prescription
# death rates are held, and when year slopes on log 1950 population and growth since 1950 are held. Shrinking by a third or more
# under the drug-market terms would support "through the drug markets"; under the population terms, "through the people".
# Rows: main (interstate); plan; plan + named market; plan + prior deaths; plan + 1950 size and growth; plan + all; and interstate
# with the same three groups, for comparison.
# With CLOCK=arr_p05 (added 2026-12-06 after code/268) the same rows run at fentanyl's first appearance, 0.5% of reports.
# With OUTCOME_MCD and OUTCOME_SR the outcome is another WONDER county series in IN_DIR, e.g. psychostimulant deaths (T43.6,
# code/273), in place of synthetic opioids.
# Prediction for psychostimulants, written before the run: on routes planned in 1947 they ran higher once fentanyl appeared, as in
# three states' complete counts (code/269, +0.087), with all three groups held: the plan term above zero at first appearance.
# Usage: [CLOCK=arr_p05] [OUTCOME_MCD=... OUTCOME_SR=...] Rscript code/263_plan_height_em.R IN_DIR UCD_TSV PLAN_CSV LAYER_CSV CENCOUNTS_CSV OUT_CSV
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
w <- rbind(rd(file.path(I, Sys.getenv("OUTCOME_MCD", "wonder_mcd_synth_t404.tsv")), 2010:2017),
           rd(file.path(I, Sys.getenv("OUTCOME_SR", "wonder_sr_synth_2018_2024.tsv")), 2018:2024))
cat("Outcome files:", Sys.getenv("OUTCOME_MCD", "wonder_mcd_synth_t404.tsv"), Sys.getenv("OUTCOME_SR", "wonder_sr_synth_2018_2024.tsv"), "\n")
prior <- function(file, nm) rd(file, 2010:2013)[, dd := fifelse(supp, 5, dd)][, .(v = log(1 + sum(dd, na.rm = TRUE) / sum(wpop, na.rm = TRUE) * 1e5)), by = fips][, setnames(.SD, "v", nm)]
P <- Reduce(function(x, y) merge(x, y, by = "fips"), list(prior(a[2], "p_od"), prior(file.path(I, "wonder_mcd_heroin_t401.tsv"), "p_her"),
                                                          prior(file.path(I, "wonder_mcd_rx_t402_t403.tsv"), "p_rx")))
AR <- fread(file.path(I, "arrival_halfyear.csv"))
d <- merge(merge(merge(w, base, by = "fips"), P, by = "fips")[wpop > 0], AR[, .(st = st_fips, arrival = get(CLOCK))], by = "st")[!is.na(arrival)]
d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
d[, lpm := log(mean(wpop)), by = fips]
d[, `:=`(l50 = log(p50), grow = lpm - log(p50))]
d <- d[is.finite(l50)]
d[, `:=`(ip = interstate * post, pp = plan47 * post, mp = mail_near * post, cp = courier * post, hubp = hub * post)]
CT0 <- "econ_distress, rx_log, ntl, urban, density"
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
em <- function(rhs, extra = "", tol = 1e-5, maxit = 60) { x <- copy(d); x[, y := fifelse(supp, 5, dd)]; old <- Inf
  fml <- as.formula(paste0("y ~ ", rhs, " | fips + sy + uy + year[", CT0, extra, "]"))
  for (it in 1:maxit) { m <- fepois(fml, x, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = x); s <- x$supp & !is.na(mu); x[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  m }
rows <- list()
add <- function(row, m, term) { ct <- coeftable(m)
  rows[[length(rows) + 1]] <<- data.table(row = row, term = term, b = ct[term, 1], se = ct[term, 2], n = nobs(m)); print(rows[[length(rows)]], digits = 3) }
PRI <- ", p_od, p_her, p_rx"; POP <- ", l50, grow"
for (ex in c("ip", "pp")) {
  nm <- if (ex == "ip") "interstate" else "1947 plan"
  add(paste(nm, "x post"), em(paste(ex, "+ mp + cp")), ex)
  add(paste(nm, "x post, named market x post"), em(paste(ex, "+ hubp + mp + cp")), ex)
  add(paste(nm, "x post, year slopes on 2010-2013 deaths"), em(paste(ex, "+ mp + cp"), PRI), ex)
  add(paste(nm, "x post, year slopes on 1950 size and growth"), em(paste(ex, "+ mp + cp"), POP), ex)
  add(paste(nm, "x post, all three"), em(paste(ex, "+ hubp + mp + cp"), paste0(PRI, POP)), ex)
}
R <- rbindlist(rows)[, z := b / se]
fwrite(R, OUT); options(width = 200); print(R, digits = 3)
