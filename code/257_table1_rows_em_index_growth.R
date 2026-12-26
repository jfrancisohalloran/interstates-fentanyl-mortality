# Two more of Table 1's national rows under the censored likelihood: economic distress measured in 2008-2012: the year slopes
#   use code/256's rebuilt index in place of the 2000 index (as code/201); ports of entry and suburbanization: the
#   border-supply measure x post beside the interstate term, and year slopes on population growth from 2000 to 2010 (as 83's E2
#   "both"). The growth file of the original run was not found, so growth is rebuilt here as the log of WONDER's 2010 county
#   population over the 2000 census population in this paper's county file (out/county_analysis.csv), standardized, with the
#   median for a county missing either. Under the 1%-persist date and the 0.5% date. Same EM and stopping rule as code/252.
# Usage: Rscript code/257_table1_rows_em_index_growth.R IN_DIR INDEX_CSV COUNTY_ANALYSIS_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; OUT <- a[4]; setFixest_nthreads(4)
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density, f1_border_flow)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
ix <- fread(a[2], colClasses = c(fips = "character"))[, .(fips = as.integer(fips), index_2010)]
base <- merge(base, ix, by = "fips", all.x = TRUE)
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
ca <- fread(a[3])[, .(fips = as.integer(fips), pop2000)]
g <- merge(w[year == 2010, .(fips, p10 = wpop)], ca, by = "fips")[, growth := log(p10 / pop2000)]
base <- merge(base, g[, .(fips, growth)], by = "fips", all.x = TRUE)
base[, growth_z := as.numeric(scale(fifelse(is.na(growth) | !is.finite(growth), median(growth, na.rm = TRUE), growth)))]
cat(sprintf("counties %d; without the 2008-2012 index %d; without growth %d; r(2000 index, 2008-2012 index) %.3f; growth median %.3f\n",
            nrow(base), base[is.na(index_2010), .N], base[is.na(growth), .N], cor(base$econ_distress, base$index_2010, use = "complete.obs"), median(base$growth, na.rm = TRUE)))
AR <- fread(file.path(I, "arrival_halfyear.csv"))
k <- 1:9; lfk <- lgamma(k + 1)
etrunc <- function(mu) { lp <- outer(log(pmax(mu, 1e-10)), k) - matrix(lfk, length(mu), 9, byrow = TRUE)
  lp <- lp - apply(lp, 1, max); p <- exp(lp); drop(p %*% k) / rowSums(p) }
em <- function(d, rhs, ct, tol = 1e-8, maxit = 3000) { d <- copy(d); d[, y := fifelse(supp, 5, dd)]; old <- Inf
  fml <- as.formula(paste("y ~", rhs, "| fips + sy + uy +", ct))
  for (it in 1:maxit) { m <- fepois(fml, d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    mu <- predict(m, newdata = d); s <- d$supp & !is.na(mu); d[s, y := etrunc(mu[s])]
    b <- coef(m)[1]; if (abs(b - old) < tol) break; old <- b }
  m }
rows <- list()
for (ac in c("arr_p1_persist", "arr_p05")) {
  d <- merge(merge(w, base, by = "fips")[wpop > 0], AR[, .(st = st_fips, arrival = get(ac))], by = "st")
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, bp = f1_border_flow * post)]
  for (v in list(c("economic distress measured in 2008-2012", "ip + mp + cp", "year[index_2010, rx_log, ntl, urban, density]"),
                 c("suburbanization (year slopes on 2000-2010 growth)", "ip + mp + cp", "year[econ_distress, rx_log, ntl, urban, density, growth_z]"),
                 c("ports of entry and suburbanization", "ip + bp + mp + cp", "year[econ_distress, rx_log, ntl, urban, density, growth_z]"))) {
    dd_ <- if (grepl("2008", v[1])) d[!is.na(index_2010)] else d
    m <- em(dd_, v[2], v[3]); rows[[length(rows) + 1]] <- data.table(clock = ac, row = v[1], b = coef(m)["ip"], se = se(m)["ip"], n = nobs(m)) } }
R <- rbindlist(rows)[, z := b / se]; fwrite(R, OUT); print(R, digits = 3)
