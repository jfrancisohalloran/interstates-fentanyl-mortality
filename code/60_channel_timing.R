# Channel-timing tests. X1: mail x post in early-arrival states (arrival <= 2018) minus late-arrival states (2019-21). X2:
# early-arrival states, mail x post in 2020-24 minus 2014-18 (2019 its own term). X3: early-arrival states, (DHE minus non-DHE)
# x post in 2020-24 minus the same in 2014-18. X4: all states, DHE x post in 2020-24 minus 2014-18. Section 17 model: 2010-2024
# panel, section 14 arrival dates, Poisson with county + state x year + urban-rural x year FE, controls D (C as a sensitivity),
# suppressed cells = 5 (bounds 1 and 9), SEs clustered by state. Corridor densities as in 45_corridor_models.R (section 22).
# Inputs: 57_mech_inputs.py.
# Usage: Rscript 60_channel_timing.R IN_DIR OUT_DIR
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; O <- a[2]
dir.create(O, showWarnings = FALSE, recursive = TRUE)
setFixest_nthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))

base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(I, "dhe_corridors.csv"))[, .(fips, dhe_km, non_km, aux_km, ca99_km, area_km2, presence)], by = "fips")
ld <- function(km) log1p(km / base$area_km2 * 100)
sdt <- sd(ld(base$dhe_km - base$ca99_km + base$non_km + base$aux_km))
base[, `:=`(dhe = ld(dhe_km) / sdt, non = ld(non_km) / sdt, aux = ld(aux_km) / sdt,
            pdhe = as.integer(presence == "dhe"), pnon = as.integer(presence == "non_only"))]
arr <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = as.integer(year >= arrival),
         early = as.integer(arrival <= 2018), early19 = as.integer(arrival <= 2019),
         p1 = as.integer(year <= 2018), p19 = as.integer(year == 2019), p2 = as.integer(year >= 2020))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, np = non * post, ap = aux * post,
         mp_e = mail_near * post * early, mp_l = mail_near * post * (1 - early),
         mp_e19 = mail_near * post * early19, mp_l19 = mail_near * post * (1 - early19))]
for (v in c("mail_near", "dhe", "non", "pdhe", "pnon")) for (p in c("p1", "p19", "p2"))
  f[, paste0(v, "_", p) := get(v) * post * get(p)]
cat("counties:", uniqueN(f$fips), "| early-arrival states:", uniqueN(f[early == 1, st]), "| late:", uniqueN(f[early == 0, st]),
    "| presence:", paste(names(table(base$presence)), table(base$presence), collapse = ", "), "\n")

SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
V <- list(main = list(ctl = "D", v = 5), fill1 = list(ctl = "D", v = 1), fill9 = list(ctl = "D", v = 9), C = list(ctl = "C", v = 5))
fitv <- function(rhs, d, vn) { s <- V[[vn]]; d <- copy(d); d[supp == TRUE, deaths := s$v]
  fepois(as.formula(paste("deaths ~", rhs, "| fips + sy + uy +", SL[[s$ctl]])), d, offset = ~log(wpop), cluster = ~st, notes = FALSE) }
M_ <- list(); S_ <- list()
add <- function(m, test, vn) { ct <- coeftable(m)
  M_[[length(M_) + 1]] <<- data.table(test = test, variant = vn, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m)) }
lstat <- function(label, vn, m, w, dir) {   # linear combination sum(w * b), one-sided in the predicted direction
  stopifnot(all(names(w) %in% names(coef(m))))
  b <- sum(w * coef(m)[names(w)]); s <- sqrt(drop(t(w) %*% vcov(m)[names(w), names(w)] %*% w))
  S_[[length(S_) + 1]] <<- data.table(stat = label, variant = vn, b = b, se = s, p_one_sided = pnorm(b / s, lower.tail = dir == "-"), predicted = dir) }

for (vn in names(V)) {
  m <- fitv("ip + cp + mp_e + mp_l", f, vn); add(m, "X1", vn)
  lstat("X1 mail x post, early minus late states", vn, m, c(mp_e = 1, mp_l = -1), "+")
  e <- f[early == 1]
  m <- fitv("ip + cp + mail_near_p1 + mail_near_p19 + mail_near_p2", e, vn); add(m, "X2", vn)
  lstat("X2 mail x post, 2020-24 minus 2014-18 (early states)", vn, m, c(mail_near_p2 = 1, mail_near_p1 = -1), "-")
  m <- fitv("dhe_p1 + dhe_p19 + dhe_p2 + non_p1 + non_p19 + non_p2 + ap + mp + cp", e, vn); add(m, "X3", vn)
  lstat("X3 (DHE - non) x post, 2020-24 minus 2014-18 (early states)", vn, m, c(dhe_p2 = 1, non_p2 = -1, dhe_p1 = -1, non_p1 = 1), "+")
  m <- fitv("dhe_p1 + dhe_p19 + dhe_p2 + np + ap + mp + cp", f, vn); add(m, "X4", vn)
  lstat("X4 DHE x post, 2020-24 minus 2014-18 (all states)", vn, m, c(dhe_p2 = 1, dhe_p1 = -1), "+")
}
# sensitivities: 2019 arrivals counted as early (X1); presence version (X3, X4)
m <- fitv("ip + cp + mp_e19 + mp_l19", f, "main"); add(m, "X1", "early_includes_2019")
lstat("X1 mail x post, early minus late states", "early_includes_2019", m, c(mp_e19 = 1, mp_l19 = -1), "+")
m <- fitv("pdhe_p1 + pdhe_p19 + pdhe_p2 + pnon_p1 + pnon_p19 + pnon_p2 + mp + cp", f[early == 1], "main"); add(m, "X3", "presence")
lstat("X3 (DHE - non) x post, 2020-24 minus 2014-18 (early states)", "presence", m, c(pdhe_p2 = 1, pnon_p2 = -1, pdhe_p1 = -1, pnon_p1 = 1), "+")
m <- fitv("pdhe_p1 + pdhe_p19 + pdhe_p2 + pnon_p1 + pnon_p19 + pnon_p2 + mp + cp", f, "main"); add(m, "X4", "presence")
lstat("X4 DHE x post, 2020-24 minus 2014-18 (all states)", "presence", m, c(pdhe_p2 = 1, pdhe_p1 = -1), "+")

M_ <- rbindlist(M_); S_ <- rbindlist(S_)
fwrite(M_, file.path(O, "timing_models.csv")); fwrite(S_, file.path(O, "timing_tests.csv"))
cat("\n== Statistics ==\n"); print(S_, digits = 3, nrows = 100)
cat("\n== Period terms, main ==\n"); print(M_[variant == "main"], digits = 3, nrows = 100)
