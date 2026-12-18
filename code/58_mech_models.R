# Section 26 tests: mail dose (M), first-wave pills (F), people flows (P), composition (K), state-policy moderators (S) and
# onset timing (T). Section 17 model: 2010-2024 panel, section 14 arrival dates, Poisson with county + state x year +
# urban-rural x year FE, interstate, mail and courier x post in every model, controls D (C as a sensitivity), suppressed cells
# = 5 (bounds 1 and 9), SEs clustered by state.
# Inputs: 57_mech_inputs.py.
# Usage: Rscript 58_mech_models.R IN_DIR OUT_DIR [M|F|P|K|S|T|all]
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; O <- a[2]; TEST <- if (length(a) > 2) a[3] else "all"
dir.create(O, showWarnings = FALSE, recursive = TRUE)
setFixest_nthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
run <- function(x) TEST %in% c(x, "all")

base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near, hub_near)], by = "fips")
base <- merge(base, fread(file.path(I, "mech_county.csv"))[, .(fips, pills_z, prime_z, hisp_z, nhblack_z)], by = "fips", all.x = TRUE)
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"   # half-year arrival dates (arr_p1_persist)
arr_read <- function(I, keep_state = FALSE) {
  a <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, state, arrival = arr_share1)]
  if (HY) { hf <- file.path(I, "arrival_halfyear.csv")
    stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
    h <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist, sd = arr_p1_persist_sd)]
    if (nzchar(Sys.getenv("ARRIVAL_DROP_SD"))) h <- h[sd <= 1]   # sensitivity: drop the six states with SD above a year
    a <- merge(a[, .(st, state)], h[, .(st, arrival)], by = "st") }
  if (keep_state) a else a[, .(st, arrival)] }
arr <- arr_read(I, keep_state = TRUE)
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], arr, by = "st")
f <- merge(f, fread(file.path(I, "mech_dose.csv")), by = c("fips", "year"), all.x = TRUE)
if (nzchar(Sys.getenv("MECH_SMOKE"))) f <- f[st %in% sort(unique(st))[1:12]]   # code check only
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
cat("test:", TEST, "| counties:", uniqueN(f$fips), "| county-years:", nrow(f), "| suppressed share:", round(mean(f$supp), 3), "\n")

SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
SLK <- c(C = "year[econ_distress, rx_log, prime_z, hisp_z, nhblack_z]",
         D = "year[econ_distress, rx_log, ntl, urban, density, prime_z, hisp_z, nhblack_z]")
V <- list(main = list(ctl = "D", v = 5, to = 2024), fill1 = list(ctl = "D", v = 1, to = 2024),
          fill9 = list(ctl = "D", v = 9, to = 2024), C = list(ctl = "C", v = 5, to = 2024),
          to2019 = list(ctl = "D", v = 5, to = 2019))
CTRL <- "ip + mp + cp"
fitv <- function(rhs, d, vn, slopes = SL) {
  s <- V[[vn]]; d <- copy(d[year <= s$to]); d[supp == TRUE, deaths := s$v]
  fepois(as.formula(paste("deaths ~", rhs, "| fips + sy + uy +", slopes[[s$ctl]])), d, offset = ~log(wpop), cluster = ~st, notes = FALSE) }
M_ <- list(); S_ <- list()   # every coefficient; the test statistics
add <- function(m, test, vn) { ct <- coeftable(m)
  M_[[length(M_) + 1]] <<- data.table(test = test, variant = vn, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m)) }
row <- function(label, vn, b, s, dir, ...) S_[[length(S_) + 1]] <<- data.table(stat = label, variant = vn, b = b, se = s,
  p_one_sided = pnorm(b / s, lower.tail = dir == "-"), predicted = dir, ...)
stat <- function(label, vn, m, term, dir) {
  if (!term %in% names(coef(m))) return(row(label, vn, NA_real_, NA_real_, dir, note = "term dropped"))
  row(label, vn, unname(coef(m)[term]), sqrt(vcov(m)[term, term]), dir) }
dstat <- function(label, vn, m, t1, t2, dir) { V2 <- vcov(m)   # t1 minus t2
  row(label, vn, unname(coef(m)[t1] - coef(m)[t2]), sqrt(V2[t1, t1] + V2[t2, t2] - 2 * V2[t1, t2]), dir) }
chg <- function(label, vn, m0, m1, term) { b0 <- unname(coef(m0)[term]); b1 <- unname(coef(m1)[term])   # m0 -> m1, same sample
  row(label, vn, b1, sqrt(vcov(m1)[term, term]), "+", b_before = b0, change = (b1 - b0) / b0) }

# M. Mail dose ------------------------------------------------------------------------------------
if (run("M")) {
  d <- f[!is.na(mail_dose)]
  d[, `:=`(md = mail_near * mail_dose, mpd = mail_near * post * mail_dose,
           mp_early = mail_near * post * (year <= 2019), mp_late = mail_near * post * (year >= 2020),
           hp = hub_near * post, hd = hub_near * hub_dose, hpd = hub_near * post * hub_dose)]
  for (vn in names(V)) {
    m <- fitv(paste(CTRL, "+ md + mpd"), d, vn); add(m, "M1", vn); stat("M1 mail x post x dose", vn, m, "mpd", "+")
    if (vn != "to2019") { m <- fitv("ip + cp + mp_early + mp_late", d, vn); add(m, "M2", vn)
      dstat("M2 mail x post, 2020-24 minus 2010-19", vn, m, "mp_late", "mp_early", "-") } }
  dd <- d[!(year %in% 2020:2021)]
  m <- fitv(paste(CTRL, "+ md + mpd"), dd, "main"); add(m, "M1", "drop2020_21"); stat("M1 mail x post x dose", "drop2020_21", m, "mpd", "+")
  m <- fitv("ip + cp + mp_early + mp_late", dd, "main"); add(m, "M2", "drop2020_21")
  dstat("M2 mail x post, 2020-24 minus 2010-19", "drop2020_21", m, "mp_late", "mp_early", "-")
  m <- fitv(paste(CTRL, "+ hp + hd + hpd"), d, "main"); add(m, "M express hubs x freight dose", "main")
}

# F. First-wave pills -----------------------------------------------------------------------------
if (run("F")) {
  d <- f[!is.na(pills_z)]
  d[, `:=`(pp = pills_z * post, ipp = interstate * post * pills_z, mpp = mail_near * post * pills_z)]
  for (vn in names(V)) {
    m <- fitv(paste(CTRL, "+ pp + ipp + mpp"), d, vn); add(m, "F", vn)
    stat("F1 interstate x post x pills", vn, m, "ipp", "+"); stat("F1 mail x post x pills", vn, m, "mpp", "+")
    stat("F2 pills x post", vn, m, "pp", "+") }
  d <- copy(f)[, pmiss := as.integer(is.na(pills_z))][, pills_i := fifelse(is.na(pills_z), median(pills_z, na.rm = TRUE), pills_z), by = st]
  d[, `:=`(pp = pills_i * post, ipp = interstate * post * pills_i, mpp = mail_near * post * pills_i, missp = pmiss * post)]
  m <- fitv(paste(CTRL, "+ pp + ipp + mpp + missp"), d, "main"); add(m, "F", "impute_state_median")
  stat("F1 interstate x post x pills", "impute_state_median", m, "ipp", "+"); stat("F1 mail x post x pills", "impute_state_median", m, "mpp", "+")
  stat("F2 pills x post", "impute_state_median", m, "pp", "+")
}

# P. Goods or people ------------------------------------------------------------------------------
if (run("P")) {
  r5 <- f[, .(fips, year, r = fifelse(supp, 5, deaths) / wpop * 1e5)]
  expo <- function(sh, from, to, nm) {   # E(c, t) = sum over j of s(c, j) r(j, t - 1)
    x <- merge(sh, r5[, .(j = fips, year = year + 1L, r)], by.x = from, by.y = "j", allow.cartesian = TRUE)
    setnames(x[, .(E = sum(s * r)), by = c(to, "year")], c(to, "E"), c("fips", nm)) }
  Ec <- expo(fread(file.path(I, "commute_shares.csv")), "work_fips", "res_fips", "Ecom")
  Em <- expo(fread(file.path(I, "migration_shares.csv")), "orig_fips", "dest_fips", "Emig")
  nb <- fread(file.path(I, "neighbours_queen.csv"))
  lagnb <- merge(nb, r5[, .(j = fips, year = year + 1L, r)], by = "j", allow.cartesian = TRUE)[, .(nbr_lag = mean(r)), by = .(fips = i, year)]
  d <- Reduce(function(x, y) merge(x, y, by = c("fips", "year"), all.x = TRUE), list(f[year >= 2011], Ec, Em, lagnb))
  d[is.na(Ecom), Ecom := 0]; d[is.na(Emig), Emig := 0]; d[, nbr_lag := log1p(fifelse(is.na(nbr_lag), 0, nbr_lag))]
  d[, `:=`(Ez = (Ecom - mean(Ecom)) / sd(Ecom), Emz = (Emig - mean(Emig)) / sd(Emig))]
  for (vn in names(V)) {
    m0 <- fitv(paste(CTRL, "+ nbr_lag"), d, vn); m1 <- fitv(paste(CTRL, "+ nbr_lag + Ez"), d, vn)
    add(m0, "P without E", vn); add(m1, "P with commuting E", vn)
    stat("P1 commuting exposure", vn, m1, "Ez", "+")
    chg("P2 interstate x post, with E", vn, m0, m1, "ip"); chg("P2 mail x post, with E", vn, m0, m1, "mp") }
  m0 <- fitv(paste(CTRL, "+ nbr_lag"), d, "main"); m1 <- fitv(paste(CTRL, "+ nbr_lag + Emz"), d, "main")
  add(m1, "P with migration E (secondary)", "main"); stat("P1 migration exposure (secondary)", "main", m1, "Emz", "+")
  chg("P2 interstate x post, with migration E (secondary)", "main", m0, m1, "ip"); chg("P2 mail x post, with migration E (secondary)", "main", m0, m1, "mp")
}

# K. Population composition -----------------------------------------------------------------------
if (run("K")) {
  d <- f[!is.na(prime_z)]
  for (vn in names(V)) {
    m0 <- fitv(CTRL, d, vn); m1 <- fitv(CTRL, d, vn, slopes = SLK)
    add(m0, "K base controls", vn); add(m1, "K plus composition slopes", vn)
    chg("K1 interstate x post", vn, m0, m1, "ip"); chg("K1 mail x post", vn, m0, m1, "mp") }
}

# S. State policy moderators ----------------------------------------------------------------------
if (run("S")) {
  pol <- fread(file.path(I, "state_policy_year.csv"))
  P5 <- c(exp = "medicaid_exp", pdmp = "pdmp_mandate", nal = "nal_any", gsl = "gsl_immunity", pa = "bup_pa_removed")
  pm <- merge(arr[, .(state, year = arrival - 1L)], pol, by = c("state", "year"), all.x = TRUE)
  for (k in names(P5)) { v <- P5[[k]]
    set(pm, j = paste0(k, "_pre"), value = pm[[paste0(v, "_filled")]])
    set(pm, j = paste0(k, "_flag"), value = as.integer(is.na(pm[[v]]) & !is.na(pm[[paste0(v, "_filled")]]))) }
  cat("\npolicy status on July 1 of the year before arrival (flag = carried forward past source coverage):\n")
  print(pm[, c("state", "year", paste0(names(P5), "_pre"), paste0(names(P5), "_flag")), with = FALSE], nrows = 60)
  d <- merge(f, pm[, c("state", paste0(names(P5), "_pre")), with = FALSE], by = "state")
  for (k in names(P5)) { d[, paste0("ip_", k) := interstate * post * get(paste0(k, "_pre"))]
    d[, paste0("mp_", k) := mail_near * post * get(paste0(k, "_pre"))] }
  for (vn in names(V)) {
    m <- fitv(paste(CTRL, "+ ip_exp"), d, vn); add(m, "S1 Medicaid expansion", vn); stat("S1 interstate x post x expansion", vn, m, "ip_exp", "-")
    m <- fitv(paste(CTRL, "+ ip_pdmp"), d, vn); add(m, "S2 PDMP mandate", vn); stat("S2 interstate x post x PDMP mandate", vn, m, "ip_pdmp", "+") }
  for (k in c("nal", "gsl", "pa")) { m <- fitv(paste0(CTRL, " + ip_", k, " + mp_", k), d, "main"); add(m, paste("S", P5[[k]]), "main") }
  m <- fitv(paste(CTRL, "+ mp_exp + mp_pdmp"), d, "main"); add(m, "S mail x expansion, mail x PDMP", "main")
  m <- fitv(paste(CTRL, "+ ip_exp + ip_pdmp + ip_nal + ip_gsl + ip_pa"), d, "main"); add(m, "S joint (sensitivity)", "main")
}

# T. Earlier or deeper ----------------------------------------------------------------------------
if (run("T")) {
  lo <- f[, .(fips, year, arrival, rate_lo = fifelse(supp, 1, deaths) / wpop * 1e5)]
  onset_of <- function(th) lo[year >= floor(arrival) & rate_lo >= th, .(onset = min(year)), by = fips]
  cv <- unique(f[, .(fips, st, interstate, mail_near, courier, econ_distress, rx_log, ntl, urban, density)])
  XS <- c(D = "interstate + mail_near + courier + econ_distress + rx_log + ntl + urban + density",
          C = "interstate + mail_near + courier + econ_distress + rx_log")
  for (th in c(10, 5, 20)) {
    on <- onset_of(th)
    h <- merge(lo[year >= floor(arrival), .(fips, year)], on, by = "fips", all.x = TRUE)[is.na(onset) | year <= onset]
    h <- merge(h[, event := as.integer(!is.na(onset) & year == onset)], cv, by = "fips")
    for (ctl in if (th == 10) c("D", "C") else "D") for (to in if (th == 10 && ctl == "D") c(2024, 2019) else 2024) {
      m <- feglm(as.formula(paste("event ~", XS[[ctl]], "| st + year")), h[year <= to], family = binomial(link = "cloglog"), cluster = ~st, notes = FALSE)
      vn <- sprintf("threshold%d_%s_to%d", th, ctl, to); add(m, "T1 onset hazard", vn)
      stat("T1 interstate (onset hazard)", vn, m, "interstate", "+"); stat("T1 mail (onset hazard)", vn, m, "mail_near", "+") } }
  on <- onset_of(10)
  cat("counties reaching onset (10 per 100,000, lower bound):", nrow(on), "of", uniqueN(f$fips), "\n")
  d <- merge(f, on, by = "fips")[, o3 := as.integer(year - onset >= 3)][, `:=`(i3 = interstate * o3, m3 = mail_near * o3)]
  for (vn in names(V)) { m <- fitv(paste(CTRL, "+ o3 + i3 + m3"), d, vn); add(m, "T2 after own onset", vn)
    stat("T2 interstate x 3+ years after own onset", vn, m, "i3", "+") }
}

M_ <- rbindlist(M_); S_ <- rbindlist(S_, fill = TRUE)
if (any(grepl("^S[12] ", S_$stat))) S_[grepl("^S[12] ", stat) & variant == "main", p_holm := p.adjust(p_one_sided, "holm")]
fwrite(M_, file.path(O, sprintf("mech_models_%s.csv", TEST))); fwrite(S_, file.path(O, sprintf("mech_tests_%s.csv", TEST)))
cat("\n== Statistics ==\n"); print(S_, digits = 3, nrows = 500)
