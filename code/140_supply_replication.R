# Section 36's follow-up: does Indiana's supply-side result (107_unsup_late_levels.py, source INlab) replicate elsewhere?
# Each source runs the Indiana test: a binomial regression of a place's fentanyl share of drug cases in a late window on its
# interstate density (SD units within the source), log population and the logit of its earlier heroin share, by HC1. Then with
# the same extra controls as 107 (distress, log prescribing, night lights, urbanicity, population density), and the placebo
# road. Sources (DATA_MANUAL.md; out/supply/source_ledger.csv):
#   INlab  Indiana State Police labs, by offense county; rerun first to check this port against 107's saved estimates.
#   WI     Wisconsin State Crime Laboratories' Drug Case Dashboard, county by year from its query: drug types identified
#          per case, by the year the case closed; no years before 2016, so "earlier" is 2016, just after the 2015.75 arrival.
#   PA     Pennsylvania State Police seizure incidents by county and quarter, opioids only: the share is of opioid incidents,
#          and "earlier" is heroin incidents per capita in 2013-2014, since nearly all opioid incidents were then heroin.
#   VA     Virginia Department of Forensic Science's Seized Drug Dashboard, by its 32 court districts (groups of localities),
#          2012-2026, with the heroin share of 2012-2014, before the 2015.25 arrival.
#   PA overdose network: first responders' suspected drug for overdose victims, 2018-2024.
#   PA NFLIS: DEA's county maps of fentanyl and heroin exhibits, 2017.
#   NIBRS: police incident reports' suspected drug type in every state that reports them (141), "other narcotics" for fentanyl.
# Also, for PA, Indiana's before-and-after form (99's I2) and fentanyl per capita, in incidents and in kilograms. Then the
# three replications pooled by inverse variance, without Indiana.
# Usage:  Rscript code/140_supply_replication.R OUT_CSV [PERMUTATIONS]
suppressMessages({library(data.table); library(fixest)}); setFixest_nthreads(1); setDTthreads(1)
a <- commandArgs(TRUE); OUT <- a[1]; NP <- as.integer(if (length(a) > 1) a[2] else 1999)
ROOT <- Sys.getenv("DATA_ROOT", "data")
RAW <- Sys.getenv("SUPPLY_RAW", file.path(NRD, "ds_data_20261101/raw"))
PL <- fread(file.path(ROOT, "unsup/places.csv"), colClasses = c(place = "character"))
FR <- unique(fread(file.path(ROOT, "swan_mech/frame.csv"), select = c("fips", "econ_distress", "rx_log", "ntl", "urban", "density")), by = "fips")
HW <- fread(Sys.getenv("ROADS", "data/swan_mech/county_roads.csv"), select = c("fips", "highway"))
MORE <- c("econ_distress", "rx_log", "ntl", "urban", "pop_density")

robust <- function(X, y, n = NULL, off = NULL) {   # logit if n is given, otherwise Poisson; robust SEs as 107's statsmodels GLM gives (no n/(n-k) factor)
  m <- if (is.null(n)) glm.fit(X, y, family = poisson(), offset = off) else glm.fit(X, cbind(y, n - y), family = binomial())
  eta <- drop(X %*% m$coefficients) + (if (is.null(off)) 0 else off)
  if (is.null(n)) { mu <- exp(eta); w <- mu; s <- y - mu } else { p <- plogis(eta); w <- n * p * (1 - p); s <- y - n * p }
  B <- solve(crossprod(X * sqrt(w))); V <- B %*% crossprod(X * s) %*% B
  list(b = m$coefficients, se = sqrt(diag(V)))
}

specs <- function(d) {   # d: dens_z, lpop, prior (or NA), fips, one row per place
  if (!"highway" %in% names(d)) {   # counties; Virginia's districts arrive with these built
    d <- merge(d, FR[, .(fips, econ_distress, rx_log, ntl, urban, pop_density = density)], by = "fips", all.x = TRUE)
    d <- merge(d, HW, by = "fips", all.x = TRUE); d[is.na(highway), highway := min(HW$highway)]
  }
  list(none = c("dens_z", "lpop"), prior = c("dens_z", "lpop", "prior"), `prior+more` = c("dens_z", "lpop", "prior", MORE),
       `prior+more+highway` = c("dens_z", "lpop", "prior", MORE, "highway")) -> S
  if ("prior2" %in% names(d)) S$`prior+rx` <- c("dens_z", "lpop", "prior", "prior2")
  list(d = d, S = S)
}

run <- function(source, window, outcome, d, kind = "share", perm_spec = "prior") {
  # d: fips, dens_z, lpop, prior, y, and n (kind "share") or off (kind "rate")
  z <- specs(d); d <- z$d; rows <- list()
  for (ctl in names(z$S)) {
    v <- z$S[[ctl]]; h <- d[complete.cases(d[, c(v, "y"), with = FALSE])]
    if (kind == "share") h <- h[n > 0]
    X <- cbind(1, as.matrix(h[, v, with = FALSE])); colnames(X)[1] <- "(Intercept)"
    f <- if (kind == "share") robust(X, h$y, h$n) else robust(X, h$y, off = h$off)
    p_perm <- NA_real_
    if (ctl == perm_spec && NP > 0) {   # labels shuffled across the source's places
      bs <- replicate(NP, { Xp <- X; Xp[, "dens_z"] <- sample(X[, "dens_z"])
        m <- tryCatch(if (kind == "share") glm.fit(Xp, cbind(h$y, h$n - h$y), family = binomial())$coefficients[["dens_z"]]
                      else glm.fit(Xp, h$y, family = poisson(), offset = h$off)$coefficients[["dens_z"]], error = function(e) NA_real_)
        m })
      p_perm <- (1 + sum(bs >= f$b[["dens_z"]], na.rm = TRUE)) / (1 + sum(!is.na(bs)))
    }
    rows[[ctl]] <- data.table(source, window, outcome, controls = ctl, b = f$b[["dens_z"]], se = f$se[["dens_z"]],
      b_highway = if ("highway" %in% v) f$b[["highway"]] else NA_real_, se_highway = if ("highway" %in% v) f$se[["highway"]] else NA_real_,
      n = nrow(h), events = sum(h$y), r_density_prior = cor(h$dens_z, h$prior, use = "complete.obs"), p_perm_one_sided = p_perm)
  }
  rbindlist(rows)
}

res <- list(); set.seed(20261102)
place <- function(s) PL[source == s, .(place, fips = as.integer(place), pop, dens_z, any_interstate, lpop = log(pop))]

# Indiana, as in 105 and 107: the port's check -----------------------------------------------------------------------------
lab <- fread(file.path(ROOT, "raw/in_isp_lab/drug_submissions_to_indiana_state_police_laboratories.csv"), colClasses = "character", select = c("STATE", "COUNTY_FIPS", "SUBMIT_DATE", "DRUG", "LAB_NUMBER_HASHED"))
lab <- lab[STATE == "IN" & !is.na(suppressWarnings(as.numeric(COUNTY_FIPS)))]
lab[, `:=`(t = as.Date(SUBMIT_DATE, "%m/%d/%Y"), h = grepl("^heroin$", DRUG, ignore.case = TRUE), f = grepl("fentan", DRUG, ignore.case = TRUE))]
cs <- lab[, .(cf = COUNTY_FIPS[1], t = min(t), h = any(h), f = any(f)), by = LAB_NUMBER_HASHED][, `:=`(place = as.character(18000L + as.integer(cf)), year = year(t))]
pre <- cs[year <= 2014, .(h0 = sum(h), n0 = .N), by = place]
il <- fread(file.path(ROOT, "unsup/in_lab.csv"), colClasses = c(place = "character"))
il <- il[as.integer(substr(quarter, 1, 4)) %in% 2018:2020, .(y = sum(fent), n = sum(cases)), by = place]
d <- merge(merge(place("INlab")[!place %in% c("18089", "18127")], pre, by = "place", all.x = TRUE), il, by = "place", all.x = TRUE)   # 103's LAB_OUT: Lake, Porter
for (v in c("h0", "n0", "y", "n")) d[is.na(get(v)), (v) := 0]
d[, prior := log((h0 + .5) / (n0 - h0 + .5))]
res$IN <- run("INlab", "2018-2020", "fentanyl share of cases", d)
op <- cs[year %in% 2018:2020, .(y2 = sum(f), n2 = sum(f | h)), by = place]
d2 <- merge(d, op, by = "place", all.x = TRUE); d2[, `:=`(y = fifelse(is.na(y2), 0L, y2), n = fifelse(is.na(n2), 0L, n2))]
res$INop <- run("INlab", "2018-2020", "fentanyl share of fentanyl plus heroin", d2)

# Wisconsin -----------------------------------------------------------------------------------------------------------------
w <- fread(file.path(RAW, "wi_wscl_drug_cases/20261102/county_year_drug.csv"), col.names = c("county", "year", "drug", "k"))
w <- w[!county %in% c("Generic", "OUT OF STATE") & !is.na(year)]
cp <- fread(file.path(ROOT, "spread/cenpop2010.txt"), colClasses = c(STATEFP = "character", COUNTYFP = "character"), encoding = "Latin-1")[STATEFP == "55"]
key <- function(x) gsub("[^A-Z]", "", toupper(x)); cp[, county_key := key(COUNAME)]; w[, county_key := key(county)]
w <- merge(w, cp[, .(county_key, fips = as.integer(paste0(STATEFP, COUNTYFP)))], by = "county_key", all.x = TRUE)
stopifnot(!anyNA(w$fips))
WD <- c(fentanyl = "Fentanyl/Fentanyl Analogs", heroin = "Heroin")
g <- function(dr, yrs, nm) { x <- w[(dr == "all" | drug == WD[dr]) & year %in% yrs, .(v = sum(k)), by = fips]; setnames(x, "v", nm); x }
fill0 <- function(d, v) { for (x in v) d[is.na(get(x)), (x) := 0]; d }
early <- fill0(merge(merge(place("WI"), g("all", 2016, "a0"), by = "fips", all.x = TRUE), g("heroin", 2016, "h0"), by = "fips", all.x = TRUE), c("a0", "h0"))
early[, prior := log((h0 + .5) / (a0 - h0 + .5))]
for (yrs in list(2018:2020, 2021:2023)) {
  win <- paste0(yrs[1], "-", yrs[3])
  d <- fill0(Reduce(function(x, y) merge(x, y, by = "fips", all.x = TRUE), list(early, g("fentanyl", yrs, "y"), g("all", yrs, "n"), g("heroin", yrs, "her"))), c("y", "n", "her"))
  res[[paste0("WI", win)]] <- run("WI", win, "fentanyl share of drug types", d)
  res[[paste0("WIop", win)]] <- run("WI", win, "fentanyl share of fentanyl plus heroin", copy(d)[, n := y + her])
  res[[paste0("WInoMke", win)]] <- run("WI without Milwaukee", win, "fentanyl share of drug types", d[fips != 55079])
}

# Pennsylvania ---------------------------------------------------------------------------------------------------------------
pa <- fread(file.path(RAW, "pa_psp_opioid_seizures/20261102/opioid_seizures_arrests_wmgc-6qvd.csv"), colClasses = c(`FIPS County Code` = "character"))
pa <- pa[!is.na(`County Code`) & `County Name` != "Out of State" & nzchar(`FIPS County Code`)]
pa[, `:=`(fips = 42000L + as.integer(`FIPS County Code`), year = Year, qn = as.integer(sub("Q", "", Qtr)))]
cast <- function(dd) dcast(dd, fips ~ Drug, value.var = "k", fun.aggregate = sum, fill = 0)
pap <- place("PA")
pr <- cast(pa[year %in% 2013:2014, .(k = sum(`Incident Count`)), by = .(fips, Drug)])
pap <- merge(pap, pr[, .(fips, h0 = Heroin)], by = "fips", all.x = TRUE); pap[is.na(h0), h0 := 0]
pap[, prior := log1p(h0 / (pop / 1e5 * 2))]
for (yrs in list(2018:2020, 2021:2023)) {
  win <- paste0(yrs[1], "-", yrs[3]); e <- cast(pa[year %in% yrs, .(k = sum(`Incident Count`)), by = .(fips, Drug)])
  d <- merge(pap, e, by = "fips", all.x = TRUE); for (v in c("Fentanyl", "Heroin", "Opium")) d[is.na(get(v)), (v) := 0]
  d[, `:=`(y = Fentanyl, n = Fentanyl + Heroin + Opium)]
  res[[paste0("PA", win)]] <- run("PA", win, "fentanyl share of opioid incidents", d)
  d2 <- copy(d)[, off := log(pop * length(yrs))]
  res[[paste0("PArate", win)]] <- run("PA", win, "fentanyl incidents per capita", d2, kind = "rate")
  q <- dcast(pa[year %in% yrs, .(k = sum(`Drug Quantity`, na.rm = TRUE)), by = .(fips, Drug)], fips ~ Drug, value.var = "k", fill = 0)
  d3 <- merge(pap, q[, .(fips, y = Fentanyl)], by = "fips", all.x = TRUE)[, off := log(pop * length(yrs))]; d3[is.na(y), y := 0]
  res[[paste0("PAkg", win)]] <- run("PA", win, "fentanyl kilograms per capita", d3, kind = "rate", perm_spec = "none")
  res[[paste0("PAkgx", win)]] <- run("PA without the county with the most", win, "fentanyl kilograms per capita", d3[-which.max(y)], kind = "rate", perm_spec = "none")
}
# Virginia ------------------------------------------------------------------------------------------------------------------
# DFS's dashboard: submissions by the 32 court districts, year and substance, 2012-2026, from its own query. "Illicit synthetic
# opioids" is mostly fentanyl (patches count as prescription); all is the dashboard's eleven categories together (no marijuana).
# 2012-2014 is before the 2015.25 arrival, so this "earlier" is truly earlier, and the windows are Indiana's.
vt <- fread(file.path(RAW, "va_dfs_seized_drug/20261102/district_year_substance.csv"), col.names = c("district", "year", "substance", "k", "dpop", "rate"))[district != "Virginia"]
vm <- unique(fread(file.path(RAW, "va_dfs_seized_drug/20261102/court_district_localities.csv")), by = c("district", "fips"))
vl <- merge(merge(vm, fread(Sys.getenv("ROADS", "data/swan_mech/county_roads.csv"), select = c("fips", "interstate_km", "highway_km", "area_km2")), by = "fips", all.x = TRUE),
            place("VA")[, .(fips, pop)], by = "fips", all.x = TRUE)
vl <- merge(vl, FR[, .(fips, econ_distress, rx_log, ntl, urban, pop_density = density)], by = "fips", all.x = TRUE)
stopifnot(!anyNA(vl$interstate_km), !anyNA(vl$pop))
wm <- function(x, w) weighted.mean(x, w, na.rm = TRUE)
vd <- vl[, .(km = sum(interstate_km), hkm = sum(highway_km), area = sum(area_km2), pop = sum(pop), any_interstate = as.integer(sum(interstate_km) > 0),
             econ_distress = wm(econ_distress, pop), rx_log = wm(rx_log, pop), ntl = wm(ntl, pop), urban = wm(urban, pop), pop_density = wm(pop_density, pop)), by = district]
vd[, `:=`(fips = NA_integer_, dens_z = as.numeric(scale(log1p(km / area * 100))), highway = as.numeric(scale(log1p(hkm / area * 100))), lpop = log(pop))]
vv <- function(sub, yrs, nm) { x <- vt[(sub == "all" | substance == sub) & year %in% yrs, .(v = sum(k)), by = district]; setnames(x, "v", nm); x }
v0 <- merge(merge(vd, vv("all", 2012:2014, "a0"), by = "district"), vv("Heroin", 2012:2014, "h0"), by = "district")
v0[, prior := log((h0 + .5) / (a0 - h0 + .5))]
stopifnot(nrow(v0) == 32)
for (yrs in list(2018:2020, 2021:2023)) {
  win <- paste0(yrs[1], "-", yrs[3])
  d <- merge(merge(merge(v0, vv("Illicit Synthetic Opioids", yrs, "y"), by = "district"), vv("all", yrs, "n"), by = "district"), vv("Heroin", yrs, "her"), by = "district")
  res[[paste0("VA", win)]] <- run("VA districts", win, "illicit synthetic opioids share of selected drugs", d)
  res[[paste0("VAno", win)]] <- run("VA districts without the 13th (Richmond)", win, "illicit synthetic opioids share of selected drugs", d[district != "13th"])
  res[[paste0("VAop", win)]] <- run("VA districts", win, "illicit synthetic opioids share of those plus heroin", copy(d)[, n := y + her])
}

# DEA's county NFLIS exhibits for Pennsylvania, 2017 ---------------------------------------------------------------------------
# Seized and analyzed fentanyl (with related compounds) and heroin exhibits by county, read off the maps in DEA Philadelphia's
# 2018 Opioid Threat in Pennsylvania (Internet Archive). Lab-confirmed, from all of the state's NFLIS labs, but one year, 1.75 years
# after arrival. Montgomery and Bucks send their drugs to a private lab outside NFLIS, so they are left out. "Earlier" as for PA.
dp <- fread(file.path(RAW, "dea_pa_opioid_reports/20261102/pa_nflis_county_2017.csv"))[!fips %in% c(42091, 42017)]
d <- merge(pap, dp[, .(fips, y = fentanyl_frs_exhibits_2017, n = fentanyl_frs_exhibits_2017 + heroin_exhibits_2017)], by = "fips")
res$DEAPA <- run("PA NFLIS exhibits (DEA maps)", "2017", "fentanyl share of fentanyl plus heroin exhibits", d)

# PA before and after, as 99's I2: county-quarter fentanyl incidents out of opioid incidents, county and quarter effects
Q <- CJ(fips = pap$fips, y = 2013:2023, q = 1:4)
pq <- pa[, .(cases = sum(`Incident Count`), fent = sum(`Incident Count`[Drug == "Fentanyl"])), by = .(fips, y = year, q = qn)]
Q <- merge(merge(Q, pq, by = c("fips", "y", "q"), all.x = TRUE), pap[, .(fips, dens_z, lpop, any_interstate)], by = "fips")
Q[is.na(cases), `:=`(cases = 0L, fent = 0L)]
ARR <- PL[source == "PA", arrival[1]]
Q[, `:=`(quarter = paste0(y, "Q", q), post = pmin(pmax((y + (q - 1) / 4 + .25 - ARR) / .25, 0), 1))]
for (e in c("dens_z", "any_interstate")) {
  h <- Q[cases > 0][, x := get(e) * post]
  m <- fepois(fent ~ x | fips + quarter + quarter[lpop], h, offset = ~log(cases), cluster = ~fips, notes = FALSE)
  res[[paste0("PAfe", e)]] <- data.table(source = "PA", window = "2013-2023", outcome = "before and after, within county", controls = paste0("I2 on ", e),
    b = coef(m)[["x"]], se = se(m)[["x"]], n = m$nobs, events = sum(h$fent), events_before = sum(h[post == 0]$fent))
}

# Pennsylvania Overdose Information Network --------------------------------------------------------------------------------------
# Police and other first responders' suspected drug for each overdose victim, by county of the incident, 2018 to November 2024
# (Open Data PA hbkk-dwy3 as the Internet Archive kept it on 2024-11-02; the portal now shows a dashboard instead). Voluntary
# reporting. "Earlier" is the state police's heroin incidents per capita in 2013-2014, as for PA above.
od <- fread(file.path(RAW, "pa_odin_overdose/20261102/odin_hbkk-dwy3_rows_20241102.csv"), select = c("Incident ID", "Incident Date", "Victim ID", "Susp OD Drug Desc", "Incident County FIPS Code", "Incident State"),
            col.names = c("inc", "date", "vic", "drug", "cf", "state"))
od <- od[state == "Pennsylvania" & !is.na(cf)][, `:=`(year = as.integer(sub(".*/", "", date)), fips = 42000L + as.integer(cf))]
ov <- od[, .(fent = any(grepl("FENTANYL", drug)), her = any(drug == "HEROIN"), known = any(!drug %in% c("UNKNOWN", ""))), by = .(inc, vic, year, fips)]
for (yrs in list(2018:2020, 2021:2023)) {
  win <- paste0(yrs[1], "-", yrs[3])
  d <- fill0(merge(pap, ov[year %in% yrs, .(y = sum(fent), n = sum(known), her = sum(her)), by = fips], by = "fips", all.x = TRUE), c("y", "n", "her"))
  res[[paste0("ODIN", win)]] <- run("PA overdose network", win, "suspected fentanyl share of victims with a named drug", d)
  res[[paste0("ODINop", win)]] <- run("PA overdose network", win, "suspected fentanyl share of fentanyl plus heroin victims", copy(d)[, n := y + her])
}

# NIBRS, the national version --------------------------------------------------------------------------------------------------
# 141's county-year counts of drug-seizure incidents by suspected drug type. NIBRS has no fentanyl code, so the outcome is "other
# narcotics", where agencies put fentanyl and also prescription opioids; "earlier" adds that type's own earlier share ("prior+rx").
# Each state runs alone, with interstate density in its own SD units, in Indiana's windows counted from its own arrival date
# (floor of the date + 3 to + 5, and + 6 to + 8, ending by 2025), against its years wholly before arrival from 2010. Counties need
# 10 incidents in the window and before. The states are then pooled by inverse variance.
NIB <- file.path(NRD, "nibrs_data_20261102/derived/nibrs_county_year_drug.csv")
if (file.exists(NIB)) {
  nb <- fread(NIB)
  AR <- fread(file.path(ROOT, "swan_mech/arrival_halfyear.csv"), select = c("st_fips", "arr_p1_persist"))
  FI <- unique(fread(file.path(ROOT, "swan_mech/frame.csv"), select = c("fips", "st", "interstate")), by = "fips")
  pops <- rbind(fread(file.path(ROOT, "swan_mech/wonder_mcd_synth_t404.tsv"), select = c("fips", "year", "population"))[year %in% 2010:2017],
                fread(file.path(ROOT, "swan_mech/wonder_sr_synth_2018_2024.tsv"), select = c("fips", "year", "population"))[year %in% 2018:2024])
  CP <- pops[, .(pop = mean(as.numeric(population), na.rm = TRUE)), by = fips]
  nk <- function(code, yrs, nm) { x <- nb[suspected_drug_code == code & year %in% yrs, .(v = sum(incidents)), by = fips]; setnames(x, "v", nm); x }
  nres <- list()
  for (sf in sort(unique(nb$fips %/% 1000))) {
    arr <- AR[st_fips == sf, arr_p1_persist]; if (!length(arr) || is.na(arr)) next
    a0 <- floor(arr); pre <- 2010:(a0 - 1); if (a0 - 1 < 2010) next
    base <- merge(FI[st == sf, .(fips, interstate)], CP, by = "fips")[pop > 0]
    base <- Reduce(function(x, y) merge(x, y, by = "fips", all.x = TRUE), list(base, nk("_NONMJ", pre, "n0"), nk("D", pre, "h0"), nk("H", pre, "o0")))
    base <- fill0(base, c("n0", "h0", "o0"))[n0 >= 10]
    base[, `:=`(prior = log((h0 + .5) / (n0 - h0 + .5)), prior2 = log((o0 + .5) / (n0 - o0 + .5)), lpop = log(pop))]
    for (k in list(c("Indiana's window", 3, 5), c("later", 6, 8))) {
      yrs <- (a0 + as.integer(k[2])):(a0 + as.integer(k[3])); if (max(yrs) > 2025) next
      d <- fill0(Reduce(function(x, y) merge(x, y, by = "fips", all.x = TRUE), list(base, nk("H", yrs, "y"), nk("_NONMJ", yrs, "n"), nk("_OPIOID", yrs, "op"))), c("y", "n", "op"))[n >= 10]
      if (nrow(d) < 15) next
      d[, dens_z := as.numeric(scale(interstate))]
      lab <- paste0(k[1], " (", min(yrs), "-", max(yrs), ")")
      nres[[paste(sf, k[1])]] <- run(paste0("NIBRS state ", sf), lab, "other narcotics share of non-marijuana drug incidents", d, perm_spec = "none")
      nres[[paste(sf, k[1], "op")]] <- run(paste0("NIBRS state ", sf), lab, "other narcotics share of opioid incidents", copy(d)[, n := op], perm_spec = "none")
    }
  }
  nr <- rbindlist(nres, fill = TRUE)[is.finite(se) & se > 0]
  nr[, kind := sub(" \\(.*", "", window)]
  pooled <- nr[, .(source = "NIBRS pooled", window = kind[1], b = sum(b / se^2) / sum(1 / se^2), se = 1 / sqrt(sum(1 / se^2)), n = sum(n), events = sum(events), states = .N),
               by = .(kind, outcome, controls)][, kind := NULL]
  res$NIBRS <- nr[, !"kind"]; res$NIBRSpool <- pooled
}

r <- rbindlist(res, fill = TRUE)
# The replications pooled by inverse variance, leaving Indiana out: each source's closest match to Indiana's window, and its later one.
SHARE <- c(WI = "fentanyl share of drug types", `VA districts` = "illicit synthetic opioids share of selected drugs", PA = "fentanyl share of opioid incidents")
pool <- function(lab, wins) rbindlist(lapply(unique(r$controls[r$controls %in% c("none", "prior", "prior+more", "prior+more+highway")]), function(ctl) {
  x <- rbindlist(lapply(names(SHARE), function(s) r[source == s & outcome == SHARE[[s]] & window == wins[[s]] & controls == ctl]))
  w <- 1 / x$se^2; data.table(source = "pooled: WI, VA, PA", window = lab, outcome = "fentanyl share, each source's own", controls = ctl, b = sum(w * x$b) / sum(w), se = 1 / sqrt(sum(w)), n = sum(x$n), events = sum(x$events)) }))
r <- rbind(r, pool("Indiana's window (2018-20)", list(WI = "2018-2020", `VA districts` = "2018-2020", PA = "2018-2020")),
           pool("later (2021-23)", list(WI = "2021-2023", `VA districts` = "2021-2023", PA = "2021-2023")), fill = TRUE)
r[, `:=`(z = b / se, ratio_per_sd = exp(b))]
fwrite(r, OUT); print(r[, .(source, window, outcome, controls, b = round(b, 3), se = round(se, 3), z = round(z, 2), ratio = round(ratio_per_sd, 3), n, events, p_perm_one_sided, b_highway = round(b_highway, 3))], nrows = 200)
message("check against 107's INlab: prior 0.18095 (0.08889), none 0.16144 (0.10189), prior+more 0.21418 (0.07656), +highway 0.15791 (0.09787)")
