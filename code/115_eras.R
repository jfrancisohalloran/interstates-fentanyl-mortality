# Test 1 (SCOPING_theory_tests.md, two eras of supply): Table 1's model (77_table1.R main: half-year clock, WONDER
# synthetic-opioid deaths 2010-2024 with suppressed cells at 5, county + state x year + urban-rural x year effects, year slopes
# on controls D, SEs clustered by state) with each channel split by era: interstate, mail and broadband (households with cable,
# fiber or DSL, ACS 2013-2017, SD units; 114_test1_measures.py) x post, early (2017 and before) and late (2018 on). The two-era
# theory (mail-order and online supply first, cartel trafficking later) predicts mail and broadband terms larger early and the
# interstate term larger late; urban confounding predicts constant terms. Contrasts: D_ip = ip_late - ip_early; D_mp = mp_early
# - mp_late; D_bp = bp_early - bp_late; D_mail_vs_ip and D_bb_vs_ip = (x_early - x_late) - (ip_early - ip_late), which net out
# what take-off timing does to every early term. Variant "analog": mail and broadband x post x the state's analogue share of
# fentanyl reports that year (NFLIS), instead of the era split.
# Usage: ARRIVAL_CLOCK=halfyear Rscript 115_eras.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
bb <- fread(file.path(I, "test1_county.csv"))[, .(fips, bb = as.numeric(scale(bb_acs)))]
base <- merge(base, bb, by = "fips")
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], h, by = "st")[supp == TRUE, deaths := 5]
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1), early = as.numeric(year <= 2017))]
f[, `:=`(ip_e = interstate * post * early, ip_l = interstate * post * (1 - early), mp_e = mail_near * post * early,
         mp_l = mail_near * post * (1 - early), bp_e = bb * post * early, bp_l = bb * post * (1 - early), cp = courier * post)]
D <- "year[econ_distress, rx_log, ntl, urban, density]"
m <- fepois(as.formula(paste("deaths ~ ip_e + ip_l + mp_e + mp_l + bp_e + bp_l + cp | fips + sy + uy +", D)), f,
            offset = ~log(wpop), cluster = ~st, notes = FALSE)
b <- coef(m); V <- vcov(m)
con <- function(w) { w <- w[names(b)]; w[is.na(w)] <- 0; c(b = sum(w * b), se = sqrt(drop(t(w) %*% V %*% w))) }
cs <- list(D_ip = c(ip_l = 1, ip_e = -1), D_mp = c(mp_e = 1, mp_l = -1), D_bp = c(bp_e = 1, bp_l = -1),
           D_mail_vs_ip = c(mp_e = 1, mp_l = -1, ip_e = -1, ip_l = 1), D_bb_vs_ip = c(bp_e = 1, bp_l = -1, ip_e = -1, ip_l = 1))
out <- rbind(data.table(variant = "eras", term = names(b), b = b, se = sqrt(diag(V))),
             rbindlist(lapply(names(cs), function(k) { v <- con(cs[[k]]); data.table(variant = "eras", term = k, b = v[["b"]], se = v[["se"]]) })))
an <- file.path(I, "nflis_analog_state_year.csv")
if (file.exists(an)) {
  sn <- fread(an)[!is.na(st), .(st, year, analog = fifelse(is.na(analog_share), 0, analog_share))]
  f <- merge(f, sn, by = c("st", "year"), all.x = TRUE)[is.na(analog), analog := 0]   # no NFLIS share before 2014: 0
  f[, `:=`(ip = interstate * post, mp = mail_near * post, bp = bb * post, mpa = mail_near * post * analog, bpa = bb * post * analog,
           ipa = interstate * post * analog)]
  m2 <- fepois(as.formula(paste("deaths ~ ip + mp + bp + ipa + mpa + bpa + cp | fips + sy + uy +", D)), f, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  out <- rbind(out, data.table(variant = "analog", term = names(coef(m2)), b = coef(m2), se = se(m2))) }
out[, z := b / se]
fwrite(out, a[2]); print(out, digits = 3)
