# Checks 3 and 4 in Table 1's model. The idea: infrastructure offers speed and capacity, like latency and
# bandwidth, and capacity could change how much arrives even if speed never limited when. Check 3: with interstate density held, do counties
# with more truck traffic run taller? Check 4: among counties with no interstate, do those closer to one run taller?
# Model as in 123_placebo_table1.R: half-year clock, WONDER 2010-2024, county + state x year + urban-rural x year effects, year slopes on
# controls D, mail and courier x post, SEs clustered by state. Exposures from county_volume.csv (131_county_volume.py):
#   tv, ta, f3 (with interstate x post, and alone); fl among counties with an interstate; near among counties with none; steps: any interstate and
#   the nearer half of the rest, against the farther half; and the on-network gradient, interstate x post among counties with one.
# Outcomes: fentanyl (suppressed at 5, 1, 9) and the placebo, prescription-opioid deaths without fentanyl (RX_DIR; midpoint and bounds, as in
# 43_placebo_rx_nofent.R). VOL_SIM=1 fits fentanyl at 5 only, for 80_validate_table1.R's model "volume".
# Usage: ARRIVAL_CLOCK=halfyear RX_DIR=... Rscript 132_volume_table1.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; RX <- Sys.getenv("RX_DIR"); SIM <- nzchar(Sys.getenv("VOL_SIM"))
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(I, "county_volume.csv")), by = "fips")
base[, nearhalf := as.numeric(present == 0 & near > median(near[present == 0], na.rm = TRUE))]
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(dir, file, yrs) {
  x <- fread(file.path(dir, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed", dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
both <- function(dir, f1, f2) rbind(rd(dir, f1, 2010:2017), rd(dir, f2, 2018:2024))
panel <- function(d) { d <- merge(merge(d, base, by = "fips")[wpop > 0], h, by = "st")
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, tvp = tv * post, tap = ta * post, f3p = f3 * post, flp = fl * post, nrp = near * post, onn = present * post, nrh = nearhalf * post)]; d }
D <- "year[econ_distress, rx_log, ntl, urban, density]"
S <- list(tv = list("ip + tvp + mp + cp", NA), ta = list("ip + tap + mp + cp", NA), f3 = list("ip + f3p + mp + cp", NA), flow = list("ip + flp + mp + cp", 1), on_network = list("ip + mp + cp", 1),
          off_network = list("nrp + mp + cp", 0), steps = list("onn + nrh + mp + cp", NA))
if (!SIM) S <- c(list(base = list("ip + mp + cp", NA), tv_alone = list("tvp + mp + cp", NA), ta_alone = list("tap + mp + cp", NA), f3_alone = list("f3p + mp + cp", NA)), S)
fit <- function(d, outcome, fill) rbindlist(lapply(names(S), function(s) { sub <- S[[s]][[2]]; dd <- if (is.na(sub)) d else d[present == sub]
  m <- fepois(as.formula(paste("deaths ~", S[[s]][[1]], "| fips + sy + uy +", D)), dd, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); data.table(outcome = outcome, fill = fill, spec = s, term = rownames(ct), b = ct[, 1], se = ct[, 2], z = ct[, 1] / ct[, 2], n = nobs(m)) }))
f <- panel(both(I, "wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv"))
fills <- if (SIM) 5 else c(5, 1, 9)
out <- rbindlist(lapply(fills, function(v) { d <- copy(f)[, deaths := fifelse(supp, v, dd)]; fit(d, "fentanyl", as.character(v)) }))
if (!SIM) { r <- both(RX, "wonder_mcd_rx_t402_t403.tsv", "wonder_sr_rx_2018_2024.tsv"); q <- both(RX, "wonder_mcd_rx_and_fent_t402t403_x_t404.tsv", "wonder_sr_rx_and_fent_2018_2024.tsv")
  x <- merge(r, q[, .(fips, year, q_supp = supp, q = dd)], by = c("fips", "year"))
  x[, `:=`(r_lo = fifelse(supp, 1, dd), r_hi = fifelse(supp, 9, dd), q_lo = fifelse(q_supp, 1, q), q_hi = fifelse(q_supp, 9, q))]
  x[, `:=`(lo = pmax(0, r_lo - pmin(q_hi, r_hi)), hi = pmax(0, r_hi - q_lo))]
  x <- panel(x)
  out <- rbind(out, rbindlist(lapply(c("mid", "lo", "hi"), function(v) { d <- copy(x)[, deaths := if (v == "mid") (lo + hi) / 2 else if (v == "lo") lo else hi]; fit(d, "rx_nofent", v) }))) }
fwrite(out, a[2])
if (!SIM) print(out[!term %in% c("mp", "cp"), .(outcome, fill, spec, term, b = round(b, 3), se = round(se, 3), z = round(z, 2), n)], nrows = 200)
