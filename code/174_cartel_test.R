# Section 47: H4, cartel territory. The spec's H4: the interstate effect holds within cartel-territory groups. The
#   organizational rival (Ramasco 2026) says it is confined to Sinaloa-dominated counties. Moderators, from the cartel coding,
#   which is independent of Ramasco's and covers every county (CARTEL_CSV):
#   S   the county's DEA field division is Sinaloa-dominated on DEA's July 2015 map of Mexican cartels' areas of influence (DEA-DCT-DIR-065-15),
#       with every county assigned to its division, as the spec says;
#   P   the Sinaloa Federation is present in the county before fentanyl, from NDIC's April 2008 city maps; Gulf, Juarez and Tijuana likewise.
# Model: Table 1's (77_table1.R): half-year clock, WONDER 2010-2024, county + state x year + urban-rural x year effects, year slopes on
#   controls D, mail and courier x post, SEs clustered by state. Terms x post: ip (interstate density), ips (ip x S), sp (S x post, which state x
#   year absorbs where a division holds whole states), and P x post for each cartel (fp Federation, gp Gulf, jp Juarez, tp Tijuana), ifp (ip x P).
# Specifications: base (ip); moderator (ip + ips + sp), a cross-level moderator as section 17's heroin-market test; ip within S and within the
#   rest, separately; presence (ip + fp); presence moderator (ip + fp + ifp); every cartel's presence (ip + fp + gp + jp + tp).
# Outcomes: fentanyl (suppressed cells at 5, 1 and 9) and the placebo, prescription-opioid deaths without fentanyl (midpoint and bounds), as 163.
# Size of the comparison: counties, states and divisions outside S, and the smallest moderator effect the test could detect with 80% power at
#   the 5% level (2.8 x SE of ips).
# CARTEL_SIM=1 (80_validate_table1.R's model "cartel"): fentanyl at 5 only, without the placebo and every-cartel specification.
#
# PREDICTIONS (written 2026-11-04, before any cartel coding was read):
#  H4. The interstate effect holds outside Sinaloa-dominated divisions: ip in the rest > 0 (95% interval above zero at 5; the same sign at 1
#      and 9), and ips is small: its interval includes zero, or it is under half of ip in the rest.
#  O1 (the organizational rival). The effect is confined to Sinaloa territory: ip in the rest near zero (its interval includes zero) and ips > 0
#      (interval above zero at 5), with ip within S at least as large as the full-sample ip.
#  P1. The interstate term survives Federation presence x post: it falls by less than a third.
#  Placebo: no ips in prescription deaths without fentanyl.
#  H4 fails if O1 holds at 5 with the same signs at 1 and 9. If the rest's interval and ips's interval both include zero, the test can't tell
#   them apart: report the comparison's size and the smallest detectable difference.
#  Caveats to report: divisions follow state lines almost everywhere, so S is mostly a state-level moderator, identified across states as in
#   section 17; the 2015 map postdates fentanyl's arrival in the earliest states; the 2008 maps mark cities, not counties' markets.
# Added after reading the coding (the code/180-181, commit 9893367), before any model ran: only the Houston (Gulf) and El Paso
#   (Juarez) divisions are not Sinaloa, so the rest is 154 counties in south and west Texas and New Mexico, two states. State-clustered SEs for
#   the rest and for ips rest on those two states, so every fit also reports county-clustered SEs (se_cty), which are the ones read for the
#   rest and for Texas. Texas is split (Dallas Sinaloa; Houston and El Paso not), so the moderator is also fitted inside Texas alone, where
#   state x year holds everything statewide. The six states with unsuppressed counts all sit in Sinaloa divisions, so 175 tests presence there, not S.
# Usage: ARRIVAL_CLOCK=halfyear RX_DIR=... Rscript code/174_cartel_test.R IN_DIR CARTEL_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)}); options(width = 220)
a <- commandArgs(TRUE); I <- a[1]; RX <- Sys.getenv("RX_DIR"); SIM <- nzchar(Sys.getenv("CARTEL_SIM"))
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
h <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, arrival = arr_p1_persist)]
K <- fread(a[2])[, .(fips = as.integer(fips), division, S = as.integer(sinaloa_div), P = as.integer(fed_2008),
                     G = as.integer(gulf_2008), J = as.integer(juarez_2008), Tj = as.integer(tijuana_2008))]
base <- merge(base, K, by = "fips")[!is.na(S)]
if (!SIM) { cat("Counties by Sinaloa-dominated division (S) and Federation presence in 2008 (P):\n")
  print(base[, .(counties = .N, states = uniqueN(st), divisions = uniqueN(division), with_P = sum(P)), by = S])
  cat("States split between S and the rest:", base[, uniqueN(S), by = st][V1 > 1, .N], "\n") }
rd <- function(dir, file, yrs) {
  x <- fread(file.path(dir, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed", dd = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
both <- function(dir, f1, f2) rbind(rd(dir, f1, 2010:2017), rd(dir, f2, 2018:2024))
panel <- function(d) { d <- merge(merge(d, base, by = "fips")[wpop > 0], h, by = "st")
  d[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
  d[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, ips = interstate * post * S, sp = S * post,
           fp = P * post, ifp = interstate * post * P, gp = G * post, jp = J * post, tp = Tj * post)]; d }
D <- "year[econ_distress, rx_log, ntl, urban, density]"
RHS <- list(base = "ip", moderator = "ip + ips + sp", presence = "ip + fp", presence_mod = "ip + fp + ifp", presence_all = "ip + fp + gp + jp + tp")
SAMPLES <- list(all = function(d) d, sinaloa = function(d) d[S == 1], rest = function(d) d[S == 0], texas = function(d) d[st == 48])
SPECS <- list(all = names(RHS), sinaloa = "base", rest = "base", texas = c("base", "moderator"))
if (SIM) SPECS$all <- setdiff(SPECS$all, "presence_all")
fit <- function(d, outcome, fill) rbindlist(lapply(names(SAMPLES), function(smp) { dd <- SAMPLES[[smp]](d)
  rbindlist(lapply(SPECS[[smp]], function(s) {
    m <- tryCatch(fepois(as.formula(paste("deaths ~", RHS[[s]], "+ mp + cp | fips + sy + uy +", D)), dd, offset = ~log(wpop), cluster = ~fips, notes = FALSE),
                  error = function(e) NULL)
    if (is.null(m)) return(NULL)
    b <- coef(m); k <- intersect(names(b), c("ip", "ips", "sp", "fp", "ifp", "gp", "jp", "tp")); sc <- se(m)   # county clusters
    ss <- if (uniqueN(dd$st) >= 2) tryCatch(se(summary(m, cluster = ~st)), error = function(e) sc * NA) else sc * NA   # state clusters, Table 1's
    data.table(outcome, fill, sample = smp, spec = s, term = k, b = b[k], se = ss[k], se_cty = sc[k], n = nobs(m),
               counties = uniqueN(dd$fips), states = uniqueN(dd$st)) })) }))
fen <- both(I, "wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv")
out <- rbindlist(lapply(if (SIM) 5 else c(5, 1, 9), function(v) fit(panel(copy(fen))[, deaths := fifelse(supp, v, dd)], "fentanyl", as.character(v))))
if (!SIM && nzchar(RX)) { r <- both(RX, "wonder_mcd_rx_t402_t403.tsv", "wonder_sr_rx_2018_2024.tsv"); q <- both(RX, "wonder_mcd_rx_and_fent_t402t403_x_t404.tsv", "wonder_sr_rx_and_fent_2018_2024.tsv")
  x <- merge(r, q[, .(fips, year, q_supp = supp, q = dd)], by = c("fips", "year"))
  x[, `:=`(r_lo = fifelse(supp, 1, dd), r_hi = fifelse(supp, 9, dd), q_lo = fifelse(q_supp, 1, q), q_hi = fifelse(q_supp, 9, q))]
  x[, `:=`(lo = pmax(0, r_lo - pmin(q_hi, r_hi)), hi = pmax(0, r_hi - q_lo))]
  x <- panel(x)
  out <- rbind(out, rbindlist(lapply(c("mid", "lo", "hi"), function(v) fit(copy(x)[, deaths := if (v == "mid") (lo + hi) / 2 else if (v == "lo") lo else hi], "rx_nofent", v)))) }
out[, `:=`(z = b / se, z_cty = b / se_cty)]
fwrite(out, a[3])
if (!SIM) { print(out[, .(outcome, fill, sample, spec, term, b = round(b, 3), se = round(se, 3), z = round(z, 2), se_cty = round(se_cty, 3), z_cty = round(z_cty, 2), n, counties, states)], nrows = 300)
  m <- out[outcome == "fentanyl" & spec == "moderator" & term == "ips"]
  cat("\nSmallest moderator effect detectable (80% power, 5% level), 2.8 x SE of ips, state / county clusters:\n")
  print(m[, .(sample, fill, mde_state = round(2.8 * se, 3), mde_county = round(2.8 * se_cty, 3))]) }
