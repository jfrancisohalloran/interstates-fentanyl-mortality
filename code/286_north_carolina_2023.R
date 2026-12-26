# Do the national estimates rest on North Carolina's short 2023 count? (Supplement, Section S6)
# CDC's final file for 2023 holds 3,520 overdose deaths for the state. The state added an overdose code to more than 900 death certificates after
# the file closed, and CDC puts the true count at over 4,400 (its note at the foot of each WONDER export that includes 2023).
#   rise    the main model by the censored likelihood (code/281's functions, 1% arrival date) with every count, without the state's 2023 counts, and
#           without the state
#   even    is the shortfall even across the state's counties? Each county's 2023 count against the average of its 2022 and 2024 counts, on
#           interstate density and then on log10 population, one slope for each state (quasi-binomial; counties with all three years visible). State-by-year
#           effects absorb a shortfall that is even, and the other states show what the slope is where no count is short.
#   levels  the two national estimates on 2021-2023 death rates, truck traffic (code/136) and the step at an interstate (code/138), with every
#           state, without North Carolina, and with its 2023 counts raised by a quarter (4,400 / 3,520); suppressed counts at 5, 1 and 9
# Prints and writes estimates only, never counts of deaths.
# Usage: Rscript code/286_north_carolina_2023.R none rise|even|levels OUT_CSV
WHAT <- commandArgs(TRUE)[2]; OUT_ <- commandArgs(TRUE)[3]
source("code/281_plan_drug_test_race.R")            # its first argument, "none", matches no mode, so only its data and functions load
setFixest_nthreads(2); NC <- 37L

if (WHAT == "rise") {
  D <- build("fent", "t1", FALSE); R <- list()
  for (w in c("every count", "without the state's 2023 counts", "without the state")) {
    d <- if (w == "without the state") D[st != NC] else if (w == "every count") D else D[!(st == NC & year == 2023)]
    m <- fit(d, "zi", S0, 1e-8); R[[w]] <- data.table(counts = w, b = m$b, se = m$se, counties = m$counties) } }

if (WHAT == "even") {
  d <- deaths("fent")[year %in% 2022:2024 & lo == hi]; p <- d[year == 2022, .(fips, size = log10(pop))]
  d <- dcast(d, fips ~ year, value.var = "lo"); setnames(d, c("fips", "a", "b", "c")); d <- d[complete.cases(d) & a + b + c > 0]
  d[X, `:=`(roads = i.interstate, st = i.st), on = "fips"]; d[p, size := i.size, on = "fips"]; d <- d[!is.na(roads) & !is.na(st)]
  one <- function(e) { if (nrow(e) < 12 || sd(e$roads) == 0) return(NULL)
    f <- function(v) { m <- suppressWarnings(summary(glm(reformulate(v, "cbind(b, (a + c) / 2)"), quasibinomial(), e))$coefficients)
      if (nrow(m) < 2) c(NA_real_, NA_real_) else m[2, 1:2] }
    r <- f("roads"); s <- f("size"); list(counties = nrow(e), per_sd_interstate = r[[1]], se = r[[2]], per_tenfold = s[[1]], per_tenfold_se = s[[2]]) }
  S <- d[, one(.SD), by = st]; o <- S[st != NC]; q <- function(x, p) quantile(x, p, na.rm = TRUE)
  R <- list(S[st == NC, .(state = "North Carolina", counties, per_sd_interstate, se, per_tenfold, per_tenfold_se)],
    o[, .(state = paste("the other", .N, "states, median"), counties = sum(counties), per_sd_interstate = q(per_sd_interstate, .5), per_tenfold = q(per_tenfold, .5))],
    o[, .(state = "the other states, 5th percentile", per_sd_interstate = q(per_sd_interstate, .05), per_tenfold = q(per_tenfold, .05))],
    o[, .(state = "the other states, 95th percentile", per_sd_interstate = q(per_sd_interstate, .95), per_tenfold = q(per_tenfold, .95))]) }

if (WHAT == "levels") {
  b <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, econ_distress, rx_log, interstate, ntl, urban, density)])
  b <- merge(b, fread(file.path(I, "county_volume.csv"))[, .(fips, tv)], by = "fips", all.x = TRUE)
  b <- merge(b, fread("out/county_layer.csv")[, .(fips, hub, conn, near)], by = "fips", all.x = TRUE)[st %in% A[!is.na(t1), st]]
  num <- function(x) suppressWarnings(as.numeric(x))
  w <- fread(file.path(I, "wonder_sr_synth_2018_2024.tsv"), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing" & as.integer(year) %in% 2021:2023]
  f <- merge(w[, .(fips, year = as.integer(year), hidden = deaths == "Suppressed", n = num(deaths), pop = num(population))], b, by = "fips")[pop > 0]
  od <- fread("data/wonder_ucd_od_county_year.tsv", colClasses = c(fips = "integer", deaths = "character"))[as.integer(year) %in% 2010:2013,
    .(prior = log1p(sum(fifelse(deaths == "Suppressed", 5, num(deaths)), na.rm = TRUE) / 4 / mean(num(population), na.rm = TRUE) * 1e5)), by = fips]
  one <- function(lab, d, v, up = 1) {
    d <- copy(d)[, y := fifelse(hidden, v, n)][st == NC & year == 2023, y := y * up]
    e <- merge(d[, .(y = sum(y), wp = sum(pop)), by = .(fips, st, interstate, tv, hub, conn, near, econ_distress, rx_log, ntl, urban, density)], od, by = "fips")[, lpop := log(wp / 3)]
    m <- fepois(y ~ interstate + tv + lpop + prior + econ_distress + rx_log + ntl + urban + density | st, e[!is.na(tv)], offset = ~log(wp), cluster = ~st, notes = FALSE)
    s <- fepois(y ~ hub + conn + near + lpop + urban + prior + econ_distress + rx_log + ntl + density | st, e[!is.na(hub)], offset = ~log(wp), cluster = ~st, notes = FALSE)
    data.table(suppressed_at = v, counts = lab, estimate = c("truck traffic", "interstate density beside it", "the step at an interstate"),
      b = c(coef(m)[c("tv", "interstate")], coef(s)["conn"]), se = c(se(m)[c("tv", "interstate")], se(s)["conn"])) }
  R <- unlist(lapply(c(5, 1, 9), function(v) list(one("every state", f, v), one("without North Carolina", f[st != NC], v), one("its 2023 counts raised by a quarter", f, v, 4400 / 3520))), FALSE) }

R <- rbindlist(R, fill = TRUE); print(R, digits = 3); fwrite(R, OUT_)
