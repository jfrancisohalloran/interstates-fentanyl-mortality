# Section 39b, the seller test. The paper's reading of the interstate depth is a lower effective price where the network
# lands: fewer layers of dealing and more sellers (thicker markets) in counties on an interstate. If so, those counties should record more drug
# selling. NIBRS drug/narcotic violations (35A) by type of criminal activity, from 150's agency-year counts.
# Sample: agencies with an incident submitted in each of the 12 months (150's months_i, the one rule that holds in every year), serving a
#   population (local police and sheriffs), in one county or with a primary county from the 2010-15 files; summed by county and year. Rates are
#   per resident covered (the summed populations those agencies serve). Selling share = selling / (selling + possessing without selling).
# Groups (as in section 38b): counties with an interstate; the nearer and farther halves of the 1,670 counties with none, split at the national
#   median of closeness (minus log road minutes to the nearest interstate, tt_interstate_log). With NDIC hubs, section 39a's four groups
#   (137's out/county_layer.csv): hubs (a market named in the NDIC's 2007 reports), other interstate counties, and the nearer and farther halves.
# Model: one pooled model per outcome over 2010-2025, with group x period terms (2010-13, 2014-17, 2018-20, 2021-25), log population (WONDER's
#   2010-20 mean, frame.csv's wpop) and
#   urban share (frame.csv's urban, 134's "size+urban") x period, and state x year effects. Poisson with the covered population as exposure for
#   rates; logit weighted by the denominator for the share. SEs clustered by county.
#
# PREDICTIONS:
#  P1. Selling per resident steps up on the network: counties with an interstate above the nearer half of counties with none (the edge step),
#      after arrival (2018-20 and 2021-25), for all drugs and for other narcotics (H, NIBRS's code holding fentanyl).
#  P2. The selling share steps up at the edge too.
#  P3. No gradient among counties with none: the nearer half no higher than the farther half, for selling per resident and the share.
#  P4. Transporting per resident is higher on the network, from highway stops: traffic passing through, not a local market.
#  P5. If the selling step is already there in 2010-13, before arrival, at about the same size, it is inherited market structure, not
#      fentanyl's doing.
#  Fails if there is no selling step at the edge after arrival (the edge step's 95% interval reaches zero in both later periods, for the rate
#      and the share), or a gradient among counties with none (nearer above farther, 95% interval above zero).
#  If transporting carries the step and selling doesn't, the network's seizures are traffic, and section 36's Pennsylvania seizure weight
#      (2.2 times the kilograms per SD) is more likely highway stops than a local market.
#  Caveats to report: NIBRS coverage is partial and changes, most at the 2021 changeover; selling counts measure policing (task forces,
#      undercover buys) as much as markets. The share is less sensitive to how much policing there is, not to its style.
# Variants: all agencies' incidents (state police too) over the same residents; counties with at least 75% of residents covered; urbanicity held
#   harder (density, and RUCC x period effects); states in NIBRS in all four periods; SEs clustered by state; NDIC hubs as a fourth group;
#   closeness as a slope among counties with none.
# Usage (repo root):  Rscript code/151_seller_test.R AGENCY_YEAR_CSV FRAME_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
setFixest_notes(FALSE)
arg <- commandArgs(TRUE)
A <- fread(arg[1]); FR <- fread(arg[2]); OUT <- arg[3]
CNT <- grep("^(any|sell|transport|possess|ponly|buy|use)_", names(A), value = TRUE)
A <- A[!is.na(fips) & multi %in% 0:1 & months_i %in% 12]
PER <- c("2010-13", "2014-17", "2018-20", "2021-25")
per <- function(y) fcase(y <= 2013, PER[1], y <= 2017, PER[2], y <= 2020, PER[3], default = PER[4])
vol <- fread("out/county_volume.csv")[, .(fips, present, near)]
med <- vol[present == 0, median(near, na.rm = TRUE)]
vol[, grp := fifelse(present == 1, "on", fifelse(near > med, "nearer", "farther"))]
X <- Reduce(function(x, y) merge(x, y, by = "fips", all.x = TRUE),
            list(vol, fread("out/county_layer.csv")[, .(fips, lay_hub = hub, lay_conn = conn, lay_near = near)], fread("out/county_analysis.csv", select = c("fips", "rucc")),
                 unique(FR[, .(fips, urban, density)], by = "fips")))
P <- unique(FR[, .(fips, year, wpop)], by = c("fips", "year"))   # WONDER population, 2010-20
X <- merge(X, P[, .(lpop = log(mean(wpop)), pop20 = wpop[year == 2020][1]), by = fips], by = "fips", all.x = TRUE)
X[, st := fips %/% 1000]

county_year <- function(all = FALSE) {
  cy <- A[population > 0, c(list(cov = sum(population), nag = .N), lapply(.SD, sum)), by = .(fips, year), .SDcols = CNT]
  if (all) {   # add zero-population agencies' incidents (state police, campuses, other) to the county's count
    z <- A[!(population > 0) | is.na(population), lapply(.SD, sum), by = .(fips, year), .SDcols = CNT]
    cy <- merge(cy, z, by = c("fips", "year"), all.x = TRUE, suffixes = c("", ".z"))
    for (k in CNT) set(cy, j = k, value = cy[[k]] + fcoalesce(cy[[paste0(k, ".z")]], 0L))
    cy[, (paste0(CNT, ".z")) := NULL]
  }
  d <- merge(merge(cy, X[!is.na(grp)], by = "fips"), P, by = c("fips", "year"), all.x = TRUE)   # the 3,055-county frame (no Alaska or Hawaii)
  d[, `:=`(per = per(year), sy = paste(st, year), on = as.numeric(grp == "on"), nearh = as.numeric(grp == "nearer"),
           coverage = cov / fcoalesce(wpop, pop20))]
  d[]
}

lc <- function(m, w) {   # a linear combination of coefficients and its SE
  b <- coef(m); if (!all(names(w) %in% names(b))) return(c(NA, NA))
  V <- vcov(m)[names(w), names(w), drop = FALSE]; c(sum(w * b[names(w)]), sqrt(drop(t(w) %*% V %*% w)))
}
w1 <- function(...) { x <- c(...); setNames(as.numeric(x), names(x)) }

fit <- function(d, y, kind, groups = c("on", "nearh"), extra = NULL, fe = "sy", cl = ~fips) {
  rhs <- paste(c(sprintf("i(per, %s)", c(groups, "lpop", "urban")), extra), collapse = " + ")
  f <- as.formula(sprintf("%s ~ %s | %s", y, rhs, fe))
  tryCatch(if (kind == "rate") fepois(f, data = d, offset = ~log(cov), cluster = cl)
           else feglm(f, data = d, weights = ~den, family = "binomial", cluster = cl), error = function(e) { message(y, ": ", conditionMessage(e)); NULL })
}

rows <- list()
run <- function(variant, d, act, drug, kind = "rate", groups = c("on", "nearh"), ...) {
  y <- paste0(act, "_", drug)
  if (kind == "share") { d <- copy(d); d[, den := get(paste0("sell_", drug)) + get(paste0("ponly_", drug))]; d <- d[den > 0]; d[, share := get(paste0("sell_", drug)) / den]; y <- "share" }
  m <- fit(d, y, kind, groups, ...)
  if (is.null(m)) return(invisible())
  g <- function(p, v) sprintf("per::%s:%s", p, v)
  for (p in PER) {
    dp <- d[per == p]; ev <- if (kind == "rate") sum(dp[[y]]) else sum(dp$den * dp$share)
    k <- list()
    if ("nearh" %in% groups) {
      k[["edge: on minus nearer"]] <- w1(setNames(1, g(p, "on")), setNames(-1, g(p, "nearh")))
      k[["on minus farther"]] <- w1(setNames(1, g(p, "on"))); k[["gradient: nearer minus farther"]] <- w1(setNames(1, g(p, "nearh")))
      if (p != PER[1]) k[["edge change from 2010-13"]] <- w1(setNames(c(1, -1, -1, 1), c(g(p, "on"), g(p, "nearh"), g(PER[1], "on"), g(PER[1], "nearh"))))
    }
    if ("lay_hub" %in% groups) {
      k[["L1: hubs minus other interstate counties"]] <- w1(setNames(c(1, -1), c(g(p, "lay_hub"), g(p, "lay_conn"))))
      k[["L2: other interstate counties minus farther half"]] <- w1(setNames(1, g(p, "lay_conn")))
      k[["L3: nearer minus farther half"]] <- w1(setNames(1, g(p, "lay_near")))
      k[["edge: other interstate counties minus nearer half"]] <- w1(setNames(c(1, -1), c(g(p, "lay_conn"), g(p, "lay_near"))))
    }
    if ("near" %in% groups) k[["closeness slope, counties with none (per SD)"]] <- w1(setNames(1, g(p, "near")))
    for (nm in names(k)) {
      e <- lc(m, k[[nm]])
      rows[[length(rows) + 1]] <<- data.table(variant, outcome = if (kind == "share") "selling share" else act, drug, period = p, contrast = nm,
                                              est = e[1], se = e[2], n_cy = nrow(dp), n_counties = uniqueN(dp$fips), n_states = uniqueN(dp$st), events = ev,
                                              hub_counties = uniqueN(dp[lay_hub == 1]$fips))
    }
  }
}

D <- county_year()
cat("Main sample: county-years by period and group (counties)\n")
print(dcast(D[, .(n = uniqueN(fips)), by = .(per, grp)], per ~ grp, value.var = "n"))
cat("States by period: ", paste(D[, .(s = uniqueN(st)), by = per][order(per)]$s, collapse = ", "), "\n")
cat("Raw rates per 100,000 residents covered (pooled), by period and group\n")
print(D[, .(cov_m = sum(cov) / 1e6, sell = 1e5 * sum(sell_all) / sum(cov), transport = 1e5 * sum(transport_all) / sum(cov), possess = 1e5 * sum(possess_all) / sum(cov),
            share = sum(sell_all) / sum(sell_all + ponly_all), sell_H = 1e5 * sum(sell_H) / sum(cov), share_H = sum(sell_H) / sum(sell_H + ponly_H)), by = .(per, grp)][order(per, grp)], digits = 3)

for (dg in c("all", "H", "D", "OPI")) {
  for (act in c("sell", "transport", "possess", "any")) run("main", D, act, dg)
  run("main", D, "sell", dg, "share")
}
for (act in c("buy", "use")) run("main", D, act, "all")
run("main", D, "sell", "MJ"); run("main", D, "sell", "MJ", "share")

key <- function(variant, d, ...) for (dg in c("all", "H")) { run(variant, d, "sell", dg, ...); run(variant, d, "transport", dg, ...); run(variant, d, "sell", dg, "share", ...) }
key("all agencies", county_year(all = TRUE))
key("75% covered", D[coverage >= 0.75])
key("urbanicity held harder", D, extra = "i(per, density)", fe = "sy + rucc^per")
bal <- D[, .(k = uniqueN(per)), by = st][k == 4]$st
key("states in all four periods", D[st %in% bal])
key("clustered by state", D, cl = ~st)
key("NDIC hubs (39a groups)", D, groups = c("lay_hub", "lay_conn", "lay_near"))
nd <- D[grp != "on"]
for (dg in c("all", "H")) { run("closeness slope", nd, "sell", dg, groups = "near"); run("closeness slope", nd, "sell", dg, "share", groups = "near") }

R <- rbindlist(rows)
R[, `:=`(z = est / se, pct = 100 * (exp(est) - 1), lo = 100 * (exp(est - 1.96 * se) - 1), hi = 100 * (exp(est + 1.96 * se) - 1))]
fwrite(R, OUT)
pr <- function(v, cs = c("edge: on minus nearer", "gradient: nearer minus farther", "on minus farther", "edge change from 2010-13")) {
  x <- R[variant == v & contrast %in% cs]
  x[, cell := sprintf("%+.0f%% (%.1f)", pct, z)]
  print(dcast(x, outcome + drug + contrast ~ period, value.var = "cell"), row.names = FALSE)
}
options(width = 250)
for (v in unique(R$variant)) { cat("\n==", v, "== percent difference (z)\n"); pr(v, unique(R[variant == v]$contrast)) }
cat("\nStates in all four periods:", length(bal), "\n")
