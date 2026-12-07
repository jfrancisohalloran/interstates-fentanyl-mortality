# Section 42: is the network's possession step (39b) local drug availability or highway enforcement? NIBRS county-year counts
# from 170, among agencies with an incident submitted in each of the 12 months and serving a population, per resident covered,
# as in 151. Outcomes (per resident covered; Poisson with the covered population as exposure): resident and non-resident
# possession arrests (35A, possessing or using, not selling), all drugs and opioids (other narcotics, heroin, any); possession
# incidents at a residence and on a road (highway, road, street, sidewalk or rest area); drug equipment violations (35B);
# resident larceny arrests (23A-23H), the general-policing control; and all possession incidents, as 39b had them. Shares
# (logit, weighted): the resident share of possession arrestees with a known status, and the road share of possession at a road
# or a home. Groups as in 38b and 39b: counties with an interstate, and the nearer and farther halves of counties with none;
# 39a's four groups with hubs as a variant. Log population and urban share x period, state x year effects, SEs by county.
# Periods 2010-13 (before arrival), 2014-17, 2018-20, 2021-25. The larceny comparison stacks resident possession and resident
# larceny arrests in one model, so the difference in their edge steps has its own SE.
#
# PREDICTIONS: Availability (drugs present where the interstates run):
#   A1. Resident possession arrests step up at the edge: counties with an interstate above the nearer half, 95% interval above zero.
#   A2. Drug equipment violations (35B) step up at the edge.
#   A3. Possession at residences steps up at the edge.
#   A4. The resident-possession step is larger than any step in resident larceny arrests (the stacked difference above zero).
#   A5. No gradient among counties with none (nearer half no higher than the farther half) for A1-A3.
#   A6. If fentanyl is the story, the opioid versions of A1 and A3 grow after arrival (change from 2010-13 above zero).
#  Transit enforcement (more travellers stopped):
#   T1. The step sits in non-resident possession arrests and possession on roads.
#   T2. The resident share of possession arrests falls at the edge and the road share rises, while A1-A3 stay flat.
#  Availability fails if there is no edge step in resident possession, 35B or possession at residences, or if resident larceny shares the
#   resident-possession step equally. The two readings aren't exclusive: both can hold.
#  Caveats to report: NIBRS coverage, and its change at 2021; residence status is unknown for some agencies (a quarter of Ohio's arrestees);
#   "resident" means of the reporting agency's own jurisdiction, so a neighbouring town's resident counts as a non-resident; "road" includes
#   town streets as well as highways.
# Usage (repo root):  Rscript code/171_availability_test.R AGENCY_YEAR_CSV FRAME_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
setFixest_notes(FALSE)
arg <- commandArgs(TRUE)
A <- fread(arg[1]); FR <- fread(arg[2]); OUT <- arg[3]
CNT <- grep("^(poss_|equip_|larc_)", names(A), value = TRUE)
A <- A[!is.na(fips) & multi %in% 0:1 & months_i %in% 12 & population > 0]
PER <- c("2010-13", "2014-17", "2018-20", "2021-25")
per <- function(y) fcase(y <= 2013, PER[1], y <= 2017, PER[2], y <= 2020, PER[3], default = PER[4])
vol <- fread("out/county_volume.csv")[, .(fips, present, near)]
med <- vol[present == 0, median(near, na.rm = TRUE)]
vol[, grp := fifelse(present == 1, "on", fifelse(near > med, "nearer", "farther"))]
X <- Reduce(function(x, y) merge(x, y, by = "fips", all.x = TRUE),
            list(vol, fread("out/county_layer.csv")[, .(fips, lay_hub = hub, lay_conn = conn, lay_near = near)], unique(FR[, .(fips, urban)], by = "fips")))
P <- unique(FR[, .(fips, year, wpop)], by = c("fips", "year"))
X <- merge(X, P[, .(lpop = log(mean(wpop))), by = fips], by = "fips", all.x = TRUE)
X[, st := fips %/% 1000]
D <- A[, c(list(cov = sum(population)), lapply(.SD, sum)), by = .(fips, year), .SDcols = CNT]
D <- merge(D, X[!is.na(grp)], by = "fips")
D[, `:=`(per = per(year), sy = paste(st, year), on = as.numeric(grp == "on"), nearh = as.numeric(grp == "nearer"))]
cat("County-years by period and group\n"); print(dcast(D[, .(n = uniqueN(fips)), by = .(per, grp)], per ~ grp, value.var = "n"))
cat("Raw rates per 100,000 residents covered, pooled by period and group\n")
print(D[, .(res = 1e5 * sum(poss_arr_res_all) / sum(cov), non = 1e5 * sum(poss_arr_non_all) / sum(cov), home = 1e5 * sum(poss_loc_home_all) / sum(cov),
            road = 1e5 * sum(poss_loc_road_all) / sum(cov), equip = 1e5 * sum(equip_inc) / sum(cov), larc_res = 1e5 * sum(larc_arr_res) / sum(cov),
            res_share = sum(poss_arr_res_all) / sum(poss_arr_res_all + poss_arr_non_all)), by = .(per, grp)][order(per, grp)], digits = 3)

lc <- function(m, w) {
  b <- coef(m); if (!all(names(w) %in% names(b))) return(c(NA, NA))
  V <- vcov(m)[names(w), names(w), drop = FALSE]; c(sum(w * b[names(w)]), sqrt(drop(t(w) %*% V %*% w)))
}
g <- function(p, v) sprintf("per::%s:%s", p, v)
rows <- list()
add <- function(variant, outcome, m, d, groups) {
  for (p in PER) {
    k <- list()
    if ("nearh" %in% groups) {
      k[["edge: on minus nearer"]] <- setNames(c(1, -1), c(g(p, "on"), g(p, "nearh")))
      k[["gradient: nearer minus farther"]] <- setNames(1, g(p, "nearh"))
      if (p != PER[1]) k[["edge change from 2010-13"]] <- setNames(c(1, -1, -1, 1), c(g(p, "on"), g(p, "nearh"), g(PER[1], "on"), g(PER[1], "nearh")))
    }
    if ("lay_hub" %in% groups) {
      k[["hubs minus other interstate counties"]] <- setNames(c(1, -1), c(g(p, "lay_hub"), g(p, "lay_conn")))
      k[["edge: other interstate counties minus nearer half"]] <- setNames(c(1, -1), c(g(p, "lay_conn"), g(p, "lay_near")))
    }
    for (nm in names(k)) {
      e <- lc(m, k[[nm]])
      rows[[length(rows) + 1]] <<- data.table(variant, outcome, period = p, contrast = nm, est = e[1], se = e[2],
                                              n_cy = nrow(d[per == p]), n_counties = uniqueN(d[per == p]$fips))
    }
  }
}
rate <- function(variant, y, d = D, groups = c("on", "nearh")) {
  f <- as.formula(sprintf("%s ~ %s | sy", y, paste(sprintf("i(per, %s)", c(groups, "lpop", "urban")), collapse = " + ")))
  m <- tryCatch(fepois(f, data = d, offset = ~log(cov), cluster = ~fips), error = function(e) NULL)
  if (!is.null(m)) add(variant, y, m, d, groups)
}
share <- function(variant, label, num, den, d = D) {
  d <- copy(d); d[, `:=`(n = get(num) + get(den))]; d <- d[n > 0]; d[, s := get(num) / n]
  f <- as.formula(sprintf("s ~ %s | sy", paste(sprintf("i(per, %s)", c("on", "nearh", "lpop", "urban")), collapse = " + ")))
  m <- tryCatch(feglm(f, data = d, weights = ~n, family = "binomial", cluster = ~fips), error = function(e) NULL)
  if (!is.null(m)) add(variant, label, m, d, c("on", "nearh"))
}
for (dg in c("all", "H", "D", "OPI")) for (y in c("poss_arr_res", "poss_arr_non", "poss_loc_home", "poss_loc_road", "poss_inc")) rate("main", paste0(y, "_", dg))
for (y in c("equip_inc", "equip_arr_res", "larc_arr_res", "larc_inc")) rate("main", y)
for (dg in c("all", "OPI")) {
  share("main", paste0("resident share of possession arrestees_", dg), paste0("poss_arr_res_", dg), paste0("poss_arr_non_", dg))
  share("main", paste0("road share of possession at road or home_", dg), paste0("poss_loc_road_", dg), paste0("poss_loc_home_", dg))
}
# resident possession against resident larceny, stacked: the difference in their edge steps
S <- rbind(D[, .(fips, sy, per, cov, lpop, urban, on, nearh, y = poss_arr_res_all, o = "poss")], D[, .(fips, sy, per, cov, lpop, urban, on, nearh, y = larc_arr_res, o = "larc")])
S[, `:=`(onP = on * (o == "poss"), nrP = nearh * (o == "poss"), onL = on * (o == "larc"), nrL = nearh * (o == "larc"),
         lpP = lpop * (o == "poss"), urP = urban * (o == "poss"), lpL = lpop * (o == "larc"), urL = urban * (o == "larc"))]
ms <- fepois(y ~ i(per, onP) + i(per, nrP) + i(per, onL) + i(per, nrL) + i(per, lpP) + i(per, urP) + i(per, lpL) + i(per, urL) | sy^o, data = S, offset = ~log(cov), cluster = ~fips)
for (p in PER) {
  e <- lc(ms, setNames(c(1, -1, -1, 1), c(g(p, "onP"), g(p, "nrP"), g(p, "onL"), g(p, "nrL"))))
  rows[[length(rows) + 1]] <- data.table(variant = "main", outcome = "resident possession minus resident larceny", period = p,
                                         contrast = "edge: on minus nearer", est = e[1], se = e[2], n_cy = nrow(D[per == p]), n_counties = uniqueN(D[per == p]$fips))
}
# variants for the key measures
key <- c("poss_arr_res_all", "poss_arr_non_all", "poss_loc_home_all", "poss_loc_road_all", "equip_inc", "larc_arr_res", "poss_arr_res_OPI", "poss_loc_home_OPI")
for (y in key) rate("NDIC hubs (39a groups)", y, groups = c("lay_hub", "lay_conn", "lay_near"))
bal <- D[, .(k = uniqueN(per)), by = st][k == 4]$st
for (y in key) rate("states in all four periods", y, d = D[st %in% bal])

R <- rbindlist(rows)
R[, `:=`(z = est / se, pct = 100 * (exp(est) - 1))]
fwrite(R, OUT)
options(width = 250)
x <- R[variant == "main" & contrast %in% c("edge: on minus nearer", "gradient: nearer minus farther", "edge change from 2010-13")]
x[, cell := sprintf("%+.0f%% (%.1f)", pct, z)]
print(dcast(x, outcome + contrast ~ period, value.var = "cell"), row.names = FALSE)
for (v in c("NDIC hubs (39a groups)", "states in all four periods")) {
  cat("\n==", v, "\n"); x <- R[variant == v]; x[, cell := sprintf("%+.0f%% (%.1f)", pct, z)]
  print(dcast(x, outcome + contrast ~ period, value.var = "cell"), row.names = FALSE)
}
cat("\nStates in all four periods:", length(bal), "\n")
