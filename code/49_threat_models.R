# Threat-map arrival dates (section 24).
# Input: the digitized HIDTA Director Rating of Drug Threats maps (46_threat_maps.py), rank 1.
# W1: discrete-time hazard of a rated county switching to fentanyl-primary, 2019-2025.
# W2: section 17 death model on counties at risk in 2018, with county switch dates.
# Usage: Rscript 49_threat_models.R OUT_DIR
suppressMessages({library(data.table); library(fixest)})
O <- commandArgs(TRUE)[1]
DRUGS <- c("fentanyl", "fent_heroin", "meth", "heroin", "cocaine", "marijuana", "rx", "other")
tr <- fread(file.path(O, "hidta_threat_ratings.csv"))[rank == 1, .(fips, year, threat, n_px)]
tr[threat == "unreadable" | n_px < 3, threat := NA_character_]
# unreadable counties take the most common class among rated queen neighbours (two or more)
nb <- fread(file.path(O, "neighbours_queen.csv"))
imp <- merge(nb, tr[threat %in% DRUGS, .(j = fips, year, cls = threat)], by = "j", allow.cartesian = TRUE)
imp <- imp[, .(n_rated = .N, cls = names(which.max(table(cls)))), by = .(fips = i, year)][n_rated >= 2]
tr <- merge(tr, imp, by = c("fips", "year"), all.x = TRUE)
cat("unreadable county-years:", tr[is.na(threat), .N], "| imputed from neighbours:", tr[is.na(threat) & !is.na(cls), .N], "\n")
tr[is.na(threat) & !is.na(cls), threat := cls]
tr[, `:=`(rated = threat %in% DRUGS, fent = threat %in% c("fentanyl", "fent_heroin"))]
cat("\nRated counties and fentanyl-primary share, by year:\n")
print(tr[, .(rated = sum(rated), fent_primary = sum(fent), pct = round(100 * sum(fent) / sum(rated), 1)), by = year][order(year)])

# switch year: first rated year fentanyl-primary after a rated, non-fentanyl year
setorder(tr, fips, year)
tr[, entered := cumsum(rated & !fent) > 0, by = fips]
tr[, entered_before := shift(entered, fill = FALSE), by = fips]
sw <- tr[rated & fent & entered_before, .(switch_year = min(year)), by = fips]
first <- tr[rated == TRUE, .SD[1], by = fips][, .(fips, first_year = year, left_cens = fent)]
cty <- merge(first, sw, by = "fips", all.x = TRUE)
cty[, status := fifelse(left_cens, "left-censored", fifelse(is.na(switch_year), "never by 2025", "switched"))]
cat("\nRated counties by status:\n"); print(cty[, .N, by = status])
cat("Switch years:\n"); print(cty[status == "switched", .N, by = switch_year][order(switch_year)])

base <- unique(fread(file.path(O, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(O, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(O, "dhe_corridors.csv"))[, .(fips, on_dhe = as.integer(presence == "dhe"))], by = "fips")
arr <- fread(file.path(O, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
star <- function(b, se, p) sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))
tid <- function(m, ...) { ct <- coeftable(m); data.table(..., term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4],
                                                         p_one_sided = pnorm(ct[, 1] / ct[, 2], lower.tail = FALSE)) }

# ---- W1: hazard of switching ----
risk <- tr[year >= 2019 & rated & entered_before][, done := cumsum(fent) - fent > 0, by = fips][done == FALSE]
risk <- merge(risk, base, by = "fips")
cat("\nW1 risk set:", nrow(risk), "county-years,", uniqueN(risk$fips), "counties,", sum(risk$fent), "switches\n")
covs <- "econ_distress + rx_log + ntl + urban + density"
W1 <- rbind(
  tid(feglm(as.formula(paste("fent ~ interstate + mail_near + courier +", covs, "| st + year")), risk, family = "logit", cluster = ~st, notes = FALSE), model = "interstate"),
  tid(feglm(as.formula(paste("fent ~ on_dhe + mail_near + courier +", covs, "| st + year")), risk, family = "logit", cluster = ~st, notes = FALSE), model = "DHE presence"))
W1[, est := star(b, se, p)]
fwrite(W1, file.path(O, "threat_W1.csv"))
cat("\n== W1: logit of switching to fentanyl-primary (state and year FE) ==\n"); print(W1[, .(model, term, est, p_one_sided = round(p_one_sided, 4))])
st_cmp <- merge(cty[status == "switched", .(med_switch = as.numeric(median(switch_year)), n = .N), by = .(st = fips %/% 1000)], arr, by = "st")
cat("\nState DQS arrival vs median county switch year (states with 3+ switches): r =",
    round(st_cmp[n >= 3, cor(arrival, med_switch)], 2), "over", st_cmp[n >= 3, .N], "states\n")

# ---- W2: deaths, counties at risk in 2018 ----
at18 <- tr[year == 2018 & rated & !fent, fips]
rd <- function(file, yrs) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2015:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))[fips %in% at18]
f <- merge(merge(merge(w, base, by = "fips")[wpop > 0], arr, by = "st"), cty[, .(fips, switch_year)], by = "fips", all.x = TRUE)
f[supp == TRUE, deaths := 5]
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post_c = as.integer(!is.na(switch_year) & year >= switch_year),
         post_s = as.integer(year >= arrival))]
cat("\nW2 sample:", uniqueN(f$fips), "counties,", nrow(f), "county-years; share post (county dates)", round(mean(f$post_c), 2),
    "| (state dates)", round(mean(f$post_s), 2), "\n")
SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
W2 <- rbindlist(lapply(c("D", "C"), function(ctl) rbindlist(lapply(c("post_c", "post_s"), function(pv) {
  rhs <- gsub("POST", pv, "interstate:POST + mail_near:POST + courier:POST")
  tid(fepois(as.formula(paste("deaths ~", rhs, "| fips + sy + uy +", SL[[ctl]])), f, offset = ~log(wpop), cluster = ~st, notes = FALSE),
      controls = ctl, dating = fifelse(pv == "post_c", "county (threat map)", "state (DQS)")) }))))
W2[, est := star(b, se, p)]
fwrite(W2, file.path(O, "threat_W2.csv"))
cat("\n== W2: synthetic-opioid deaths, counties at risk in 2018, 2015-2024 ==\n")
print(dcast(W2[, .(term = gsub("post_[cs]", "post", term), controls, dating, est)], term ~ controls + dating, value.var = "est"))
print(W2[controls == "D" & dating == "county (threat map)", .(term, p_one_sided = round(p_one_sided, 4))])
fwrite(merge(cty, tr[, .(rated_years = sum(rated)), by = fips], by = "fips"), file.path(O, "threat_switch_years.csv"))
