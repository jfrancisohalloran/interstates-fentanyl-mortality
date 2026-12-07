# County-year panel, 2010-2021: does a county's position on the supply network matter
# more as fentanyl arrives?
#
# Every model has county and state-by-year fixed effects, so it compares counties in the
# same state and year. State policy, the state's fentanyl level and national trends are
# absorbed; what is left is whether counties on the supply route rise faster than other
# counties in their state. Year-specific slopes on urban-rural category, economic distress
# and prescribing let those county traits have their own trends (the pill era, the urban
# shift), because the network measures correlate with them.
#
#   A  event study, 2010-21: network measure x year (2010-13 = reference)
#   B  continuous, 2012-18: network measure x log state fentanyl reports per 100k, t-1
#      (NFLIS public data end in 2017)
#   C  arrival, 2010-21: network measure x post-arrival; arrival = first year state
#      fentanyl reports >= 1 per 100k; states not there by 2017 are set to 2018
# Network measures: F1 border-supply flow, F2 hub flow, F3 generic gravity betweenness,
# rail density (placebo), all standardised. SEs clustered by state.
# Usage: Rscript 08_panel.R OUT_DIR DATA_DIR
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); O <- a[1]; D <- a[2]

cty <- fread(file.path(O, "county_analysis.csv"))
z <- function(x) (x - mean(x)) / sd(x)
cty[, rail := z(rail_density_log)]
cty[, interstate := z(interstate_density_log)]
keep <- c("fips", "st", "urbrur", "econ_distress", "rx_log", "f1_border_flow", "f2_hub_flow",
          "f3_gravity_btw", "rail", "interstate")
cty <- cty[, ..keep]

n <- fread(file.path(D, "nchs_drug_county_all.csv"))
p <- n[, .(fips, year, dr = model_based_death_rate, pop = population)]
p <- merge(p, cty, by = "fips")

nf <- fread(file.path(O, "nflis_state_year.csv"))
spop <- p[, .(spop = sum(pop)), by = .(st, year)]
nf <- merge(nf, spop, by = c("st", "year"), all.x = TRUE)
nf[year == 2017 & is.na(spop), spop := spop]  # 2017 pop present in NCHS
nf[, fent_pc := fent_reports / spop * 1e5]
arr <- nf[fent_pc >= 1, .(arrival = min(year)), by = st]
p <- merge(p, nf[, .(st, year = year + 1L, lfent = log1p(fent_pc))], by = c("st", "year"), all.x = TRUE)
p <- merge(p, arr, by = "st", all.x = TRUE)
p[is.na(arrival), arrival := 2018L]
p[, post := as.integer(year >= arrival)]
p[, period := factor(ifelse(year <= 2013, "2010-13", as.character(year)))]
p[, period := relevel(period, "2010-13")]
p[, sy := paste(st, year)]
p[, uy := paste(urbrur, year)]
cat("panel:", nrow(p), "county-years,", uniqueN(p$fips), "counties\n")
print(arr[order(arrival), .(n_states = .N), by = arrival])

# controls as fixed effects: urban-rural x year, plus year-specific slopes on distress
# and prescribing
mk <- function(rhs) as.formula(paste("dr ~", rhs, "| fips + sy + uy + year[econ_distress, rx_log]"))
cl <- ~st

# ---- A: event study ---------------------------------------------------------------
ev <- function(vars) paste(sprintf("i(period, %s, ref = '2010-13')", vars), collapse = " + ")
A <- list(
  F1     = feols(mk(ev("f1_border_flow")), p, cluster = cl),
  F2     = feols(mk(ev("f2_hub_flow")), p, cluster = cl),
  F3     = feols(mk(ev("f3_gravity_btw")), p, cluster = cl),
  F1_F3  = feols(mk(ev(c("f1_border_flow", "f3_gravity_btw"))), p, cluster = cl),
  rail   = feols(mk(ev("rail")), p, cluster = cl),
  interstate = feols(mk(ev("interstate")), p, cluster = cl)
)
grab <- function(m, v) {
  ct <- as.data.table(coeftable(m), keep.rownames = "term")[grepl(paste0(":", v, "$"), term)]
  ct[, .(year = sub("period::(.*):.*", "\\1", term), b = Estimate, se = `Std. Error`)]
}
es <- rbindlist(list(
  grab(A$F1, "f1_border_flow")[, m := "F1 alone"],
  grab(A$F2, "f2_hub_flow")[, m := "F2 alone"],
  grab(A$F3, "f3_gravity_btw")[, m := "F3 alone"],
  grab(A$F1_F3, "f1_border_flow")[, m := "F1 | F3"],
  grab(A$F1_F3, "f3_gravity_btw")[, m := "F3 | F1"],
  grab(A$rail, "rail")[, m := "rail (placebo)"],
  grab(A$interstate, "interstate")[, m := "interstate"]))
fwrite(es, file.path(O, "panel_event_study.csv"))
cat("\nA. Event study: deaths per 100k per SD of the measure, relative to 2010-13\n")
print(dcast(es[, .(m, year, est = sprintf("%.2f (%.2f)", b, se))], year ~ m, value.var = "est"))

# ---- B: continuous exposure, 2012-18 -------------------------------------------------
pb <- p[year %between% c(2012, 2018) & !is.na(lfent)]
B <- list(
  F1    = feols(mk("f1_border_flow:lfent"), pb, cluster = cl),
  F2    = feols(mk("f2_hub_flow:lfent"), pb, cluster = cl),
  F3    = feols(mk("f3_gravity_btw:lfent"), pb, cluster = cl),
  F1_F3 = feols(mk("f1_border_flow:lfent + f3_gravity_btw:lfent"), pb, cluster = cl),
  rail  = feols(mk("rail:lfent"), pb, cluster = cl))
# ---- C: arrival -----------------------------------------------------------------------
C <- list(
  F1    = feols(mk("f1_border_flow:post"), p, cluster = cl),
  F1_F3 = feols(mk("f1_border_flow:post + f3_gravity_btw:post"), p, cluster = cl),
  rail  = feols(mk("rail:post"), p, cluster = cl),
  F1_censored_dropped = feols(mk("f1_border_flow:post + f3_gravity_btw:post"),
                              p[!(arrival == 2018 & year >= 2018)], cluster = cl))
cat("\nB. Continuous exposure (x log state fentanyl reports per 100k, t-1), 2012-18\n")
etable(B, keep = "lfent", digits = 3, fitstat = ~ n + wr2)
cat("\nC. Post-arrival\n")
etable(C, keep = "post", digits = 3, fitstat = ~ n + wr2)
saveRDS(list(A = A, B = B, C = C), file.path(O, "panel_models.rds"))
fwrite(p, file.path(O, "panel.csv"))
