# Section 41: does a dose cost more per unit off the network? The decisive prediction of 39d's fewer-hops model (as narrowed by
# 39e: below the first step the difference runs through price per unit), tested on buys described in Justice Department press
# releases (154-158: the panel in private storage, one row per buy, matched to a county and its layer group). Unit: one buy.
# Outcome: log price per gram (powder, crystal, rock) or per pill. Controls: log quantity (quantity discounts: price per unit
# falls with the size of the deal), year and state effects; in a second spec state x year effects; in a third, the county's log
# population and urban share (so a rural markup isn't read as layers, the lesson of 39f); in a fourth, who bought (informant or
# undercover). Groups as in 39a: hub (a named NDIC market), conn (another county with an interstate; the reference), near and
# far (the halves of counties with none). SEs clustered by county. Drugs separately: fentanyl powder, fentanyl pills, heroin,
# methamphetamine, cocaine (with crack), and diverted oxycodone pills.
#
# PREDICTIONS (written 2026-11-03, before any price was extracted):
#  D1. The decisive one: for fentanyl and heroin, buys in counties with no interstate (near and far together) pay more per unit than buys in
#      other interstate counties, at the same quantity: the edge contrast is above zero with its 95% interval above zero.
#  D2. No gradient off the network: near and far pay the same (95% interval includes zero). A gradient (far above near) would point to distance,
#      not hops.
#  D3. Hubs pay less per unit than other interstate counties.
#  D4. The edge step survives size and urban controls; otherwise it's a rural markup, not layers.
#  D5. Placebo: diverted oxycodone pills don't come down the trafficking chain, so they show no edge step. A step as large for
#      them as for fentanyl and heroin means a general rural markup. Methamphetamine and cocaine are trafficked too, so the
#      reading expects a step for them as well; they're reported, not scored. Fails if the edge contrast is at or below zero,
#      or its interval includes zero, for both fentanyl and heroin; or if far sits above near with an interval excluding zero;
#      or if oxycodone pills show the same step (D5). Caveats to report: the buyers are law enforcement, who choose deal sizes
#      and may pay what it takes to build a case; press releases select cases; purity is unknown, so this is price per street
#      gram, not per pure gram; places are where buys happened; counts off the network may be small; extraction errors.
# Added 2026-11-03 after the development set (60 sentences, no group comparison seen), before the full extraction: sentences that mention a
#   gun are left out (earlier readings counted prices that also paid for one); two more specs: retail-sized buys only (an ounce or less, or
#   100 pills or fewer), and fentanyl, heroin, methamphetamine and cocaine pooled with drug x unit effects, since buys off the network will
#   be few. A sale is any transaction the model lists, completed or agreed; completed-only is a further spec.
# Added 2026-11-04 after the panel's match counts and before any price was compared by group: where a sale's own town isn't stated, the buy
#   is placed by the first defendant's home town from the release's opening (158 residence; 384 of 965 placed buys). The main specs use
#   both; "sale town only" keeps buys placed by the sale's own town.
# Usage:  [DOJ_EXCLUDE=FLAGS_CSV] Rscript code/159_doj_price_test.R PANEL_CSV FRAME_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
setFixest_notes(FALSE)
a <- commandArgs(TRUE)
d <- fread(a[1], colClasses = list(character = c("fips", "loc_fips"))); FR <- fread(a[2]); OUT <- a[3]
d[, `:=`(sale_fips = fips, fips = loc_fips)]   # a buy's place: the sale's town, else the defendant's home town
if (nzchar(Sys.getenv("DOJ_EXCLUDE"))) { X <- fread(Sys.getenv("DOJ_EXCLUDE"))[bundle == 1 | duplicate == 1, .(key, tx)]
  cat("Left out as bundles or duplicates:", nrow(merge(d[, .(key, tx)], X, by = c("key", "tx"))), "of", nrow(d), "buys\n")
  d <- d[!X, on = c("key", "tx")] }
P <- unique(FR[, .(fips = sprintf("%05d", fips), year, wpop)], by = c("fips", "year"))[, .(lpop = log(mean(wpop))), by = fips]
d <- merge(d, P, by = "fips", all.x = TRUE)
d <- merge(d, unique(FR[, .(fips = sprintf("%05d", fips), urban)], by = "fips"), by = "fips", all.x = TRUE)
d <- d[group %in% c("hub", "conn", "near", "far") & year >= 2010 & !(gun_in_sentence %in% c(TRUE, "True"))]   # placed buys only
d[, drugset := fcase(drug == "fentanyl" & unit == "pill", "fentanyl pills", drug %in% c("fentanyl", "heroin and fentanyl") & !is.na(grams), "fentanyl powder",
                     drug == "heroin" & !is.na(grams), "heroin", drug == "methamphetamine" & !is.na(grams), "methamphetamine",
                     drug %in% c("cocaine", "crack cocaine") & !is.na(grams), "cocaine", drug == "oxycodone" & unit == "pill", "oxycodone pills", default = NA)]
d <- d[!is.na(drugset)]
d[, `:=`(lp = log(fifelse(unit == "pill", usd_per_pill, usd_per_gram)), lq = log(fifelse(unit == "pill", pills, grams)),
         st = state, sy = paste(state, year), grp = relevel(factor(group), ref = "conn"), ci = as.integer(buyer == "confidential informant or source"))]
cat("Buys by drug and group\n"); print(dcast(d[, .N, by = .(drugset, group)], drugset ~ group, value.var = "N", fill = 0))

d[, retail := fifelse(unit == "pill", pills <= 100, grams <= 28.35)]
specs <- list("state and year" = "lp ~ lq + grp | st + year", "state x year" = "lp ~ lq + grp | sy",
              "+ size and urban" = "lp ~ lq + grp + lpop + urban | st + year", "+ buyer" = "lp ~ lq + grp + lpop + urban + ci | st + year",
              "retail-sized only" = "lp ~ lq + grp + lpop + urban | st + year", "completed only" = "lp ~ lq + grp + lpop + urban | st + year",
              "sale town only" = "lp ~ lq + grp + lpop + urban | st + year")
pooled <- d[drugset %in% c("fentanyl powder", "fentanyl pills", "heroin", "methamphetamine", "cocaine")][, drugset := "trafficked drugs pooled"]
pooled[, du := paste(drug, unit == "pill")]
rows <- list()
for (ds in c(unique(d$drugset), "trafficked drugs pooled")) for (sp in names(specs)) {
  x <- if (ds == "trafficked drugs pooled") pooled else d[drugset == ds]
  if (sp == "retail-sized only") x <- x[retail == TRUE]
  if (sp == "completed only") x <- x[deal == "completed"]
  if (sp == "sale town only") x <- x[loc_source == "sale"]
  f <- if (ds == "trafficked drugs pooled") sub("\\| st", "| du + st", sub("\\| sy", "| du + sy", specs[[sp]])) else specs[[sp]]
  if (nrow(x) < 30 || uniqueN(x$group) < 3) next
  m <- tryCatch(feols(as.formula(f), x, cluster = ~fips), error = function(e) NULL)
  if (is.null(m)) next
  b <- coef(m); V <- vcov(m); nm <- names(b)
  w <- function(...) { v <- c(...); v[names(v) %in% nm] }
  for (k in list(list("edge: no interstate minus other interstate", c(grpnear = 0.5, grpfar = 0.5)),
                 list("gradient: far minus near", c(grpfar = 1, grpnear = -1)), list("hub minus other interstate", c(grphub = 1)),
                 list("near minus other interstate", c(grpnear = 1)), list("far minus other interstate", c(grpfar = 1)),
                 list("quantity slope (log-log)", c(lq = 1)))) {
    v <- w(k[[2]]); if (length(v) == 0) next
    e <- sum(v * b[names(v)]); s <- sqrt(drop(t(v) %*% V[names(v), names(v), drop = FALSE] %*% v))
    rows[[length(rows) + 1]] <- data.table(drug = ds, spec = sp, contrast = k[[1]], est = e, se = s, buys = nobs(m), counties = uniqueN(x$fips),
                                           off_network = sum(x$group %in% c("near", "far")))
  }
}
R <- rbindlist(rows)[, `:=`(z = est / se, pct = 100 * (exp(est) - 1))]
fwrite(R, OUT)
options(width = 220)
print(R[, .(drug, spec, contrast, cell = sprintf("%+.1f%% (z %.1f)", pct, z), buys, counties, off_network)], row.names = FALSE)
cat("Edge, gradient and hub rows are percent differences in price per unit at the same quantity; the quantity row is the log-log slope.\n")
