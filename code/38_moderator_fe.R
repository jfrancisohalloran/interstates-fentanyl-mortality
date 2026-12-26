# Cross-level moderator, fixed-effects version (section 17).
# Does the post-arrival connectivity effect differ between white-powder and black-tar
# heroin-market states? 2010-2024 panel, section 14 arrival dates (NFLIS DQS, share >= 1%),
# Poisson with county + state x year + urban-rural x year FE, controls C and D,
# suppressed cells = 5. SEs clustered by state.
# Straddling states (MN, LA): coded black tar (main), white, or dropped.
# Usage: Rscript 38_moderator_fe.R OUT_DIR
suppressMessages({library(data.table); library(fixest)})
O <- commandArgs(TRUE)[1]
base <- unique(fread(file.path(O, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(O, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
hm <- fread(file.path(O, "heroin_market_state.csv"))
arr <- fread(file.path(O, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
rd <- function(file, yrs, g) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), outcome = g, supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = as.numeric(population))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017, "synthetic"), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024, "synthetic"),
           rd("wonder_mcd_rx_t402_t403.tsv", 2010:2017, "prescription"), rd("wonder_sr_rx_2018_2024.tsv", 2018:2024, "prescription"))
f <- Reduce(function(x, y) merge(x, y, by = "st"), list(merge(w, base, by = "fips")[wpop > 0], hm, arr))
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = as.integer(year >= arrival))][supp == TRUE, deaths := 5]
SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
codings <- list(main = function(d) d, straddle_white = function(d) copy(d)[straddle == 1, white := 1L],
                straddle_dropped = function(d) d[straddle == 0])
rhs <- "interstate:post + interstate:post:white + mail_near:post + mail_near:post:white + courier:post + courier:post:white"
R <- rbindlist(lapply(names(codings), function(cd) rbindlist(lapply(c("synthetic", "prescription"), function(g)
  rbindlist(lapply(c("C", "D"), function(ctl) {
    m <- fepois(as.formula(paste("deaths ~", rhs, "| fips + sy + uy +", SL[[ctl]])), codings[[cd]](f[outcome == g]),
                offset = ~log(wpop), cluster = ~st, notes = FALSE)
    ct <- coeftable(m); data.table(coding = cd, outcome = g, controls = ctl, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4])
  }))))))
fwrite(R, file.path(O, "moderator_fe.csv"))
R[, est := sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))]
R[, term := gsub("post:", "", gsub(":post", "", term))]
for (g in c("synthetic", "prescription")) {
  cat(sprintf("\n== %s: connectivity x post, black-tar baseline and white-powder difference ==\n", g))
  print(dcast(R[outcome == g], term ~ coding + controls, value.var = "est"))
}
