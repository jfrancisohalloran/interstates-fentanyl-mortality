# Pre-fentanyl drug-market hubs (section 23).
# Section 17 model: 2010-2024 panel, section 14 arrival dates, Poisson with county + state x year +
# urban-rural x year FE, controls C and D, suppressed cells = 5 (bounds 1 and 9), SEs by state.
# Usage: Rscript 48_hub_models.R OUT_DIR
suppressMessages({library(data.table); library(fixest)})
O <- commandArgs(TRUE)[1]
base <- unique(fread(file.path(O, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ma180, ntl, urban, density)])
base <- merge(base, fread(file.path(O, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
base <- merge(base, fread(file.path(O, "ndic_hubs.csv"))[, .(fips, hub_near, hub2_near, hub2x_near, huball_near)], by = "fips")
arr <- fread(file.path(O, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
rd <- function(file, yrs) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), deaths, wpop = suppressWarnings(as.numeric(population)))] }
both <- function(f1, f2) rbind(rd(f1, 2010:2017), rd(f2, 2018:2024))
syn <- both("wonder_mcd_synth_t404.tsv", "wonder_sr_synth_2018_2024.tsv")
# prescription deaths without fentanyl, midpoint of the section 21 interval
lo <- function(d) fifelse(d == "Suppressed", 1, suppressWarnings(as.numeric(d)))
hi <- function(d) fifelse(d == "Suppressed", 9, suppressWarnings(as.numeric(d)))
x <- merge(both("wonder_mcd_rx_t402_t403.tsv", "wonder_sr_rx_2018_2024.tsv")[, .(fips, year, wpop, r = deaths)],
           both("wonder_mcd_rx_and_fent_t402t403_x_t404.tsv", "wonder_sr_rx_and_fent_2018_2024.tsv")[, .(fips, year, q = deaths)], by = c("fips", "year"))
x[, `:=`(nf_lo = pmax(0, lo(r) - pmin(hi(q), hi(r))), nf_hi = pmax(0, hi(r) - lo(q)))][lo(r) == hi(r) & lo(q) == hi(q), nf_lo := lo(r) - lo(q)]
long <- rbind(syn[, .(fips, year, wpop, outcome = "synthetic", supp = deaths == "Suppressed", deaths = suppressWarnings(as.numeric(deaths)))],
              x[, .(fips, year, wpop, outcome = "rx_no_fent", supp = FALSE, deaths = (nf_lo + nf_hi) / 2)])
f <- merge(merge(long, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = as.integer(year >= arrival),
         phase = fifelse(year < arrival, "pre", fifelse(year - arrival <= 2, "early", fifelse(year - arrival <= 5, "middle", "late"))))]
cat("counties:", uniqueN(f$fips), "| corr(hub_near, mail_near) =", round(f[outcome == "synthetic" & year == 2015, cor(hub_near, mail_near)], 3),
    "| corr(hub_near, ma180) =", round(f[outcome == "synthetic" & year == 2015, cor(hub_near, ma180)], 3), "\n")
SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
fill <- function(g, v) copy(f[outcome == g])[supp == TRUE, deaths := v]
fit <- function(rhs, d, ctl) fepois(as.formula(paste("deaths ~", rhs, "| fips + sy + uy +", SL[[ctl]])), d,
                                    offset = ~log(wpop), cluster = ~st, notes = FALSE)
tid <- function(m, ...) { ct <- coeftable(m); data.table(..., term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4]) }
star <- function(b, se, p) sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))
pick <- function(m, re) { n <- grep(re, names(coef(m)), value = TRUE); stopifnot(length(n) == 1); n }
one <- function(m, a) { a <- pick(m, a); b <- unname(coef(m)[a]); s <- sqrt(vcov(m)[a, a]); data.table(b = b, se = s, p_one_sided = pnorm(b / s, lower.tail = FALSE)) }
diffz <- function(m, a, b) { a <- pick(m, a); b <- pick(m, b); V <- vcov(m); d <- unname(coef(m)[a] - coef(m)[b])
  s <- sqrt(V[a, a] + V[b, b] - 2 * V[a, b]); data.table(diff = d, se = s, p_one_sided = pnorm(d / s, lower.tail = FALSE)) }
ctrl <- "interstate:post + mail_near:post + courier:post"
HUB <- "^(hub_near:post|post:hub_near)$"
R <- list(); T1 <- list()
for (ctl in c("D", "C")) for (v in c(5, 1, 9)) {
  m <- fit(paste("hub_near:post +", ctrl), fill("synthetic", v), ctl)
  R[[length(R) + 1]] <- tid(m, test = "H1", controls = ctl, fill = v)
  T1[[length(T1) + 1]] <- cbind(data.table(test = "H1", controls = ctl, fill = v), one(m, HUB))
}
for (ctl in c("D", "C")) {
  m <- fit(paste("hub_near:post + ma180:post +", ctrl), fill("synthetic", 5), ctl)
  R[[length(R) + 1]] <- tid(m, test = "H2", controls = ctl, fill = 5)
  T1[[length(T1) + 1]] <- cbind(data.table(test = "H2", controls = ctl, fill = 5), one(m, HUB))
  m <- fit(paste("hub_near:post + hub2_near:post +", ctrl), fill("synthetic", 5), ctl)
  R[[length(R) + 1]] <- tid(m, test = "H3", controls = ctl, fill = 5)
  T1[[length(T1) + 1]] <- cbind(data.table(test = "H3 (primary - secondary)", controls = ctl, fill = 5)[, .(test, controls, fill)],
                                setnames(diffz(m, HUB, "^(hub2_near:post|post:hub2_near)$"), "diff", "b"))
  m <- fit(paste("hub_near:post + hub2x_near:post +", ctrl), fill("synthetic", 5), ctl)
  R[[length(R) + 1]] <- tid(m, test = "H3 sensitivity: secondary + other named", controls = ctl, fill = 5)
  m <- fit(paste("hub_near:post +", ctrl), f[outcome == "rx_no_fent"], ctl)
  R[[length(R) + 1]] <- tid(m, test = "H4 placebo (rx without fentanyl)", controls = ctl, fill = 5)
  T1[[length(T1) + 1]] <- cbind(data.table(test = "H4 placebo", controls = ctl, fill = 5), one(m, HUB))
  m <- fit("i(phase, hub_near, ref = 'pre') + i(phase, interstate, ref = 'pre') + i(phase, mail_near, ref = 'pre') + i(phase, courier, ref = 'pre')",
           fill("synthetic", 5), ctl)
  R[[length(R) + 1]] <- tid(m, test = "phases", controls = ctl, fill = 5)
}
# The primary markets all lie west of the Mississippi, so every market or hub named in any report (huball_near)
# is added as a further measure.
HUBALL <- "^(huball_near:post|post:huball_near)$"
for (ctl in c("D", "C")) for (v in if (ctl == "D") c(5, 1, 9) else 5) {
  m <- fit(paste("huball_near:post +", ctrl), fill("synthetic", v), ctl)
  R[[length(R) + 1]] <- tid(m, test = "X1 all named hubs", controls = ctl, fill = v)
  T1[[length(T1) + 1]] <- cbind(data.table(test = "X1 all named hubs", controls = ctl, fill = v), one(m, HUBALL))
}
for (ctl in c("D", "C")) {
  m <- fit(paste("huball_near:post + ma180:post +", ctrl), fill("synthetic", 5), ctl)
  R[[length(R) + 1]] <- tid(m, test = "X2 all named hubs + market access", controls = ctl, fill = 5)
  T1[[length(T1) + 1]] <- cbind(data.table(test = "X2 all named hubs + market access", controls = ctl, fill = 5), one(m, HUBALL))
  m <- fit(paste("huball_near:post +", ctrl), f[outcome == "rx_no_fent"], ctl)
  R[[length(R) + 1]] <- tid(m, test = "X3 all named hubs, placebo", controls = ctl, fill = 5)
  T1[[length(T1) + 1]] <- cbind(data.table(test = "X3 all named hubs, placebo", controls = ctl, fill = 5), one(m, HUBALL))
}
R <- rbindlist(R)[, est := star(b, se, p)]; T1 <- rbindlist(T1, fill = TRUE)
fwrite(R, file.path(O, "hub_models.csv")); fwrite(T1, file.path(O, "hub_tests.csv"))
cat("\n== Hub models (log rate ratio per SD) ==\n"); print(dcast(R, test + term ~ controls + fill, value.var = "est"), nrows = 200)
cat("\n== Primary tests ==\n"); print(T1, digits = 3)
