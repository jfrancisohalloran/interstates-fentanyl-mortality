# Switcher designs (section 12):
#   S1 STOP Act: did the mail channel weaken when international mail screening tightened?
#   S2 state-border county pairs: is the connectivity effect regional confounding?
#   S3 new network links: does gaining market access raise fentanyl deaths?
#      (runs only once ma_scenarios.csv exists, which 33_ma_scenarios_merge.py writes)
# Counties by year, 2010-2024. Suppressed cells = 5, bounds 1 and 9.
# Usage: Rscript 32_switchers.R OUT_DIR
suppressMessages({library(data.table); library(fixest)})
O <- commandArgs(TRUE)[1]
base <- unique(fread(file.path(O, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, arrival,
  interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(O, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near, hub_near)], by = "fips")
rd <- function(file, yrs, g) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), outcome = g, supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = as.numeric(population))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017, "synthetic"), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024, "synthetic"),
           rd("wonder_mcd_rx_t402_t403.tsv", 2010:2017, "prescription"), rd("wonder_sr_rx_2018_2024.tsv", 2018:2024, "prescription"))
f <- merge(w, base, by = "fips")[wpop > 0]
censored <- unique(f[arrival == 2018, st])
f <- f[!(st %in% censored & year >= 2018)]
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = as.integer(year >= arrival),
         k = pmin(pmax(year - arrival, -4L), 9L),
         stop = fifelse(year <= 2018, 0, fifelse(year <= 2020, 0.7, 1)))]
SLOPES <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
fill <- function(d, v) copy(d)[supp == TRUE, deaths := v]
tidy <- function(m, ...) { ct <- coeftable(m); data.table(..., term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4]) }
star <- function(b, se, p) sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))
out <- list()

# ---- S1: STOP Act -----------------------------------------------------------------------
s1 <- function(g, ctl, v) {
  m <- fepois(as.formula(paste("deaths ~ i(k, mail_near, ref = -1) + i(k, hub_near, ref = -1) +",
                               "mail_near:post:stop + hub_near:post:stop | fips + sy + uy +", SLOPES[[ctl]])),
              fill(f[outcome == g], v), offset = ~log(wpop), cluster = ~st, notes = FALSE)
  r <- tidy(m, design = "S1", outcome = g, controls = ctl, fill = v)[grepl("stop", term)]
  # P3: mail minus hub, with the clustered covariance
  V <- vcov(m); nm <- grep("stop", names(coef(m)), value = TRUE)
  dlt <- unname(coef(m)[nm[1]] - coef(m)[nm[2]]); sed <- sqrt(V[nm[1], nm[1]] + V[nm[2], nm[2]] - 2 * V[nm[1], nm[2]])
  rbind(r, data.table(design = "S1", outcome = g, controls = ctl, fill = v, term = "mail minus hub",
                      b = dlt, se = sed, p = 2 * pnorm(-abs(dlt / sed))))
}
out$S1 <- rbindlist(c(lapply(c("C", "D"), function(ctl) s1("synthetic", ctl, 5)),
                      lapply(c(1, 9), function(v) s1("synthetic", "D", v)),
                      list(s1("prescription", "D", 5))))
cat("\n== S1 STOP Act ==\n"); print(out$S1[, .(outcome, controls, fill, term, est = star(b, se, p))])

# ---- S2: state-border county pairs -------------------------------------------------------
nb <- fread(file.path(O, "neighbours_queen.csv"))
stmap <- unique(f[, .(fips, st)])
nb <- merge(merge(nb, stmap[, .(i = fips, st_i = st)], by = "i"), stmap[, .(j = fips, st_j = st)], by = "j")
pairs <- unique(nb[st_i != st_j & i < j, .(i, j)])[, pair := .I]
cat("\nS2: cross-state county pairs:", nrow(pairs), "| counties in pairs:", uniqueN(c(pairs$i, pairs$j)), "\n")
stk <- rbind(merge(pairs[, .(pair, fips = i)], f, by = "fips", allow.cartesian = TRUE),
             merge(pairs[, .(pair, fips = j)], f, by = "fips", allow.cartesian = TRUE))
stk[, py := paste(pair, year)]
terms <- "post + interstate:post + mail_near:post + courier:post"
s2 <- function(g, ctl, v) {
  m <- fepois(as.formula(paste("deaths ~", terms, "| fips + py + uy +", SLOPES[[ctl]])),
              fill(stk[outcome == g], v), offset = ~log(wpop), cluster = ~st + pair, notes = FALSE)
  ref <- fepois(as.formula(paste("deaths ~ interstate:post + mail_near:post + courier:post | fips + sy + uy +", SLOPES[[ctl]])),
                fill(f[outcome == g], v), offset = ~log(wpop), cluster = ~st, notes = FALSE)
  rbind(tidy(m, design = "S2 pairs", outcome = g, controls = ctl, fill = v),
        tidy(ref, design = "S2 reference (all counties)", outcome = g, controls = ctl, fill = v))
}
out$S2 <- rbindlist(c(lapply(c("C", "D"), function(ctl) s2("synthetic", ctl, 5)),
                      lapply(c(1, 9), function(v) s2("synthetic", "D", v)),
                      list(s2("prescription", "D", 5))))
cat("\n== S2 border pairs ==\n")
print(dcast(out$S2[, .(design, outcome, controls, fill, term, est = star(b, se, p))],
            outcome + controls + fill + term ~ design, value.var = "est"))

# ---- S3: new network links (needs ma_scenarios.csv) ----------------------
msc <- file.path(O, "ma_scenarios.csv")
if (file.exists(msc)) {
  dm <- fread(msc)      # fips, scenario, year (treatment start), dlogMA180
  sw <- CJ(fips = unique(f$fips), year = 2010:2024)
  sw <- merge(sw, dm, by = "fips", allow.cartesian = TRUE)[year >= start, .(dMA = sum(dlogMA180) * 100), by = .(fips, year)]
  f3 <- merge(f, sw, by = c("fips", "year"), all.x = TRUE)[is.na(dMA), dMA := 0]
  plc <- fread(file.path(O, "placebo_counties.csv"))   # fips, start
  f3 <- merge(f3, plc[, .(fips, pstart = start)], by = "fips", all.x = TRUE)
  f3[, redesig := as.integer(!is.na(pstart) & year >= pstart)]
  s3 <- function(g, ctl, v) {
    m <- fepois(as.formula(paste("deaths ~ dMA + dMA:post + redesig + redesig:post | fips + sy + uy +", SLOPES[[ctl]])),
                fill(f3[outcome == g], v), offset = ~log(wpop), cluster = ~st, notes = FALSE)
    tidy(m, design = "S3", outcome = g, controls = ctl, fill = v) }
  out$S3 <- rbindlist(c(lapply(c("C", "D"), function(ctl) s3("synthetic", ctl, 5)),
                        lapply(c(1, 9), function(v) s3("synthetic", "D", v)),
                        list(s3("prescription", "D", 5))))
  cat("\n== S3 new links (dMA in log points x 100, i.e. per 1% gain in market access) ==\n")
  cat("counties with any market-access gain > 0.1%:", f3[dMA > 0.1, uniqueN(fips)], "\n")
  print(out$S3[, .(outcome, controls, fill, term, est = star(b, se, p))])
}
fwrite(rbindlist(out, fill = TRUE), file.path(O, "switchers.csv"))
