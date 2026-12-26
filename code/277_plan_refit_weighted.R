# The 1947-plan estimate at first appearance (code/263), refitted from the Methods text with a separate data assembly and E-step,
# and weighted by 2013 population. Checks code/263 and shows how far a second weighting moves it (the offset already weights by population). Prints no counts.
# The fits stop as code/252's do.
# Usage: Rscript code/277_plan_refit_weighted.R rows out/halfyear/plan_refit_weighted.csv
suppressMessages({library(data.table); library(fixest)}); setFixest_nthreads(3)
a <- commandArgs(TRUE); MODE <- a[1]; OUT <- a[2]; I <- "data/mechanism_inputs"
g <- function(f, y) { z <- fread(f, colClasses = list(character = "deaths")); z[, `:=`(year = suppressWarnings(as.integer(year)), pop = suppressWarnings(as.numeric(population)), fips = as.integer(fips))]
  z <- z[year %in% y & !is.na(pop) & pop > 0]; z[, hid := deaths == "Suppressed"][, n := suppressWarnings(as.numeric(deaths))]; z[, .(fips, year, pop, hid, n)] }
D <- rbind(g(file.path(I, "wonder_mcd_synth_t404.tsv"), 2010:2017), g(file.path(I, "wonder_sr_synth_2018_2024.tsv"), 2018:2024))
X <- unique(fread(file.path(I, "frame.csv"), select = c("fips", "st", "urbrur", "econ_distress", "rx_log", "interstate", "courier", "ntl", "urban", "density")))
stopifnot(!anyDuplicated(X$fips))
X[fread(file.path(I, "mail_facilities.csv")), mail := i.mail6_near, on = "fips"]
X[fread("out/plan1947.csv"), plan := i.plan47, on = "fips"]
X[fread("out/county_layer.csv"), mkt := i.hub, on = "fips"]
C <- fread("data/pop1950/cencounts.csv", colClasses = "character")[, .(fips = suppressWarnings(as.integer(fips)), p50 = suppressWarnings(as.numeric(pop1950)))]
C[fips == 12025, fips := 12086L]; X[C[!is.na(fips)], p50 := i.p50, on = "fips"]
early <- function(f, nm) { z <- g(f, 2010:2013)[, .(r = log1p(1e5 * sum(fifelse(hid, 5, n), na.rm = TRUE) / sum(pop))), by = fips]; X[z, (nm) := i.r, on = "fips"] }
early("data/wonder_ucd_od_county_year.tsv", "e1"); early(file.path(I, "wonder_mcd_heroin_t401.tsv"), "e2"); early(file.path(I, "wonder_mcd_rx_t402_t403.tsv"), "e3")
A <- fread(file.path(I, "arrival_halfyear.csv"))[, .(st = st_fips, t0 = arr_p05)]
D <- merge(merge(D, X, by = "fips"), A, by = "st")[!is.na(t0)]
D[, share := pmax(0, pmin(1, year + 1 - t0))]
D[, l50 := log(p50)][, gr := log(mean(pop)) - l50, by = fips]
D <- D[is.finite(l50) & complete.cases(D[, .(plan, mkt, mail, courier, e1, e2, e3, econ_distress, rx_log, ntl, urban, density)])]
D[, `:=`(zi = interstate * share, zp = plan * share, zm = mkt * share, za = mail * share, zc = courier * share)]
cat("counties", uniqueN(D$fips), " SD of plan across counties", round(sd(unique(D[, .(fips, plan)])$plan), 3), "\n")
Ec <- function(mu) mu * (ppois(8, mu)) / (ppois(9, mu) - ppois(0, mu)) # E[y | 1..9] = mu P(0..8) / P(1..9)
fit <- function(d, rhs, full, w = NULL, tol = 1e-8) { d <- copy(d); d[, y := fifelse(hid, 5, n)]
  sl <- paste0("econ_distress, rx_log, ntl, urban, density", if (full) ", e1, e2, e3, l50, gr" else "")
  f <- as.formula(sprintf("y ~ %s + za + zc | fips + st^year + urbrur^year + year[%s]", rhs, sl)); prev <- 9
  for (i in 1:3000) { m <- fepois(f, d, offset = ~log(pop), weights = w, cluster = ~st, notes = FALSE, warn = FALSE); mu <- predict(m, newdata = d)
    k <- d$hid & !is.na(mu); d[k, y := fifelse(mu[k] < 1e-8, 1, Ec(mu[k]))]; b <- coef(m)[1]; if (abs(b - prev) < tol) break; prev <- b }
  c(b = unname(b), se = unname(se(m)[1]), it = i) }
if (MODE == "rows") { t0 <- Sys.time()
  wt <- D[year == 2013][, .(fips, w13 = pop)]; D[wt, w13 := i.w13, on = "fips"]; W <- D[!is.na(w13)]
  R <- rbind(data.table(row = "plan, main controls", t(fit(D, "zp", FALSE))), data.table(row = "plan, three pre-fentanyl controls", t(fit(D, "zp + zm", TRUE))),
    data.table(row = "plan, three controls, weighted by 2013 population", t(fit(W, "zp + zm", TRUE, ~w13))),
    data.table(row = "plan with interstate beside it, three controls", t(fit(D, "zp + zi + zm", TRUE))))
  print(R, digits = 4); fwrite(R, OUT); print(Sys.time() - t0) }
if (MODE == "loso") { R <- rbindlist(lapply(sort(unique(D$st)), function(s) data.table(left_out = s, t(fit(D[st != s], "zp + zm", TRUE)))))
  fwrite(R, OUT); print(R[order(b)][c(1:4, .N - 2:0)], digits = 3) }
if (MODE == "boot") { set.seed(as.integer(a[3])); S <- unique(D$st); B <- as.integer(a[4])
  R <- rbindlist(lapply(1:B, function(r) { q <- sample(S, replace = TRUE)
    e <- rbindlist(lapply(seq_along(q), function(j) D[st == q[j]][, `:=`(fips = fips * 100L + j, st = st * 100L + j)])); data.table(rep = r, t(fit(e, "zp + zm", TRUE))) }))
  fwrite(R, OUT); cat("bootstrap SD", round(sd(R$b), 4), " 2.5-97.5%", round(quantile(R$b, c(.025, .975)), 3), "\n") }
