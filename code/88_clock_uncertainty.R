# Section 33's dating-uncertainty sensitivity: Table 1 (77) and the event study (82) re-estimated over K sets of drawn
# state arrival dates on the half-year clock, combined with Rubin's rules. Main scheme: date = arr_p1_persist + SD x t(4),
# independent across states. Secondary: one bootstrap draw of the date per state (arrival_halfyear_draws.csv), sampled
# independently across states.
# Writes OUT_DIR/clock_uncertainty_draws.csv (every draw) and clock_uncertainty.csv (pooled).
# Usage: Rscript 88_clock_uncertainty.R MECH_DIR CODE_DIR OUT_DIR [K]
suppressMessages(library(data.table))
a <- commandArgs(TRUE); I <- normalizePath(a[1]); CD <- normalizePath(a[2]); O <- a[3]; K <- if (length(a) > 3) as.integer(a[4]) else 50L
dir.create(file.path(O, "draws"), recursive = TRUE, showWarnings = FALSE)
pf <- file.path(I, "arrival_halfyear.csv"); df <- file.path(I, "arrival_halfyear_draws.csv")
stopifnot(unname(tools::md5sum(pf)) == "4ffd730e501b3e06a5986967a2dfdaa5", unname(tools::md5sum(df)) == "0d248503ae928c167f967167ac79f6cf")
pt <- fread(pf)[, .(st_fips, arr_p1_persist, arr_p1_persist_sd)]
dr <- fread(df)[, .(st_fips, draw, arr_p1_persist)]
set.seed(20261043)
RS <- file.path(R.home("bin"), "Rscript")
run1 <- function(scheme, k) {
  d <- if (scheme == "t4") pt[, .(st_fips, arr_p1_persist = arr_p1_persist + arr_p1_persist_sd * rt(.N, 4), arr_p1_persist_sd)]
       else dr[, .SD[sample.int(.N, 1)], by = st_fips][, .(st_fips, arr_p1_persist, arr_p1_persist_sd = NA_real_)]
  w <- file.path(O, "draws", sprintf("%s_%02d", scheme, k)); dir.create(w, showWarnings = FALSE)
  af <- file.path(w, "arrival.csv"); fwrite(d, af)
  Sys.setenv(ARRIVAL_CLOCK = "halfyear", ARRIVAL_FILE = af)   # inherited by the child Rscript (system2's env is Unix-only)
  q <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
  system2(RS, c(q(file.path(CD, "77_table1.R")), q(I), q(file.path(w, "t1.csv"))), stdout = FALSE, stderr = FALSE)
  system2(RS, c(q(file.path(CD, "82_event_study.R")), q(I), q(w)), stdout = FALSE, stderr = FALSE)
  r <- rbind(fread(file.path(w, "t1.csv"))[, .(model = "table1", stat = term, variant, b, se)],
             fread(file.path(w, "event_study_summary.csv"))[, .(model = "event", stat = paste(exposure, stat), variant, b, se)])
  r[, `:=`(scheme = scheme, k = k)]; unlink(w, recursive = TRUE); r }
R <- rbindlist(lapply(c("t4", "empirical"), function(s) rbindlist(lapply(seq_len(K), function(k) run1(s, k)))))
fwrite(R, file.path(O, "clock_uncertainty_draws.csv"))
P <- R[, { W <- mean(se^2); B <- var(b); Tv <- W + (1 + 1 / .N) * B
  .(draws = .N, b = mean(b), se = sqrt(Tv), p_one_sided = pnorm(-mean(b) / sqrt(Tv)), frac_from_dating = (1 + 1 / .N) * B / Tv) },
  by = .(scheme, model, stat, variant)]
fwrite(P, file.path(O, "clock_uncertainty.csv"))
print(P[variant %in% c("main") & (model == "table1" | grepl("^interstate", stat))], digits = 3)
