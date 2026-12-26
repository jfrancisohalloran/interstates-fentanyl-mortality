# Section 47: the suppression simulation for the cartel test. 80_validate_table1.R ran 174 (CARTEL_SIM=1, fentanyl
# at 5) on synthetic WONDER files in two worlds without any cartel moderation: null (no connectivity effect) and deep (the plateau 12% higher per
# SD of interstate density everywhere), 250 replicates each, on real county populations, covariates, arrival dates and the real cartel coding.
# For each term, the distribution under each world and where the real estimate (174's output, fentanyl at 5) falls in it.
# For 47b: the rival's world, deepsin (the depth only in Sinaloa territory), and each world's lower-tail share at or below the real estimate.
# Usage: Rscript code/176_cartel_sim_summary.R SIM_RES_DIR REAL_CSV OUT_CSV
suppressMessages(library(data.table)); options(width = 200)
a <- commandArgs(TRUE)
s <- rbindlist(lapply(list.files(a[1], "\\.csv$", full.names = TRUE), fread), fill = TRUE)
cat("replicates:", s[, uniqueN(paste(scenario, rep))], "| errors:", s[model == "error", .N], "\n")
s <- s[model == "cartel"]
real <- fread(a[2])[outcome == "fentanyl" & fill == "5", .(stat = paste(sample, spec, term), real = b)]
o <- s[, .(reps = .N, mean = mean(b), sd = sd(b), p025 = quantile(b, .025), p50 = median(b), p975 = quantile(b, .975)), by = .(scenario, stat)]
o <- merge(o, real, by = "stat", all.x = TRUE)
o[, share_beyond := s[.SD, on = .(scenario, stat), mean(abs(x.b - i.p50) >= abs(i.real - i.p50)), by = .EACHI]$V1]   # two-sided, around the world's median
o[, share_at_or_below := s[.SD, on = .(scenario, stat), mean(x.b <= i.real), by = .EACHI]$V1]   # one-sided: how often the world gives the real value or less
o <- o[order(stat, scenario)]
fwrite(o, a[3])
print(o[, .(stat, scenario, reps, mean = round(mean, 3), sd = round(sd, 3), p025 = round(p025, 3), p975 = round(p975, 3), real = round(real, 3), p_sim = round(share_beyond, 3), at_or_below = round(share_at_or_below, 3))], nrows = 120)
