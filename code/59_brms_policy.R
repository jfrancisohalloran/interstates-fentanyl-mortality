# Section 26, test S: the section 16 Bayesian model with two state-policy moderators, Medicaid
# expansion and the mandate that prescribers use the state's prescription monitoring program (PDMP),
# each as in effect on July 1 of the year before the state's arrival (frame.csv arrival dates, as in
# sections 16-17; PDMP carried forward past 2019). Adds ip x expansion and ip x PDMP mandate to the
# model of 39_brms_moderator.R in place of the heroin-market terms; everything else is unchanged.
# Reports the state SD of the interstate slope, to compare with section 16 (0.112) and H3.
# BRMS_THREADS > 1 runs cmdstanr with that many threads per chain.
# Usage: Rscript 59_brms_policy.R FRAME_CSV ARRIVAL_DQS_CSV STATE_POLICY_CSV OUT_DIR
suppressMessages({library(data.table); library(brms)})
a <- commandArgs(TRUE); f <- fread(a[1])[outcome == "synthetic"]; O <- a[4]
f <- merge(f, fread(a[2])[, .(st, state)], by = "st")
pre <- unique(f[, .(state, year = arrival - 1L)])
pol <- fread(a[3])[, .(state, year, exp_pre = medicaid_exp_filled, pdmp_pre = pdmp_mandate_filled)]
pre <- merge(pre, pol, by = c("state", "year"), all.x = TRUE)
print(pre[order(state)], nrows = 60)
f <- merge(f, pre[, .(state, exp_pre, pdmp_pre)], by = "state")
f <- f[!(arrival == 2018 & year >= 2018) & wpop > 0]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, ap = ma180 * post,
         cens = fifelse(supp, "interval", "none"), y = fifelse(supp, 1, deaths), y2 = fifelse(supp, 9, deaths),
         yr = factor(year), lpop = log(wpop / 1e5))]
fml <- bf(y | cens(cens, y2) ~ 1 + ip + mp + ip:exp_pre + ip:pdmp_pre + cp + ap + offset(lpop) + yr + yr:urbrur + yr:econ_distress + yr:rx_log +
            (1 | fips) + (1 | sy) + (0 + ip + mp | st))
pri <- c(prior(normal(0, 1), class = "b"), prior(exponential(2), class = "sd"))
th <- as.integer(Sys.getenv("BRMS_THREADS", "1"))
m <- brm(fml, data = f, family = poisson(), prior = pri, chains = 4, cores = 4, iter = 1500, warmup = 750,
         backend = if (th > 1) "cmdstanr" else "rstan", threads = if (th > 1) threading(th) else NULL,
         seed = 20261028, init = 0, control = list(adapt_delta = 0.9), refresh = 100)
saveRDS(m, file.path(O, "brms_policy.rds"))
print(summary(m), digits = 3)
fx <- fixef(m)[c("ip", "mp", "ip:exp_pre", "ip:pdmp_pre", "cp", "ap"), ]
print(round(fx, 3))
fwrite(as.data.table(fx, keep.rownames = "term"), file.path(O, "brms_pol_fixef.csv"))
fwrite(as.data.table(VarCorr(m)$st$sd, keep.rownames = "term"), file.path(O, "brms_pol_state_sd.csv"))
