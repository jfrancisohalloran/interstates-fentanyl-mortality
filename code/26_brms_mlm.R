# Bayesian multilevel Poisson model for synthetic-opioid (T40.4) overdose deaths,
# county x year 2010-2020, with suppressed WONDER cells interval-censored to [1, 9].
#   level 1: county-years; level 2: counties (random intercepts); state x year random
#   intercepts stand in for the state-year fixed effects;
#   random slopes by state on interstate x post and mail_near x post: the multilevel
#   question, whether the infrastructure effect differs across states and by how much.
# Urban-rural x year, and year-specific slopes on distress and prescribing, enter as
# fixed effects, as in the frequentist models.
# Usage: Rscript 26_brms_mlm.R FRAME_CSV OUT_DIR
suppressMessages({library(data.table); library(brms)})
a <- commandArgs(TRUE); f <- fread(a[1])[outcome == "synthetic"]; O <- a[2]
f <- f[!(arrival == 2018 & year >= 2018) & wpop > 0]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post, ap = ma180 * post,
         cens = fifelse(supp, "interval", "none"), y = fifelse(supp, 1, deaths), y2 = fifelse(supp, 9, deaths),
         yr = factor(year), lpop = log(wpop / 1e5))]
fml <- bf(y | cens(cens, y2) ~ 1 + ip + mp + cp + ap + offset(lpop) + yr + yr:urbrur + yr:econ_distress + yr:rx_log +
            (1 | fips) + (1 | sy) + (0 + ip + mp | st))
pri <- c(prior(normal(0, 1), class = "b"), prior(exponential(2), class = "sd"))
m <- brm(fml, data = f, family = poisson(), prior = pri, chains = 4, cores = 4, iter = 1500, warmup = 750,
         backend = "rstan", seed = 20261027, init = 0, control = list(adapt_delta = 0.9), refresh = 100)
saveRDS(m, file.path(O, "brms_synthetic.rds"))
print(summary(m), digits = 3)
fx <- fixef(m)[c("ip", "mp", "cp", "ap"), ]
print(round(fx, 3))
re <- ranef(m)$st[, , ]
st_slopes <- data.table(st = rownames(re[, , "ip"]), ip = fixef(m)["ip", 1] + re[, "Estimate", "ip"],
                        mp = fixef(m)["mp", 1] + re[, "Estimate", "mp"])
fwrite(st_slopes, file.path(O, "brms_state_slopes.csv"))
fwrite(as.data.table(fx, keep.rownames = "term"), file.path(O, "brms_fixef.csv"))
fwrite(as.data.table(VarCorr(m)$st$sd, keep.rownames = "term"), file.path(O, "brms_state_sd.csv"))
