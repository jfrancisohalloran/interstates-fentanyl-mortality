# Section 39f, check 1: is the opioid weaker off the network? Naloxone doses as a proxy for strength, in Pennsylvania's
# Overdose Information Network (ODIN, Open Data PA hbkk-dwy3, the Internet Archive's copy of 2024-11-02; source folder
# pa_odin_overdose). ODIN has one row per victim and suspected drug, so it is first collapsed to one row per victim. Among
# victims given naloxone, three outcomes:
#   doses  the number of naloxone doses;  two_plus  two or more doses;  no_response  "NO RESPONSE TO NALOXONE".
# Groups as in 38b and 39b, by the county of the incident: counties with an interstate (48 in Pennsylvania), and the nearer (16) and farther (3)
# halves of counties with none, split at the national median. Pennsylvania has no NDIC hub county, so the hub step can't be read.
# Model: Poisson (doses) or logit, with year effects; who gave the naloxone (law enforcement, EMS, fire, good samaritan, other); response time;
# dose size (2 mg, 4 mg, unknown); suspected drugs (fentanyl, fentanyl analog, heroin, prescription opioid, stimulant, benzodiazepine, alcohol,
# unknown); age band and sex; log population and urban share of the county. SEs clustered by county (67).
#
# PREDICTIONS (written 2026-11-03, before this ran):
#  N1. 39e's revision of 39d: fentanyl purity barely falls below the first step down from wholesale, so units at the network's edge are no weaker.
#      Victims in counties with an interstate need no more naloxone than those in the nearer half of counties with none.
#  N2. 39d's original potency channel predicts the opposite: units weaker off the network, so fewer doses there. Interstate counties above the
#      nearer half, with the 95% interval above zero, would bring the potency channel back at the edge and overturn 39e's point 1.
#  N3. No gradient among counties with none (nearer half no different from the farther half); with three farther counties this is noisy.
#  Caveats to report: doses also reflect who responds and how fast, local protocols, and drugs naloxone doesn't reverse (xylazine, stimulants,
#      benzodiazepines); ODIN reporting is voluntary and varies by county; a victim's suspected drugs are first responders' guesses.
# Usage (repo root):  Rscript code/152_odin_naloxone.R ODIN_CSV FRAME_CSV OUT_CSV
suppressMessages({library(data.table); library(fixest)})
setFixest_notes(FALSE)
a <- commandArgs(TRUE)
d <- fread(a[1]); FR <- fread(a[2]); OUT <- a[3]
setnames(d, gsub("[^A-Za-z]", "_", names(d)))
d[, `:=`(fips = 42000L + as.integer(Incident_County_FIPS_Code), year = as.integer(regmatches(Incident_Date, regexpr("(19|20)[0-9]{2}", Incident_Date))))]
drug <- function(x, p) as.integer(any(grepl(p, x)))
v <- d[, .(fips = fips[1], year = year[1], nal = Naloxone_Administered[1], doses = Dose_Count[1], unit = Dose_Unit[1],
           who = fcoalesce(Third_Party_Admin_Desc[1], "LAW ENFORCEMENT"), rt = fcoalesce(Response_Time_Desc[1], "NOT RECORDED"),
           resp = Response_Desc[1], age = Age_Range[1], sex = Gender_Desc[1],
           fent = drug(Susp_OD_Drug_Desc, "^FENTANYL$"), analog = drug(Susp_OD_Drug_Desc, "ANALOG"), heroin = drug(Susp_OD_Drug_Desc, "HEROIN"), rx = drug(Susp_OD_Drug_Desc, "PHARMACEUTICAL OPIOID"),
           stim = drug(Susp_OD_Drug_Desc, "COCAINE|METH"), benzo = drug(Susp_OD_Drug_Desc, "BENZO"), alc = drug(Susp_OD_Drug_Desc, "ALCOHOL"), unk = drug(Susp_OD_Drug_Desc, "UNKNOWN")),
       by = .(Incident_ID, Victim_ID)]
vol <- fread("out/county_volume.csv")[, .(fips, present, near)]
med <- vol[present == 0, median(near, na.rm = TRUE)]
vol[, grp := fifelse(present == 1, "on", fifelse(near > med, "nearer", "farther"))]
P <- unique(FR[, .(fips, year, wpop)], by = c("fips", "year"))[, .(lpop = log(mean(wpop))), by = fips]
v <- merge(merge(merge(v, vol[, .(fips, grp)], by = "fips"), P, by = "fips"), unique(FR[, .(fips, urban)], by = "fips"), by = "fips")
n <- v[nal == "Y"]
n[, `:=`(on = as.numeric(grp == "on"), nearh = as.numeric(grp == "nearer"), two_plus = as.integer(doses >= 2),
         no_response = as.integer(resp == "NO RESPONSE TO NALOXONE"), unit = factor(unit))]
cat("Victims:", nrow(v), "; given naloxone:", nrow(n), "\n")
print(n[, .(victims = .N, counties = uniqueN(fips), doses = mean(doses), two_plus = mean(two_plus), no_response = mean(no_response)), by = grp], digits = 3)

ctl <- "on + nearh + lpop + urban + fent + analog + heroin + rx + stim + benzo + alc + unk + i(who) + i(rt) + i(unit) + i(age) + i(sex) | year"
rows <- list()
for (y in c("doses", "two_plus", "no_response")) {
  for (spec in c("all controls", "year only", "all controls, without the Philadelphia region")) {   # the third added after the first run:
    f <- as.formula(sprintf("%s ~ %s", y, if (spec == "year only") "on + nearh | year" else ctl))       # xylazine, which naloxone doesn't reverse,
    dd <- if (grepl("Philadelphia", spec)) n[!fips %in% c(42101, 42017, 42029, 42045, 42091)] else n  # came first to Philadelphia and its collar counties
    m <- if (y == "doses") fepois(f, dd, cluster = ~fips) else feglm(f, dd, family = "binomial", cluster = ~fips)
    b <- coef(m); V <- vcov(m)
    for (k in list(c("edge: on minus nearer", 1, -1), c("on minus farther", 1, 0), c("gradient: nearer minus farther", 0, 1))) {
      w <- c(as.numeric(k[2]), as.numeric(k[3])); e <- sum(w * b[c("on", "nearh")]); s <- sqrt(drop(t(w) %*% V[c("on", "nearh"), c("on", "nearh")] %*% w))
      rows[[length(rows) + 1]] <- data.table(outcome = y, spec, contrast = k[1], est = e, se = s, n = nobs(m))
    }
  }
}
R <- rbindlist(rows)[, `:=`(z = est / se, pct = 100 * (exp(est) - 1), lo = 100 * (exp(est - 1.96 * se) - 1), hi = 100 * (exp(est + 1.96 * se) - 1))]
fwrite(R, OUT)
options(width = 200)
print(R[, .(outcome, spec, contrast, cell = sprintf("%+.0f%% [%+.0f, %+.0f] (z %.1f)", pct, lo, hi, z), n)], row.names = FALSE)
cat("Doses: rate ratios; two_plus and no_response: odds ratios.\n")
