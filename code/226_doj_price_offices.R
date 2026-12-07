# The price test with US Attorney's office effects. Each press release comes from one US Attorney's office, whose charging and
# publicity choices may differ, and in states with several districts the state effects in 159 and 189 do not absorb them. The
# office is in each buy's `component` field (158 keeps the release's DOJ component, e.g. "USAO - Kentucky, Eastern"); a buy
# whose component names no office gets its state's name, so in one-district states the office effect equals the state effect.
# Part 1: 159's "+ size and urban" spec for each drug and for the pooled trafficked drugs, with state effects (159's own, as a
# check) and then with office effects in their place; SEs clustered by county, then by office. Part 2: 189's runs (its NIBRS
# weights and wild cluster bootstrap) with office effects in place of state effects, by evaluating 189's code with its two
# formulas changed. Run only if the NIBRS and layer files are given.
# Reads as robust if the edge step and the gradient keep their sign and size with office effects; if they shrink toward zero, part of the
#   remoteness gradient sat between offices (which releases describe buys, and from where), not within them.
# Usage:
#   [DOJ_EXCLUDE=FLAGS_CSV] Rscript code/226_doj_price_offices.R PANEL_CSV FRAME_CSV OUT_CSV [NIBRS_AGENCY_YEAR_CSV COUNTY_LAYER_CSV]
# Writes OUT_CSV (part 1) and, for part 2, OUT_CSV with "_weighted" in its name. Coefficients only.
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
src <- readLines(file.path(dirname(self), "159_doj_price_test.R"))
eval(parse(text = src[seq_len(grep("^specs <- ", src) - 1)]))   # 159's buys: d, with lp, lq, grp, lpop, urban, st, year, loc_source
OUT1 <- a[3]

stopifnot("component" %in% names(d))
cp <- fcoalesce(as.character(d$component), "")
mo <- regexpr("USAO - [A-Za-z .]+?(, (Eastern|Western|Northern|Southern|Middle|Central))?(?=,|$)", cp, perl = TRUE)
d[, office := ifelse(mo > 0, substring(cp, mo, mo + attr(mo, "match.length") - 1), NA_character_)]
cat("Buys with an office named:", d[!is.na(office), .N], "of", nrow(d), "| offices:", uniqueN(d$office, na.rm = TRUE), "\n")
d[is.na(office), office := paste("state", st)]
cat("States with more than one office among the buys:", paste(d[, uniqueN(office), by = st][V1 > 1, st], collapse = " "), "\n")

FX <- list("state effects (159)" = "lp ~ lq + grp + lpop + urban | st + year", "office effects" = "lp ~ lq + grp + lpop + urban | office + year",
           "office x year effects" = "lp ~ lq + grp + lpop + urban | office^year")
CON1 <- list("edge: no interstate minus other interstate" = c(grpnear = 0.5, grpfar = 0.5), "gradient: far minus near" = c(grpfar = 1, grpnear = -1),
             "near minus other interstate" = c(grpnear = 1), "far minus other interstate" = c(grpfar = 1), "hub minus other interstate" = c(grphub = 1))
pooled <- d[drugset %in% c("fentanyl powder", "fentanyl pills", "heroin", "methamphetamine", "cocaine")][, drugset := "trafficked drugs pooled"]
pooled[, du := paste(drug, unit == "pill")]
rows <- list()
for (ds in c(unique(d$drugset), "trafficked drugs pooled")) for (sp in names(FX)) for (cl in c("fips", "office")) {
  x <- if (ds == "trafficked drugs pooled") pooled else d[drugset == ds]
  f <- if (ds == "trafficked drugs pooled") sub("\\| ", "| du + ", FX[[sp]]) else FX[[sp]]
  if (nrow(x) < 30 || uniqueN(x$group) < 3) next
  m <- tryCatch(feols(as.formula(f), x, cluster = as.formula(paste0("~", cl))), error = function(e) NULL)
  if (is.null(m)) next
  b <- coef(m); V <- vcov(m)
  for (k in names(CON1)) {
    v <- CON1[[k]]; v <- v[names(v) %in% names(b)]; if (length(v) == 0) next
    e <- sum(v * b[names(v)]); s <- sqrt(drop(t(v) %*% V[names(v), names(v), drop = FALSE] %*% v))
    rows[[length(rows) + 1]] <- data.table(drug = ds, effects = sp, cluster = cl, contrast = k, est = e, se = s, buys = nobs(m),
                                           counties = uniqueN(x$fips), offices = uniqueN(x$office), off_network = sum(x$group %in% c("near", "far")))
  }
}
R1 <- rbindlist(rows)[, `:=`(z = est / se, pct = 100 * (exp(est) - 1))]
fwrite(R1, OUT1)
options(width = 230)
print(R1[cluster == "fips", .(drug, effects, contrast, cell = sprintf("%+.1f%% (z %.1f)", pct, z), buys, counties, offices)], row.names = FALSE)
cat("Percent differences in price per unit at the same quantity, SEs clustered by county; OUT_CSV also holds SEs clustered by office.\n\n")

if (length(a) >= 5) {   # part 2: 189 with office effects
  s189 <- readLines(file.path(dirname(self), "189_doj_price_weighted.R"))
  s189 <- s189[(grep("^eval\\(parse", s189)[1] + 1):length(s189)]   # 189 after its own copy of 159's setup, which ran above
  i <- grep("^FP <- ", s189); stopifnot(length(i) == 1)
  s189[i] <- 'FP <- "lp ~ lq + grp + lpop + urban | du + office + year"; FM <- "lp ~ lq + grp + lpop + urban | office + year"'
  a[3] <- sub("(\\.[A-Za-z]+)?$", "_weighted\\1", OUT1)
  cat("Part 2: 189 with office effects, writing", a[3], "\n")
  eval(parse(text = s189))
}
