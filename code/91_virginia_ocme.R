# Section 34's item 4(a): Table 1's model within Virginia, on the Office of the Chief Medical Examiner's fentanyl deaths by
# locality, which are not suppressed (data/raw/va_ocme/, 62_pull_virginia.py). OCME counts deaths where the injury happened,
# all manners; Bedford City is folded into Bedford County throughout. Poisson with locality and urban-rural x year FE, year
# slopes on controls D, interstate, mail and courier x post (Virginia's arrival date), SEs clustered by locality; populations
# from the WONDER extract. Exposures keep Table 1's national scaling (per SD across all counties).
# V1 (descriptive: one state gives it little power): interstate x post. Variants: main (controls D, 2010-2024); controls C;
# 2010-2019; and WONDER's Virginia counts in the same model (suppressed = 5 and 1), to show what suppression does there.
# V2: within Virginia, the first year the pooled rate of the localities with an interstate reaches 25% (and 50%) of its
# own 2010-2024 peak, against the rest's: the rest's year minus theirs, with a permutation p (the interstate labels
# reshuffled across localities NPERM times; 0 skips it), and their year minus the arrival date.
# "_counties" versions leave out the 38 independent cities (FIPS 51500 and up), where OCME places deaths by injury
# that may draw in residents of the counties around them.
# Usage: Rscript 91_virginia_ocme.R IN_DIR VA_CSV OUT_CSV [NPERM]   (ARRIVAL_CLOCK=halfyear for the shared clock)
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]; NPERM <- if (length(a) > 3) as.integer(a[4]) else 999L
fr <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(fr[st == 51], fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
HY <- Sys.getenv("ARRIVAL_CLOCK") == "halfyear"   # section 33a: ds-core v5 half-year dates (arr_p1_persist)
arr_read <- function(I, keep_state = FALSE) {
  a <- fread(file.path(I, "arrival_dqs.csv"))[, .(st, state, arrival = arr_share1)]
  if (HY) { hf <- Sys.getenv("ARRIVAL_FILE", file.path(I, "arrival_halfyear.csv"))
    if (!nzchar(Sys.getenv("ARRIVAL_FILE"))) stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
    h <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist)]
    a <- merge(a[, .(st, state)], h, by = "st") }
  if (keep_state) a else a[, .(st, arrival)] }
A <- arr_read(I)[st == 51, arrival]
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))[fips %in% base$fips & wpop > 0]
v <- fread(a[2])[period == "full year" & !is.na(fips) & year %in% 2010:2024]
v[fips == 51515L, fips := 51019L]   # Bedford City, merged into Bedford County in 2014
v <- v[, .(ocme = sum(fentanyl_deaths, na.rm = TRUE)), by = .(fips, year)]
f <- merge(merge(w, v, by = c("fips", "year")), base, by = "fips")
f[, `:=`(uy = paste(urbrur, year), post = pmin(pmax(year + 1 - A, 0), 1), conn = interstate > min(fr$interstate) + 1e-9)]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
fit <- function(vn, y, ctl = "D", to = 2024, fill = NA, cities = TRUE) { d <- copy(f[year <= to & (cities | fips < 51500)])
  d[, dv := get(y)]; if (!is.na(fill)) d[supp == TRUE, dv := fill]
  m <- fepois(as.formula(paste("dv ~ ip + mp + cp | fips + uy +", SL[[ctl]])), d, offset = ~log(wpop), cluster = ~fips, notes = FALSE)
  ct <- coeftable(m); data.table(variant = vn, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m)) }
out <- rbind(fit("main", "ocme"), fit("controls_C", "ocme", "C"), fit("to2019", "ocme", to = 2019), fit("main_counties", "ocme", cities = FALSE),
             fit("wonder_fill5", "deaths", fill = 5), fit("wonder_fill1", "deaths", fill = 1))
Q <- c(rel25 = .25, rel50 = .5)
v2 <- function(cities, sfx) { d <- f[cities | fips < 51500]; loc <- unique(d[, .(fips, conn)])
  signal <- function(cl) { r <- d[loc[, .(fips, g = cl)], on = "fips"][, .(rate = sum(ocme) / sum(wpop)), by = .(g, year)]
    r[, rel := rate / max(rate), by = g]
    sapply(Q, function(q) { s <- r[rel >= q, .(s = min(year)), by = g]; c(s[g == FALSE, s] - s[g == TRUE, s], s[g == TRUE, s] - A) }) }
  obs <- signal(loc$conn)
  set.seed(20261034L); perm <- if (NPERM > 0) replicate(NPERM, signal(sample(loc$conn))[1, ]) else matrix(NA_real_, length(Q), 1)
  rbind(data.table(variant = paste0(names(Q), sfx), term = "V2 rest minus connected (years)", b = obs[1, ], se = NA_real_,
                   p = if (NPERM > 0) (1 + rowSums(perm >= obs[1, ])) / (NPERM + 1) else NA_real_, n = nrow(loc)),
        data.table(variant = paste0(names(Q), sfx), term = "V2 connected minus arrival (years)", b = obs[2, ], se = NA_real_, p = NA_real_, n = nrow(loc))) }
out <- rbind(out, v2(TRUE, ""), v2(FALSE, "_counties"))
fwrite(out, a[3]); print(out, digits = 3)
