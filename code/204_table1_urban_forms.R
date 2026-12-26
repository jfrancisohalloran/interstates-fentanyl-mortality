# How sensitive is Table 1's interstate term to the functional form of the urban controls, and does any form take it to zero?
# Table 1 (77_table1.R) enters night-time lights, urban share and log density as year-specific
# linear slopes only. This refits the same model, same sample and half-year clock, with other forms:
#   linear      Table 1's own, for reference
#   quadratic   adds year slopes on the squares of the three
#   log_ntl     log(1 + night lights) in place of night lights
#   interact    adds year slopes on lights x density and urban share x density
#   deciles     year-specific effects for deciles of each of the three, in place of the slopes
#   logpop      linear, plus year slopes on log population (the county's mean over the panel)
#   popdecile   linear, plus population decile x year effects
#   flexible    deciles of the three and population decile x year together
# each with suppressed cells at 5, 1 and 9. Predictions: the interstate term stays positive under every form
# at fills 5 and 9; it falls by less than a third from Table 1's +0.124 under the forms without population, and may fall further with
# population in, since density and population are close; at fill 1 it is already not distinguishable from zero. A form that takes the
# term at fill 5 below +0.050, the no-effect mean, would count against a higher level.
# Writes OUT_CSV (estimates only).  Usage: ARRIVAL_CLOCK=halfyear Rscript 204_table1_urban_forms.R IN_DIR OUT_CSV
suppressMessages({library(data.table); library(fixest)})
a <- commandArgs(TRUE); I <- a[1]
base <- unique(fread(file.path(I, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(I, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
stopifnot(Sys.getenv("ARRIVAL_CLOCK") == "halfyear")
hf <- file.path(I, "arrival_halfyear.csv"); stopifnot(unname(tools::md5sum(hf)) == "4ffd730e501b3e06a5986967a2dfdaa5")
arr <- fread(hf)[, .(st = st_fips, arrival = arr_p1_persist)]
rd <- function(file, yrs) {
  x <- fread(file.path(I, file), colClasses = c(fips = "integer", deaths = "character"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
f <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(f, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), post = pmin(pmax(year + 1 - arrival, 0), 1))]
f[, `:=`(ip = interstate * post, mp = mail_near * post, cp = courier * post)]
f[, logpop := log(mean(wpop)), by = fips]
dec <- function(x) as.integer(cut(x, unique(quantile(x, 0:10 / 10, na.rm = TRUE)), include.lowest = TRUE))
cty <- unique(f[, .(fips, ntl, urban, density, logpop)])
cty[, `:=`(ntl_d = dec(ntl), urban_d = dec(urban), dens_d = dec(density), pop_d = dec(logpop))]
f <- merge(f, cty[, .(fips, ntl_d, urban_d, dens_d, pop_d)], by = "fips")
f[, `:=`(ntl2 = ntl^2, urban2 = urban^2, density2 = density^2, lntl = log1p(pmax(ntl, 0)), ntl_dens = ntl * density, urb_dens = urban * density,
         ny = paste(ntl_d, year), uby = paste(urban_d, year), dy = paste(dens_d, year), py = paste(pop_d, year))]
CD <- "year[econ_distress, rx_log"
FORMS <- c(linear = paste0(CD, ", ntl, urban, density]"),
           quadratic = paste0(CD, ", ntl, urban, density, ntl2, urban2, density2]"),
           log_ntl = paste0(CD, ", lntl, urban, density]"),
           interact = paste0(CD, ", ntl, urban, density, ntl_dens, urb_dens]"),
           deciles = paste0(CD, "] + ny + uby + dy"),
           logpop = paste0(CD, ", ntl, urban, density, logpop]"),
           popdecile = paste0(CD, ", ntl, urban, density] + py"),
           flexible = paste0(CD, "] + ny + uby + dy + py"))
out <- rbindlist(lapply(names(FORMS), function(fn) rbindlist(lapply(c(5, 1, 9), function(v) { d <- copy(f); d[supp == TRUE, deaths := v]
  m <- fepois(as.formula(paste("deaths ~ ip + mp + cp | fips + sy + uy +", FORMS[[fn]])), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
  ct <- coeftable(m); data.table(form = fn, fill = v, term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4], n = nobs(m)) }))))
fwrite(out, a[2])
print(dcast(out[term == "ip"], form ~ fill, value.var = c("b", "se")), digits = 3)
