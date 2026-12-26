# The national estimates with and without two measures the model holds constant: closeness to an international mail facility and courier
# employment, each multiplied by the share of the year after arrival (Supplement, Section S6 and Table S46).
# Each row runs the text of the script behind the printed estimate; "without" takes the two terms out of its formula and changes nothing else.
#   em DATE           code/252's censored likelihood at arr_p1_persist (1% of reports) or arr_p05 (first appearance): the main model with both
#                     terms, with each alone and with neither, and the model with the placebo road
#   mi with|without   code/84's imputation, 20 fits after 5 rounds
#   fills             code/252's data with suppressed counts at 5, 1 and 9
#   plan t05|t1       code/281's fits of the 1947 routes at first appearance or at the 1% date, main controls and the three pre-fentanyl controls
#   overlap           the correlation of each measure with interstate density, across all counties and inside states
# Prints and writes estimates only, never counts of deaths.
# Usage: Rscript code/288_without_mail_terms.R MODE ARG OUT_CSV (ARG is - for fills and overlap)
suppressMessages({library(data.table); library(fixest)})
MODE_ <- commandArgs(TRUE)[1]; ARG <- commandArgs(TRUE)[2]; OUT_ <- commandArgs(TRUE)[3]; IN_ <- "data/mechanism_inputs"; ROWS <- list()
once <- function(s, old, new) { stopifnot(sum(grepl(old, s, fixed = TRUE)) == 1); sub(old, new, s, fixed = TRUE) }   # the text must be there once
keep <- function(model, terms, estimate, b, se) ROWS[[length(ROWS) + 1]] <<- data.table(model, terms, estimate, b, se, pct = 100 * (exp(b) - 1))
SETS <- list(c("both", " + mp + cp"), c("neither", ""), c("mail facility only", " + mp"), c("courier employment only", " + cp"))

if (MODE_ %in% c("em", "fills", "overlap")) {          # the data and the fitting functions of code/252, without its rows
  s <- readLines("code/252_table1_rows_em.R"); s <- s[seq_len(grep("^rows <- list\\(\\)", s) - 1)]
  s <- sub("^a <- commandArgs.*$", "I <- IN_; setFixest_nthreads(2)", s); eval(parse(text = s)) }

if (MODE_ == "em") { d <- mk(ARG)
  for (v in SETS) { m <- em(d, paste0("ip", v[2])); keep("censored likelihood", v[1], "interstate density", coef(m)[["ip"]], se(m)[["ip"]]) }
  for (v in SETS[1:2]) { m <- em(d, paste0("ip + hp", v[2])); for (w in list(c("ip", "interstate density"), c("hp", "the placebo road")))   # not k, which code/252 uses
    keep("censored likelihood, with the placebo road", v[1], w[2], coef(m)[[w[1]]], se(m)[[w[1]]]) } }

if (MODE_ == "fills") { d <- mk("arr_p1_persist")
  for (n in c(5, 1, 9)) for (v in SETS[1:2]) { d[, y := fifelse(supp, n, dd)]
    m <- fepois(as.formula(paste0("y ~ ip", v[2], " | fips + sy + uy + ", CT)), d, offset = ~log(wpop), cluster = ~st, notes = FALSE)
    keep(paste("suppressed counts at", n), v[1], "interstate density", coef(m)[["ip"]], se(m)[["ip"]]) } }

if (MODE_ == "mi") { Sys.setenv(ARRIVAL_CLOCK = "halfyear"); tmp <- tempfile(fileext = ".csv"); setFixest_nthreads(2)
  s <- readLines("code/84_table1_mi.R"); old <- "fml <- y ~ ip + mp + cp | fips"; stopifnot(sum(grepl(old, s, fixed = TRUE)) == 1)
  if (ARG == "without") s <- once(s, old, "fml <- y ~ ip | fips")
  e <- new.env(); e$commandArgs <- function(...) c(IN_, tmp, "20", "5"); invisible(capture.output(eval(parse(text = s), e))); r <- fread(tmp)[term == "ip"]
  keep("imputed", if (ARG == "without") "neither" else "both", "interstate density", r$b, r$se) }

if (MODE_ == "plan") { s <- readLines("code/281_plan_drug_test_race.R")
  for (v in SETS[1:2]) { e <- new.env(); eval(parse(text = if (v[1] == "both") s else once(s, " + za + zc", "")), e); setFixest_nthreads(2)
    for (w in list(list("main controls", "zp", "S0", FALSE), list("three pre-fentanyl controls", "zp + zm", "S3", TRUE))) {
      d <- e$build("fent", ARG, w[[4]]); m <- e$fit(d[!is.na(plan)], w[[2]], e[[w[[3]]]], 1e-8); keep(paste("censored likelihood,", w[[1]]), v[1], "planned density, 1947", m$b, m$se) } } }

if (MODE_ == "overlap") { b <- unique(base[, .(fips, st, interstate, mail_near, courier)]); u <- function(x) x - ave(x, b$st)
  R <- rbindlist(lapply(c("mail_near", "courier"), function(k) data.table(measure = k, counties = nrow(b), all = cor(b$interstate, b[[k]]), inside_states = cor(u(b$interstate), u(b[[k]])))))
} else R <- rbindlist(ROWS)
print(R, digits = 4); fwrite(R, OUT_)
