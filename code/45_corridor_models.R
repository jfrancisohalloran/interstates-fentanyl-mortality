# DHE corridor tests (report section 22; predictions C1-C3 in 21a).
# C1: does the post-arrival interstate effect sit on DHE corridor routes or on other interstates?
# C2: corridor-by-corridor terms.
# C3: which level-2 grouping captures shared year shocks: state, corridor segment, or plain
#     geography (k-means clusters of county centroids with the same number of groups)?
# Section 17 model: 2010-2024 panel, section 14 arrival dates, Poisson with county + state x year +
# urban-rural x year FE, controls C and D, suppressed cells = 5 (bounds 1 and 9), SEs by state.
# Usage: Rscript 45_corridor_models.R OUT_DIR
suppressMessages({library(data.table); library(fixest)})
O <- commandArgs(TRUE)[1]
base <- unique(fread(file.path(O, "frame.csv"))[, .(fips, st, urbrur, econ_distress, rx_log, interstate, courier, ntl, urban, density)])
base <- merge(base, fread(file.path(O, "mail_facilities.csv"))[, .(fips, mail_near = mail6_near)], by = "fips")
dc <- fread(file.path(O, "dhe_corridors.csv"))
base <- merge(base, dc, by = "fips")
cat("counties:", nrow(base), "| presence:", paste(names(table(base$presence)), table(base$presence), collapse = ", "), "\n")
# densities: log(1 + km per 100 km2), each divided by the SD of log(1 + total interstate density)
ld <- function(km) log1p(km / base$area_km2 * 100)
sdt <- sd(ld(base$dhe_km - base$ca99_km + base$non_km + base$aux_km))
base[, `:=`(dhe = ld(dhe_km) / sdt, non = ld(non_km) / sdt, aux = ld(aux_km) / sdt)]
corr <- c("A_W", "A_E", "B", "C", "D", "E", "F", "G", "H")
for (c in corr) set(base, j = paste0("c_", c), value = ld(base[[paste0("km_", c)]]) / sdt)
cat("SD of log total density:", round(sdt, 3), "| corr(dhe, non) =", round(cor(base$dhe, base$non), 3), "\n")

arr <- fread(file.path(O, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
rd <- function(file, yrs) {
  x <- fread(file.path(O, file), colClasses = c(fips = "integer"))[population != "Missing"]
  x[as.integer(year) %in% yrs, .(fips, year = as.integer(year), supp = deaths == "Suppressed",
                                 deaths = suppressWarnings(as.numeric(deaths)), wpop = suppressWarnings(as.numeric(population)))] }
w <- rbind(rd("wonder_mcd_synth_t404.tsv", 2010:2017), rd("wonder_sr_synth_2018_2024.tsv", 2018:2024))
f <- merge(merge(w, base, by = "fips")[wpop > 0], arr, by = "st")
f[, `:=`(sy = paste(st, year), uy = paste(urbrur, year), segy = paste(segment, year), post = as.integer(year >= arrival),
         phase = fifelse(year < arrival, "pre", fifelse(year - arrival <= 2, "early", fifelse(year - arrival <= 5, "middle", "late"))))]
SL <- c(C = "year[econ_distress, rx_log]", D = "year[econ_distress, rx_log, ntl, urban, density]")
fill <- function(v) copy(f)[supp == TRUE, deaths := v]
fit <- function(rhs, d, ctl, fe = "fips + sy + uy") fepois(as.formula(paste("deaths ~", rhs, "|", fe, "+", SL[[ctl]])), d,
                                                          offset = ~log(wpop), cluster = ~st, notes = FALSE)
tid <- function(m, ...) { ct <- coeftable(m); data.table(..., term = rownames(ct), b = ct[, 1], se = ct[, 2], p = ct[, 4]) }
star <- function(b, se, p) sprintf("%.3f (%.3f)%s", b, se, fifelse(p < .01, "**", fifelse(p < .05, "*", fifelse(p < .1, ".", ""))))
# coefficient names put variables in order of first appearance (dhe:post but post:non), so match by pattern
pick <- function(m, re) { n <- grep(re, names(coef(m)), value = TRUE); stopifnot(length(n) == 1); n }
diffz <- function(m, a, b) { a <- pick(m, a); b <- pick(m, b); V <- vcov(m); d <- unname(coef(m)[a] - coef(m)[b]); s <- sqrt(V[a, a] + V[b, b] - 2 * V[a, b])
  data.table(diff = d, se = s, z = d / s, p_one_sided = pnorm(d / s, lower.tail = FALSE)) }

# ---- C1: DHE vs non-DHE interstate km ----
ctrl <- "mail_near:post + courier:post"
C1 <- list(); D1 <- list()
for (ctl in c("D", "C")) for (v in c(5, 1, 9)) {
  m <- fit(paste("dhe:post + non:post + aux:post +", ctrl), fill(v), ctl)
  C1[[length(C1) + 1]] <- tid(m, spec = "density", controls = ctl, fill = v)
  D1[[length(D1) + 1]] <- cbind(data.table(controls = ctl, fill = v), diffz(m, "^(dhe:post|post:dhe)$", "^(non:post|post:non)$"))
  m <- fit(paste("i(presence, post, ref = 'none') +", ctrl), fill(v), ctl)
  C1[[length(C1) + 1]] <- tid(m, spec = "presence", controls = ctl, fill = v)
  D1[[length(D1) + 1]] <- cbind(data.table(controls = ctl, fill = -v), diffz(m, "presence::dhe", "presence::non_only"))
}
C1 <- rbindlist(C1); D1 <- rbindlist(D1)
C1[, est := star(b, se, p)]
fwrite(C1, file.path(O, "corridor_C1.csv")); fwrite(D1, file.path(O, "corridor_C1_diff.csv"))
cat("\n== C1: post-arrival effects by interstate type (synthetic opioids) ==\n")
print(dcast(C1, spec + term ~ controls + fill, value.var = "est"))
cat("\n== C1 difference: DHE minus non-DHE (fill < 0 = presence version) ==\n"); print(D1, digits = 3)
ph <- fit("i(phase, dhe, ref = 'pre') + i(phase, non, ref = 'pre') + i(phase, aux, ref = 'pre') + i(phase, mail_near, ref = 'pre') + i(phase, courier, ref = 'pre')", fill(5), "D")
P1 <- tid(ph, spec = "phases", controls = "D", fill = 5)[, est := star(b, se, p)]
fwrite(P1, file.path(O, "corridor_C1_phases.csv"))
cat("\n== C1 phases, controls D, fill 5 ==\n"); print(P1[, .(term, est)])

# ---- C2: corridor-by-corridor ----
rhs2 <- paste(c(paste0("c_", corr, ":post"), "non:post", "aux:post", ctrl), collapse = " + ")
C2 <- rbindlist(lapply(c("D", "C"), function(ctl) tid(fit(rhs2, fill(5), ctl), controls = ctl)))[, est := star(b, se, p)]
fwrite(C2, file.path(O, "corridor_C2.csv"))
cat("\n== C2: by corridor, fill 5 ==\n"); print(dcast(C2, term ~ controls, value.var = "est"))
cat("counties with km on each corridor:", paste(corr, sapply(corr, function(c) sum(base[[paste0("km_", c)]] > 0)), collapse = ", "), "\n")

# ---- C3: which grouping carries shared year shocks? ----
g <- fill(5)
dev <- function(fe) deviance(fepois(as.formula(paste("deaths ~ 1 |", fe, "+ uy +", SL[["C"]])), g, offset = ~log(wpop), notes = FALSE))
K <- dc$K_segments[1]
D0 <- dev("fips"); Dsy <- dev("fips + sy"); Dseg <- dev("fips + segy"); Dsyseg <- dev("fips + sy + segy")
kmK <- rbindlist(lapply(1:20, function(s) {
  g[, kmy := paste(get(paste0("km", K, "_s", s)), year)]
  data.table(seed = s, D_k = dev("fips + kmy"), D_sy_k = dev("fips + sy + kmy")) }))
km49 <- rbindlist(lapply(1:20, function(s) { g[, kmy := paste(get(paste0("km49_s", s)), year)]; data.table(seed = s, D_k49 = dev("fips + kmy")) }))
C3 <- list(K = K, D0 = D0, Dsy = Dsy, Dseg = Dseg, Dsyseg = Dsyseg,
           G_seg = (Dsy - Dsyseg) / Dsy, G_km = (Dsy - kmK$D_sy_k) / Dsy,
           S_state = (D0 - Dsy) / D0, S_km49 = (D0 - km49$D_k49) / D0,
           S_seg = (D0 - Dseg) / D0, S_kmK = (D0 - kmK$D_k) / D0)
saveRDS(C3, file.path(O, "corridor_C3.rds"))
q95 <- function(x) quantile(x, .95)
cat(sprintf("\n== C3 (K = %d segments; 20 k-means seeds each) ==\n", K))
cat(sprintf("C3a  beyond state x year: segments G = %.4f | k-means K=%d: median %.4f, 95th pct %.4f, max %.4f -> %s\n",
            C3$G_seg, K, median(C3$G_km), q95(C3$G_km), max(C3$G_km), ifelse(C3$G_seg > q95(C3$G_km), "HOLDS", "FAILS")))
cat(sprintf("C3b  alone: states S = %.4f | k-means K=49: median %.4f, 95th pct %.4f, max %.4f -> %s\n",
            C3$S_state, median(C3$S_km49), q95(C3$S_km49), max(C3$S_km49), ifelse(C3$S_state > q95(C3$S_km49), "HOLDS", "FAILS")))
cat(sprintf("context alone: segments S = %.4f | k-means K=%d: median %.4f, 95th pct %.4f\n", C3$S_seg, K, median(C3$S_kmK), q95(C3$S_kmK)))

# secondary: the section 17 model with segment x year effects added
S3 <- rbindlist(lapply(c("D", "C"), function(ctl) rbind(
  tid(fit("interstate:post + mail_near:post + courier:post", fill(5), ctl), controls = ctl, fe = "section 17"),
  tid(fit("interstate:post + mail_near:post + courier:post", fill(5), ctl, fe = "fips + sy + uy + segy"), controls = ctl, fe = "+ segment x year"))))
S3[, est := star(b, se, p)]
fwrite(S3, file.path(O, "corridor_C3_secondary.csv"))
cat("\n== Secondary: section 17 model with corridor-segment x year effects ==\n"); print(dcast(S3, term ~ controls + fe, value.var = "est"))
