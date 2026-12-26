# Summarises the Bayesian multilevel model (26_brms_mlm.R):
# state-specific slopes on interstate x post (ip) and mail-facility closeness x post
# (mp), and how they line up with simple state traits (descriptive only).
# Usage: Rscript 37_brms_summary.R OUT_DIR
suppressMessages(library(data.table))
O <- commandArgs(TRUE)[1]
sl <- fread(file.path(O, "brms", "brms_state_slopes.csv"))
ab <- data.table(st = c(1,4,5,6,8,9,10,11,12,13,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,44,45,46,47,48,49,50,51,53,54,55,56),
                 ab = c("AL","AZ","AR","CA","CO","CT","DE","DC","FL","GA","ID","IL","IN","IA","KS","KY","LA","ME","MD","MA","MI","MN","MS","MO","MT","NE","NV","NH","NJ","NM","NY","NC","ND","OH","OK","OR","PA","RI","SC","SD","TN","TX","UT","VT","VA","WA","WV","WI","WY"))
b <- fread(file.path(O, "county_base.csv"))
stt <- b[, .(east_west_km = mean(cx) / 1000, urban_pop = weighted.mean(urbrur %in% c("lg_metro", "sm_metro"), w = nhw_n), counties = .N), by = st]
arr <- fread(file.path(O, "arrival_dqs.csv"))[, .(st, arrival = arr_share1)]
mf <- fread(file.path(O, "mail_facilities.csv"))[, .(fips, tt_mail6)][, st := fips %/% 1000][, .(min_hrs_to_mail = min(tt_mail6) / 60, sd_mail = sd(tt_mail6) / 60), by = st]
d <- Reduce(function(x, y) merge(x, y, by = "st"), list(sl, ab, stt, arr, mf))
setorder(d, -ip)
cat("Interstate x post, state slopes (fixed mean 0.087, state SD 0.112): top 6 / bottom 6\n")
print(rbind(head(d, 6), tail(d, 6))[, .(ab, ip = round(ip, 3), mp = round(mp, 3), arrival, counties)])
setorder(d, -mp)
cat("\nMail-facility x post, state slopes (fixed mean 0.444, state SD 0.459): top 6 / bottom 6\n")
print(rbind(head(d, 6), tail(d, 6))[, .(ab, mp = round(mp, 3), ip = round(ip, 3), arrival, min_hrs_to_mail = round(min_hrs_to_mail, 1), sd_mail = round(sd_mail, 2))])
cat("\nShare of states with a positive slope: interstate", round(mean(d$ip > 0), 2), "| mail facility", round(mean(d$mp > 0), 2), "\n")
cat("\nCorrelations of state slopes with state traits (49 states, descriptive):\n")
print(round(cor(d[, .(ip, mp, east_west_km, arrival, urban_pop, min_hrs_to_mail, sd_mail, counties)])[1:2, -(1:2)], 2))
fwrite(d, file.path(O, "brms_state_slopes_annotated.csv"))
