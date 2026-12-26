# State-year fentanyl exposure from NFLIS law-enforcement drug reports, 2011-2017,
# following Zoorob (2019): item-level FOIA data for the states that report items,
# aggregated state-level FOIA data for the rest, and NFLIS's published 2017 counts.
#   fent_reports: reports containing fentanyl or an analogue
#   fent_share:   share of all reports containing fentanyl (2011-16 only; Cano et al. 2023)
#   fent_pc:      fentanyl reports per 100,000 residents (2011-17)
# Usage: Rscript 07_nflis_state_year.R NFLIS_DIR OUT_CSV
library(data.table)
a <- commandArgs(TRUE); dir <- a[1]; out <- a[2]

e <- new.env(); load(file.path(dir, "itemlevel.Rdata"), e)
it <- as.data.table(e$itemlevel); rm(e)
dcols <- paste0("drug", 1:8)
it[, fent := Reduce(`|`, lapply(.SD, function(x) grepl("fentanyl", x, ignore.case = TRUE, useBytes = TRUE))), .SDcols = dcols]
it[, year := as.integer(substr(submitdate, 7, 10))]
a1 <- it[, .(fent_reports = sum(fent), all_reports = .N), by = .(state, year)]
rm(it)

st <- fread(file.path(dir, "FOIA_StateLevelData_20112016.txt"))
scols <- paste0("Subst", 1:8)
st[, fent := Reduce(`|`, lapply(.SD, function(x) grepl("fentanyl", x, ignore.case = TRUE, useBytes = TRUE))), .SDcols = scols]
a2 <- st[, .(fent_reports = sum(fent * CountOfReportedResult), all_reports = sum(CountOfReportedResult)),
         by = .(state = State, year = as.integer(CaseReceived_Year))]
a2 <- a2[!state %in% a1$state]          # item-level wins where both exist

d17 <- fread(file.path(dir, "fent2017nflis.csv"))
ab <- setNames(c(state.abb, "DC"), c(state.name, "District of Columbia"))
a3 <- d17[, .(state = ab[trimws(State)], year = 2017L, fent_reports = allfent, all_reports = NA_real_)]

x <- rbind(a1, a2, a3)[!is.na(state) & state != "PR"]
x[, fent_share := fent_reports / all_reports]
fips <- setNames(c(state.abb, "DC"), NULL)
x[, st := match(state, c("AL","AK","AZ","AR","CA","CO","CT","DE","DC","FL","GA","HI","ID","IL","IN","IA","KS","KY",
                          "LA","ME","MD","MA","MI","MN","MS","MO","MT","NE","NV","NH","NJ","NM","NY","NC","ND","OH",
                          "OK","OR","PA","RI","SC","SD","TN","TX","UT","VT","VA","WA","WV","WI","WY"))]
x[, st := c(1,2,4,5,6,8,9,10,11,12,13,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,
            40,41,42,44,45,46,47,48,49,50,51,53,54,55,56)[st]]
setorder(x, state, year)
print(x[, .N, by = year])
print(dcast(x, state ~ year, value.var = "fent_reports")[order(-`2016`)][1:12])
fwrite(x, out)
