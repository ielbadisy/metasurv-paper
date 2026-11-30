# The same mis-assembled effects given to metafor, meta and metasurv.
# In: data.R. Out: results/robustness.csv (pooled estimate, or the message of the stop).
# Population, adjustment, shared-control and direction labels are assigned to the Riley OS effects.

library(metasurv); source("data.R")
os <- riley[riley$outcome == "OS", ]; n <- nrow(os); half <- rep(1:2, length.out = n); rev5 <- seq_len(n) <= 5
mix <- function(a, b) data.frame(yi = c(a$estimate[1:2], b$estimate[3:5]), sei = c(a$se[1:2], b$se[3:5]))
r <- mix(ipd("rmstdiff", tau = 12), ipd("rmstdiff", tau = 24))
s <- mix(ipd("survdiff", t = 12), ipd("survdiff", t = 24)); H <- rep(c(12, 24), c(2, 3))
sh <- data.frame(yi = c(os$yi[1:10], os$yi[1] + 0.2), sei = os$sei[c(1:10, 1)])
dr <- transform(os, yi = ifelse(rev5, -yi, yi))
hr <- function(x, ...) metahr(log_hr = x$yi, se = x$sei, ...)

case <- function(error, x, expr, f = exp) {
  m <- tryCatch(expr, error = conditionMessage)
  data.frame(error, k = nrow(x), metafor = f(c(metafor::rma(x$yi, sei = x$sei)$beta)),
    meta = f(meta::metagen(x$yi, x$sei)$TE.random), metasurv = if (is.list(m)) f(m$random$estimate) else m)
}
write.csv(rbind(
  case("OS and DFS", riley, hr(riley, outcome = riley$outcome, study = paste(riley$study, riley$outcome))),
  case("OS and DFS under one label", riley, hr(riley, outcome = "OS", study_id = riley$study)),
  case("two arms sharing one control", sh, hr(sh, outcome = "OS", shared_control_id = c("c1", rep(NA, 9), "c1"))),
  case("ITT and per-protocol", os, hr(os, outcome = "OS", population = c("ITT", "per-protocol")[half])),
  case("adjusted and unadjusted", os, hr(os, outcome = "OS", adjusted = half == 1)),
  case("RMST at 12 and 24 months", r,
    metarmstdiff(estimate = r$yi, se = r$sei, tau = H, time_unit = "months"), identity),
  case("survival at 12 and 24 months", s,
    metasurvdiff(estimate = s$yi, se = s$sei, time = H, time_unit = "months"), identity),
  case("five reversed HRs", dr, hr(dr, outcome = "OS",
    direction = ifelse(rev5, "comparator_vs_experimental", "experimental_vs_comparator")))),
  "results/robustness.csv", row.names = FALSE)
