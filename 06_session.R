# Annotated session of the paper; the last call stops. Run: Rscript 06_session.R

library(metasurv)
fit <- metahr(hr = c(0.72, NA, NA, 0.80), lower = c(0.55, NA, NA, 0.62),
  upper = c(0.94, NA, NA, 1.03), oe = c(NA, -6.1, NA, NA), v = c(NA, 38.2, NA, NA),
  p_value = c(NA, NA, 0.03, NA), events = c(NA, NA, 212, NA),
  logrank_sign = c(NA, NA, -1, NA), study = c("A", "B", "C", "D"),
  outcome = "overall survival", population = "intention-to-treat", adjusted = FALSE)
format(fit$data[, c("study", "yi", "sei", "extraction_method")], digits = 3)
summary(fit)
metarmstdiff(estimate = c(0.9, 1.4), se = c(0.4, 0.5), tau = c(12, 24),
  time_unit = "months", outcome = "overall survival")
