# Annotated session of the paper. In: none. Out: console. Run: Rscript 06_session.R

library(metasurv)
# 1. Extraction table: each trial as reported ("-": not reported)
trials <- read.table(header = TRUE, na.strings = "-", text = "
  study    hr  lower  upper    oe     v     p  events  sign  stage
  A      0.72   0.55   0.94     -     -     -       -     -  early
  B      0.80   0.62   1.03     -     -     -       -     -  late
  C         -      -      -  -6.1  38.2     -       -     -  early
  D         -      -      -  -9.4  45.0     -       -     -  late
  E         -      -      -     -     -  0.03     212    -1  early")
# 2. One call builds, checks and pools the effects
fit <- with(trials, metahr(hr = hr, lower = lower, upper = upper, oe = oe, v = v,
  p_value = p, events = events, logrank_sign = sign, study = study,
  outcome = "overall survival", population = "intention-to-treat", adjusted = FALSE))
format(fit$data[, c("study", "yi", "sei", "extraction_method")], digits = 3)
summary(fit)
# 3. The fit is the input to every method and plot
forest(fit)
stage <- subgroup(fit, group = trials$stage)
# 4. Same interface for the other measures, here the RMST difference at 24 months
rmst <- metarmstdiff(estimate = c(0.9, 1.4, 0.6, 1.1, 1.3), se = c(0.4, 0.5, 0.4, 0.6, 0.5),
  tau = 24, time_unit = "months", study = trials$study, outcome = "overall survival",
  population = "intention-to-treat", adjusted = FALSE)
