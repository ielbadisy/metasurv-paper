# Three applications.
# In: data.R. Out: results/app_*.csv, figures/{pignon_subgroup,riley_funnel,aortic_*}.pdf

library(metasurv); source("data.R")
row <- function(analysis, x, f = identity, k0 = NA) data.frame(analysis, estimate = f(x$estimate),
  lower = f(x$ci[1]), upper = f(x$ci[2]), tau2 = if (is.null(x$tau2)) NA else x$tau2, k0)
wr <- function(x, f) write.csv(x, file.path("results", f), row.names = FALSE)
fig <- function(f, w, h, expr) { pdf(file.path("figures", f), w, h); expr; dev.off() }

# Head and neck cancer: ids 26.x and 92.x are three-arm trials
pig <- function(d = pignon, ...) metahr(oe = d$OmE, v = d$V, study = d$trial, study_id = floor(d$id),
  model = "both", outcome = "overall survival", population = "intention-to-treat", adjusted = FALSE, ...)
p <- pig(allow_dependent = TRUE); p1 <- pig(pignon[!pignon$id %in% c(26.2, 92.2), ])
timing <- c("adjuvant", "neoadjuvant", "concomitant")[pignon$grp]
sg <- lapply(c(fixed = "fixed", random = "random"), function(m) subgroup(p, group = timing, model = m))
wr(do.call(rbind, Map(function(s, m) data.frame(model = m, s$groups), sg, names(sg))), "app_pignon_groups.csv")
wr(do.call(rbind, Map(function(s, m) data.frame(model = m, s$test[c("Q", "df", "p")]), sg, names(sg))),
   "app_pignon_tests.csv")

# Neuroblastoma: published settings (DL, Wald, L0), then the defaults
ril <- function(o, ...) with(riley[riley$outcome == o, ],
  metahr(log_hr = yi, se = sei, outcome = o, study_id = study, study = study, ...))
OUT <- c("OS", "DFS")
dl <- lapply(setNames(OUT, OUT), ril, methodtau = "DL", hakn = FALSE)
tf <- lapply(dl, trimfill, estimator = "L0")

# Aortic valve replacement: published univariate settings (DL, Wald), then the defaults
rmst <- function(x, ...) metarmstdiff(estimate = x$estimate, se = x$se, study = x$study, tau = x$tau[1],
  time_unit = "months", outcome = "all-cause death", ...)
two <- aortic[aortic$study %in% c("PARTNER", "CoreValve"), ]
a36 <- rmst(ipd("rmstdiff", tau = 36, data = two), methodtau = "DL", hakn = FALSE)
a24 <- rmst(ipd("rmstdiff", tau = 24), methodtau = "DL", hakn = FALSE)
m24 <- rmst(ipd("rmstdiff", tau = 24), experimental = "TAVR", comparator = "SAVR")
curve <- lapply(c(rmst = "rmstdiff", surv = "survdiff"), function(m) metacurve(aortic, m, experimental = 1,
  time = "Time", status = "Event", arm = "Arm", time_unit = "months", outcome = "all-cause death"))
arms <- survcurve(aortic, 1, c(6, 12, 18, 24), time = "Time", status = "Event", arm = "Arm", time_unit = "months")
wr(as.data.frame(curve$rmst), "app_aortic_rmst_curve.csv")
wr(as.data.frame(curve$surv), "app_aortic_surv_curve.csv")
wr(as.data.frame(arms), "app_aortic_arms.csv")

# Univariate metaRMST analysis: survRM2 in each trial, then meta::metagen
ref <- function(tau) {
  x <- vapply(split(aortic, aortic$study), function(d)
    survRM2::rmst2(d$Time, d$Event, d$Arm, tau = tau)$unadjusted.result[1, 1:2], numeric(2))
  m <- meta::metagen(x[1, ], (x[1, ] - x[2, ]) / qnorm(0.975), method.tau = "DL")
  f <- rmst(ipd("rmstdiff", tau = tau), methodtau = "DL", hakn = FALSE)$random
  data.frame(tau, maxdiff = max(abs(c(f$estimate, f$ci, f$tau2) -
    c(m$TE.random, m$lower.random, m$upper.random, m$tau2))))
}
wr(rbind(ref(12), ref(24)), "app_aortic_reference.csv")

wr(rbind(row("pignon fixed", p$fixed, exp), row("pignon fixed, one comparison per trial", p1$fixed, exp),
  row("pignon random", p$random, exp),
  do.call(rbind, lapply(OUT, function(o) rbind(row(paste("riley DL", o), dl[[o]]$random),
    row(paste("riley trim-and-fill", o), tf[[o]]$fit$random, k0 = tf[[o]]$k0),
    row(paste("riley default", o), ril(o)$random, exp)))),
  row("aortic DL, 36 months, two trials", a36$random), row("aortic DL, 24 months", a24$random),
  row("aortic default, 24 months", m24$random)), "app_estimates.csv")
wr(data.frame(quantity = c("pignon I2", "aortic common horizon"),
  value = c(p$heterogeneity$I2, commontau(aortic, time = "Time", arm = "Arm", study = "study"))), "app_other.csv")
both <- function(...) msg(metahr(log_hr = riley$yi, se = riley$sei, study = paste(riley$study, riley$outcome), ...))
wr(data.frame(case = c("pignon shared control", "riley OS and DFS", "riley one label", "aortic 36 months"),
  message = c(msg(pig()), both(outcome = riley$outcome), both(outcome = "OS or DFS", study_id = riley$study),
    msg(ipd("rmstdiff", tau = 36)))), "app_stops.csv")

fig("pignon_subgroup.pdf", 8, 10.5, forest(sg$fixed))
fig("riley_funnel.pdf", 6, 4.6, funnel(tf$OS, contours = c(0.9, 0.95, 0.99)))
fig("aortic_forest.pdf", 8, 3, forest(m24))
fig("aortic_curve.pdf", 8, 3.2, {
  par(mfrow = c(1, 2), mar = c(4, 4.5, 1, 1)); plot(curve$rmst); plot(curve$surv)
})
fig("aortic_arms.pdf", 7, 4.8, plot(arms, labels = c("SAVR", "TAVR"), col = c("#C4501B", "#2B5C8A"),
  ylim = c(0.6, 1)))
