# Simulation study (96 scenarios, 1000 meta-analyses each; about 30 min on 14 cores).
# In: none. Out: results/sim_full.csv, results/sim_checks.csv

library(metasurv); library(survival)
REPS <- 1000; CORES <- max(1, parallel::detectCores() - 2); SEED <- 20261129
LAMBDA <- 0.08; DELAY <- 4; DROP <- 0.02; ADMIN <- 24; TAU <- 18; TIME <- 12
CI <- c("Wald", "HK", "mHK"); TAUM <- c("REML", "PM", "DL")
GRID <- expand.grid(k = c(3, 5, 10, 20), n = c(100, 300), mu = c(0, log(0.75)), tau = c(0, 0.1, 0.3),
                    scenario = c("PH", "delayed"), stringsAsFactors = FALSE)
METHODS <- rbind(expand.grid(measure = "hr", methodtau = TAUM, ci = CI, stringsAsFactors = FALSE),
  expand.grid(measure = c("hr_ci", "hr_oev", "hr_p", "rmstdiff", "rmstratio", "survdiff", "survratio"),
              methodtau = "REML", ci = CI, stringsAsFactors = FALSE))

# True study values: survival contrasts and the large-sample Cox coefficient
S0 <- function(t) exp(-LAMBDA * t)
S1 <- function(t, th, sc) if (sc == "PH") exp(-LAMBDA * exp(th) * t) else
  exp(-LAMBDA * pmin(t, DELAY) - LAMBDA * exp(th) * pmax(t - DELAY, 0))
cox <- function(th, sc) {
  if (sc == "PH") return(th)
  score <- function(b) {
    f <- function(t) {
      y0 <- S0(t) * exp(-DROP * t); y1 <- S1(t, th, sc) * exp(-DROP * t)
      h1 <- LAMBDA * ifelse(t < DELAY, 1, exp(th))
      y1 * h1 - exp(b) * y1 / (y0 + exp(b) * y1) * (y0 * LAMBDA + y1 * h1)
    }
    integrate(f, 0, DELAY, rel.tol = 1e-10)$value + integrate(f, DELAY, ADMIN, rel.tol = 1e-10)$value
  }
  uniroot(score, c(-5, 5), tol = 1e-12)$root
}
truth <- function(th, sc) {
  r1 <- integrate(S1, 0, TAU, th = th, sc = sc, rel.tol = 1e-10)$value
  r0 <- integrate(S0, 0, TAU, rel.tol = 1e-10)$value
  s1 <- S1(TIME, th, sc); s0 <- S0(TIME)
  c(hr = cox(th, sc), rmstdiff = r1 - r0, rmstratio = log(r1 / r0), survdiff = s1 - s0,
    survratio = log(s1 / s0))
}
truths <- function(g, m = 400)
  t(vapply(g$mu + g$tau * qnorm((1:m - 0.5) / m), truth, numeric(5), sc = g$scenario))

# One trial and its reported summaries; the Greenwood SE (NaN in survival) is 0 when S(TIME) = 0
trial <- function(th, n, sc) {
  x <- rep(0:1, each = n / 2); e <- rexp(n); h1 <- LAMBDA * exp(th)
  t1 <- if (sc == "PH") e / h1 else ifelse(e <= LAMBDA * DELAY, e / LAMBDA, DELAY + (e - LAMBDA * DELAY) / h1)
  t <- ifelse(x == 1, t1, e / LAMBDA); cens <- pmin(rexp(n, DROP), ADMIN)
  y <- Surv(pmin(t, cens), t <= cens)
  f <- coxph(y ~ x); lr <- survdiff(y ~ x); km <- survfit(y ~ x)
  r <- summary(km, rmean = TAU)$table; s <- summary(km, times = TIME, extend = TRUE)
  b <- unname(coef(f)); se <- sqrt(vcov(f)[1]); oe <- lr$obs[2] - lr$exp[2]
  p <- 1 - pchisq(lr$chisq, 1); sse <- ifelse(is.nan(s$std.err), 0, s$std.err)
  c(yi = b, sei = se, hr = round(exp(b), 2), lo = round(exp(b - 1.96 * se), 2),
    hi = round(exp(b + 1.96 * se), 2),
    oe = oe, v = lr$var[2, 2], p = max(round(p, 3), 0.001), sign = sign(oe), events = sum(y[, 2]),
    r0 = r[1, "rmean"], r1 = r[2, "rmean"], r0se = r[1, "se(rmean)"], r1se = r[2, "se(rmean)"],
    s0 = s$surv[1], s1 = s$surv[2], s0se = sse[1], s1se = sse[2], small = p < 0.001)
}
routes <- function(m) {
  arms <- function(f, a, m, ...) f(
    experimental_estimate = m[[paste0(a, 1)]], comparator_estimate = m[[paste0(a, 0)]],
    experimental_se = m[[paste0(a, "1se")]], comparator_se = m[[paste0(a, "0se")]], ...)
  list(hr = m[c("yi", "sei")], hr_ci = eshr(hr = m$hr, lower = m$lo, upper = m$hi),
    hr_oev = eshr(oe = m$oe, v = m$v),
    hr_p = eshr(p_value = m$p, events = m$events, allocation_ratio = 1, logrank_sign = m$sign),
    rmstdiff = arms(esrmstdiff, "r", m, tau = TAU), rmstratio = arms(esrmstratio, "r", m, tau = TAU),
    survdiff = arms(essurvdiff, "s", m, time = TIME),
    survratio = arms(essurvratio, "s", m[m$s0 > 0 & m$s1 > 0, ], time = TIME))
}
fit <- function(r, methodtau, ci) {
  if (nrow(r) < 2) return(c(rep(NA, 6), nrow(r)))
  f <- suppressWarnings(metasurv(yi = r$yi, sei = r$sei, measure = "sim", model = "random",
    methodtau = methodtau,
    hakn = ci != "Wald", adhochakn = ci == "mHK", prediction = "always"))$random
  c(f$estimate, f$ci, f$tau2, if (is.null(f$prediction)) c(NA, NA) else f$prediction$interval, nrow(r))
}

run <- function(i) {
  g <- GRID[i, ]; set.seed(SEED + i); tg <- truths(g); small <- 0
  res <- do.call(rbind, lapply(seq_len(REPS), function(j) {
    m <- as.data.frame(t(vapply(rnorm(g$k, g$mu, g$tau), trial, numeric(19), n = g$n, sc = g$scenario)))
    small <<- small + mean(m$small) / REPS; r <- routes(m)
    x <- t(mapply(function(a, b, d) fit(r[[a]], b, d), METHODS$measure, METHODS$methodtau, METHODS$ci))
    data.frame(METHODS, setNames(as.data.frame(x), c("est", "lo", "hi", "tau2", "plo", "phi", "kused")))
  }))
  perf <- function(x) {
    v <- tg[, sub("_.*", "", x$measure[1])]; tt <- mean(v)
    x <- x[is.finite(x$est) & is.finite(x$lo), ]; cov <- mean(x$lo <= tt & tt <= x$hi)
    data.frame(g, x[1, c("measure", "methodtau", "ci")], target = tt, nsim = nrow(x), bias = mean(x$est) - tt,
      empse = sd(x$est), rmse = sqrt(mean((x$est - tt)^2)), coverage = cov,
      mcse_cov = sqrt(cov * (1 - cov) / nrow(x)),
      reject = mean(x$lo > 0 | x$hi < 0), ciwidth = mean(x$hi - x$lo), tau2 = mean(x$tau2),
      picov = mean(mapply(function(l, u) mean(v >= l & v <= u), x$plo, x$phi), na.rm = TRUE),
      kused = mean(x$kused), nfail = REPS - nrow(x))
  }
  list(perf = do.call(rbind, lapply(split(res, res[names(METHODS)], drop = TRUE), perf)),
    checks = data.frame(g, p_below_0.001 = small,
      grid_error = max(abs(colMeans(tg) - colMeans(truths(g, 4000))))))
}

out <- parallel::mclapply(seq_len(nrow(GRID)), run, mc.cores = CORES, mc.preschedule = FALSE)
write.csv(do.call(rbind, lapply(out, `[[`, "perf")), "results/sim_full.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(out, `[[`, "checks")), "results/sim_checks.csv", row.names = FALSE)
