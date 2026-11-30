# Numerical checks quoted in the paper.
# In: RISCA::dataHepatology. Out: results/{onestep,trimfill,risca}.csv

library(metasurv); library(survival)
data(dataHepatology, package = "RISCA")
N <- 400000; LAMBDA <- 0.08; ADMIN <- 24

# Peto one-step HR in one large trial per row (ratio = experimental:control)
onestep <- function(hr, ratio) {
  x <- rbinom(N, 1, ratio / (1 + ratio)); t <- rexp(N, LAMBDA * hr^x)
  y <- Surv(pmin(t, ADMIN), t <= ADMIN); l <- survdiff(y ~ x)
  c(hr = hr, ratio = ratio, cox = exp(unname(coef(coxph(y ~ x)))),
    onestep = exp((l$obs[2] - l$exp[2]) / l$var[2, 2]))
}
set.seed(1); g <- expand.grid(hr = c(0.25, 0.5, 0.75, 1.5, 2, 4), ratio = c(1 / 3, 1, 3))
write.csv(round(t(mapply(onestep, g$hr, g$ratio)), 4), "results/onestep.csv", row.names = FALSE)

# R0 trim-and-fill with tied effects: HRs rounded to one decimal, half of the sets asymmetric.
# NA = the function stopped.
k0 <- function(expr) tryCatch(expr$k0, error = function(e) NA)
tied <- function(i) {
  k <- sample(6:20, 1); se <- runif(k, 0.08, 0.4)
  y <- log(round(exp(rnorm(k, -0.2 + 1.5 * se * (i %% 2), se)), 1))
  a <- metasurv(yi = y, sei = se, measure = "HR", methodtau = "DL", hakn = FALSE)
  b <- metafor::rma(y, sei = se, method = "DL")
  do.call(rbind, lapply(c("left", "right"), function(s) data.frame(set = i, k, side = s,
    metasurv = k0(trimfill(a, side = s, estimator = "R0")),
    metafor = k0(metafor::trimfill(b, side = s, estimator = "R0")))))
}
set.seed(1)
write.csv(do.call(rbind, suppressWarnings(lapply(1:600, tied))), "results/trimfill.csv", row.names = FALSE)

# Pooling step of survcurve() against RISCA, for the studies followed to at least 6 or 12 months
risca <- function(months, model) {
  d <- dataHepatology
  d <- d[ave(d$time, d$study, FUN = max) >= months & d$time <= months, ]; d <- d[order(d$study, d$time), ]
  r <- RISCA::survival.summary(d$study, d$time, d$n.risk, d$survival, "Greenwood")
  q <- ave(d$survival, d$study, FUN = function(s) s / c(1, s[-length(s)]))
  f <- function(x) matrix(x, ncol = length(unique(d$time)), byrow = TRUE)
  a <- metasurv:::msurv_dlcurve(f(asin(sqrt((d$n.risk * q + 0.25) / (d$n.risk + 0.5)))),
    f(1 / (4 * (d$n.risk + 0.5))), model, 2 * pnorm(1.96) - 1)
  data.frame(months, model, trials = length(unique(d$study)),
    maxdiff = max(abs(as.matrix(a) - r[[paste0("summary.", model)]][, 2:4])))
}
write.csv(do.call(rbind, Map(risca, c(6, 6, 12, 12), c("random", "fixed"))), "results/risca.csv",
  row.names = FALSE)
