# Simulation tables, quoted summaries and coverage figure.
# In: results/sim_full.csv. Out: results/sim_*.csv (summaries), figures/coverage.pdf

s <- read.csv("results/sim_full.csv")
re <- s[s$methodtau == "REML", ]; d <- re[re$ci == "mHK", ]
COL <- c(REML = "black", PM = "#1f77b4", DL = "#d62728"); OFF <- c(REML = -0.2, PM = 0, DL = 0.2)
wr <- function(x, f) write.csv(x, file.path("results", f), row.names = FALSE)

wr(aggregate(coverage ~ measure + ci + k, re, mean), "sim_coverage.csv")
wr(aggregate(cbind(coverage, picov) ~ measure + ci + k + tau, re, mean), "sim_by_tau.csv")
wr(do.call(data.frame, aggregate(coverage ~ measure + ci + scenario, re, range)), "sim_ranges.csv")
wr(d[d$coverage < 0.95, ], "sim_below_nominal.csv")
wr(transform(d[d$measure == "survratio", c(names(d)[1:5], "kused")], excluded = 1 - kused / k),
  "sim_excluded.csv")
wr(do.call(rbind, lapply(split(d, d$measure), function(x) {
  ph <- x$scenario == "PH"; h <- x$tau > 0; t3 <- ph & x$tau == 0.3
  data.frame(measure = x$measure[1], bias = mean(abs(x$bias)), bias_ph = mean(abs(x$bias[ph])),
    bias_delayed = mean(abs(x$bias[!ph])), bias_ph_effect = mean(x$bias[ph & x$mu != 0]),
    coverage_ph = mean(x$coverage[ph]), coverage_delayed = mean(x$coverage[!ph]),
    coverage_min = min(x$coverage),
    tau2_ratio = mean(x$tau2[t3]) / mean(d$tau2[d$measure == "hr" & d$scenario == "PH" & d$tau == 0.3]),
    pi_ph = mean(x$picov[ph & h]), pi_delayed = mean(x$picov[!ph & h]))
})), "sim_routes.csv")

hr <- s[s$measure == "hr", ]; k <- sort(unique(hr$k))
pdf("figures/coverage.pdf", width = 9, height = 3.6)
par(mfrow = c(1, 3), mar = c(4, 4, 2, 1), las = 1, cex = 0.8)
for (ci in c("Wald", "HK", "mHK")) {
  x <- hr[hr$ci == ci, ]
  plot(match(x$k, k) + OFF[x$methodtau], x$coverage, type = "n", xlim = c(0.5, length(k) + 0.5),
       ylim = c(min(0.8, hr$coverage), 1), xaxt = "n", xlab = "Number of studies", ylab = "Coverage",
       main = ci)
  axis(1, seq_along(k), k)
  polygon(c(0, 9, 9, 0), rep(0.95 + c(-1, 1) * 1.96 * sqrt(0.95 * 0.05 / 1000), each = 2), col = "grey90",
          border = NA)
  abline(h = 0.95, lty = 2)
  points(match(x$k, k) + OFF[x$methodtau], x$coverage, pch = 16, cex = 0.5, col = COL[x$methodtau])
  if (ci == "Wald") legend("bottomright", names(COL), col = COL, pch = 16, bty = "n")
}
dev.off()
