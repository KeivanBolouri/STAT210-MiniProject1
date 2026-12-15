# STAT 210 - Mini-Project 1
# OLS vs. WLS with unequal group sizes
# Keivan Bolouri
#
# This script matches Appendix A of the report.
# A.2 and A.5 generate simplified versions of the displayed figures;
# the simulation data, empirical variances and quantiles are unchanged.

# ============================================================
# A.1 Simulation setup and data generation
# Main report: Section 1.1, Simulating 10,000 datasets
# Purpose: generate 10,000 independent datasets under the
# Lecture 18 design. The seed is set once, outside the loop.
# ============================================================
# The lecture function resets the seed on every call.
# Set the seed once before the loop to generate fresh datasets.
set.seed(123)
B <- 10000
n <- 20
mu <- 50
sigma <- 10
sizes <- 5:20

m <- matrix(0L, nrow = B, ncol = n)
y <- matrix(0, nrow = B, ncol = n)

for (b in seq_len(B)) {
  m[b, ] <- sample(sizes, n, replace = TRUE)
  y[b, ] <- rnorm(n, mean = mu, sd = sigma / sqrt(m[b, ]))
}

# ============================================================
# A.2 Figure 1: group means and variance by group size
# Main report: Section 1.1, Interpreting Figure 1
# Purpose: show heteroscedasticity and compare observed
# variance with the theoretical curve 100 / m_i.
# ============================================================
by_size <- split(as.vector(y), factor(as.vector(m), levels = sizes))
observed <- vapply(by_size, var, numeric(1))

op <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
boxplot(by_size, outline = FALSE, col = "lightblue",
        main = "A. Group means",
        xlab = "Group size", ylab = "Group mean")
abline(h = mu, col = "chocolate", lty = 2)

curve(sigma^2 / x, from = 5, to = 20, ylim = c(0, 23),
      col = "chocolate", lwd = 2,
      xlab = "Group size", ylab = "Variance",
      main = "B. Variance by group size")
points(sizes, observed, pch = 16, col = "darkcyan")
par(op)

# ============================================================
# A.3 OLS/WLS estimates and CSV export
# Main report: Section 1.2, OLS and WLS estimates
# Purpose: fit both intercept-only models, save all 10,000
# estimate pairs, and check the first dataset numerically.
# ============================================================
est <- matrix(NA_real_, nrow = B, ncol = 2)
colnames(est) <- c("OLS", "WLS")

for (b in seq_len(B)) {
  yb <- y[b, ]
  mb <- m[b, ]
  est[b, "OLS"] <- coef(lm(yb ~ 1))[1]
  est[b, "WLS"] <- coef(lm(yb ~ 1, weights = mb))[1]
}

runs <- data.frame(Simulation = seq_len(B), est)
write.csv(runs, "STAT210_MiniProject1_Estimates.csv", row.names = FALSE)
print(head(runs), digits = 8, row.names = FALSE)

m1 <- m[1, ]
y1 <- y[1, ]
print(c(M = sum(m1),
        sum_inv = sum(1 / m1),
        sum_y = sum(y1),
        sum_my = sum(m1 * y1)))

# ============================================================
# A.4 Empirical variance, MSE, and efficiency gain
# Main report: Sections 1.3-1.5, simulation summaries
# Purpose: compute means, variances, MSEs, percent reductions,
# and how often WLS is closer to the true mean.
# ============================================================
avg <- colMeans(est)
v <- apply(est, 2, var)
mse <- colMeans((est - mu)^2)

results <- data.frame(Mean = avg, Variance = v, MSE = mse)
print(round(results, 6))

gain <- function(x) 100 * (1 - x[2] / x[1])
print(round(c(Variance = gain(v), MSE = gain(mse)), 2))
print(sum(abs(est[, "WLS"] - mu) < abs(est[, "OLS"] - mu)))

# ============================================================
# A.5 Figure 2: middle 95% of the estimates
# Main report: Section 1.5, precision comparison
# Purpose: calculate the 2.5th and 97.5th percentiles and plot
# the middle 95% interval for each estimator.
# ============================================================
q <- apply(est, 2, quantile, probs = c(0.025, 0.975))
print(round(q, 3))

plot(NA, xlim = c(48.5, 51.5), ylim = c(0.5, 2.5),
     yaxt = "n", ylab = "", xlab = "Estimated mean")
axis(2, at = c(2, 1), labels = c("OLS", "WLS"), las = 1)
segments(q[1, "OLS"], 2, q[2, "OLS"], 2, lwd = 3)
segments(q[1, "WLS"], 1, q[2, "WLS"], 1, lwd = 3)
abline(v = mu, lty = 2)

# ============================================================
# A.6 Exact theoretical variances and Monte Carlo check
# Main report: Section 4, theoretical and simulation results
# Purpose: compute the exact theoretical variances and the
# theoretical percent reduction, then quantify Monte Carlo
# uncertainty in the simulated percent reduction.
# ============================================================
k <- 5:20
V_OLS <- sigma^2 / n * mean(1 / k)

p <- 1
for (j in seq_len(n)) {
  old <- p
  p <- numeric(length(old) + 15)
  for (h in 0:15) {
    idx <- seq_along(old) + h
    p[idx] <- p[idx] + old / 16
  }
}

V_WLS <- sigma^2 * sum(p / ((5 * n):(20 * n)))
print(round(c(OLS = V_OLS,
              WLS = V_WLS,
              Reduction = 100 * (1 - V_WLS / V_OLS)), 6))

set.seed(20261214)
B_boot <- 4000
boot_reduction <- numeric(B_boot)

for (b in seq_len(B_boot)) {
  id <- sample(seq_len(B), B, replace = TRUE)
  boot_reduction[b] <- 100 *
    (1 - var(est[id, "WLS"]) / var(est[id, "OLS"]))
}

mc_se_reduction <- sd(boot_reduction)
cat("Bootstrap Monte Carlo SE of percent reduction:",
    round(mc_se_reduction, 2), "percentage points\n")
