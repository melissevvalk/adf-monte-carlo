# ADF unit root test: size and power in small samples (Monte Carlo)
# Question: how reliable is the ADF test when T is small and rho is close to 1?
#
# Install once: install.packages(c("tseries", "ggplot2"))

library(tseries)
library(ggplot2)

set.seed(2026)  # reproducibility

# 1) Data generating process: y_t = rho * y_{t-1} + e_t, e_t ~ N(0, 1)
#    rho = 1 -> unit root (used for SIZE)
#    rho < 1 -> stationary (used for POWER)
sim_ar1 <- function(T, rho, burn = 50) {
  e <- rnorm(T + burn)
  y <- numeric(T + burn)
  for (t in 2:(T + burn)) y[t] <- rho * y[t - 1] + e[t]
  y[(burn + 1):(T + burn)]
}

# 2) One experiment cell: share of replications where H0 (unit root) is rejected at 5%
#    Note: tseries::adf.test() includes a constant and a linear trend.
run_cell <- function(T, rho, reps) {
  rej <- replicate(reps, {
    y <- sim_ar1(T, rho)
    suppressWarnings(adf.test(y)$p.value) < 0.05
  })
  mean(rej)
}

# 3) Design grid
sample_sizes <- c(25, 50, 100, 250)
rhos         <- c(1, 0.99, 0.95, 0.90)
reps         <- 5000   # use 500 while testing, 5000 for the final run

grid <- expand.grid(T = sample_sizes, rho = rhos)
grid$reject <- mapply(run_cell, grid$T, grid$rho, MoreArgs = list(reps = reps))

# Monte Carlo standard error of each rejection rate
grid$mc_se <- sqrt(grid$reject * (1 - grid$reject) / reps)

print(grid)
write.csv(grid, "adf_mc_results.csv", row.names = FALSE)

# 4) Plot: rejection rate by sample size, one line per rho
grid$rho_f <- factor(grid$rho)

p <- ggplot(grid, aes(x = T, y = reject, colour = rho_f)) +
  geom_line() +
  geom_point() +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  scale_x_log10(breaks = sample_sizes) +
  labs(
    title = "ADF test: rejection rate of the unit root null",
    subtitle = "rho = 1: size (should be about 0.05). rho < 1: power.",
    x = "Sample size T (log scale)",
    y = "Rejection rate at 5%",
    colour = "rho"
  ) +
  theme_minimal()

ggsave("adf_mc_plot.png", p, width = 7, height = 4.5, dpi = 150)

# 5) Extensions (day 2)
# - MA(1) errors: e_t = u_t + theta * u_{t-1}, try theta = -0.5 (size distortions)
# - Lag selection: compare fixed k with AIC-selected k (urca::ur.df(..., selectlags = "AIC"))
# - Constant-only model: urca::ur.df(y, type = "drift")
