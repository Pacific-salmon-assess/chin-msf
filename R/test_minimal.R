library(tidyverse)
library(cmdstanr)

set.seed(456)

# MINIMAL SIMULATION - just survival and detection
n_individuals <- 500
n_occasions <- 5

# Simple true parameters
true_params <- list(
  alpha_phi = 1.0,   # ~73% survival
  alpha_p = 0.5      # ~62% detection
)

cat("True parameters:\n")
cat("alpha_phi =", true_params$alpha_phi, "-> phi =", plogis(true_params$alpha_phi), "\n")
cat("alpha_p =", true_params$alpha_p, "-> p =", plogis(true_params$alpha_p), "\n")

# Simulate simple CJS data
phi_true <- plogis(true_params$alpha_phi)
p_true <- plogis(true_params$alpha_p)

y <- matrix(0, nrow = n_individuals, ncol = n_occasions)
y[, 1] <- 1  # All detected at release

for (i in 1:n_individuals) {
  alive <- TRUE
  for (t in 2:n_occasions) {
    if (alive) {
      # Survival
      alive <- rbinom(1, 1, phi_true) == 1
      if (alive) {
        # Detection
        y[i, t] <- rbinom(1, 1, p_true)
      }
    }
  }
}

# Diagnostics
cat("\nData diagnostics:\n")
cat("Total detections:", sum(y == 1), "\n")
cat("Detections by occasion:\n")
for (t in 1:n_occasions) {
  cat("  Occasion", t, ":", sum(y[, t] == 1), "\n")
}

# Empirical survival (individuals seen at each occasion)
cat("\nIndividuals with at least one detection at each occasion:\n")
for (t in 1:n_occasions) {
  n_seen <- sum(apply(y[, 1:t, drop = FALSE], 1, function(x) any(x == 1)))
  cat("  Through occasion", t, ":", n_seen, "\n")
}

# Prepare data for Stan
stan_data <- list(
  nind = n_individuals,
  n_occasions = n_occasions,
  y = y
)

# Fit minimal model
model_file <- here::here("stan", "cjs_minimal.stan")
mod <- cmdstan_model(model_file)

fit <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  refresh = 500,
  seed = 789
)

# Check recovery
draws <- fit$draws(format = "draws_df")

cat("\n=== PARAMETER RECOVERY ===\n")
for (param in c("alpha_phi", "alpha_p", "phi", "p")) {
  if (param %in% names(draws)) {
    true_val <- if (param == "alpha_phi") true_params$alpha_phi else if (param == "alpha_p") true_params$alpha_p else if (param == "phi") phi_true else p_true
    est_mean <- mean(draws[[param]])
    ci_lower <- quantile(draws[[param]], 0.025)
    ci_upper <- quantile(draws[[param]], 0.975)
    coverage <- true_val >= ci_lower && true_val <= ci_upper
    
    cat(sprintf("%-10s True: %6.3f  Est: %6.3f  [%6.3f, %6.3f] %s\n",
                param, true_val, est_mean, ci_lower, ci_upper,
                ifelse(coverage, "✓", "✗")))
  }
}

cat("\n=== DIAGNOSTICS ===\n")
cat("Divergences:", sum(fit$diagnostic_summary()$num_divergent), "\n")

# Check if minimal model works
summary_df <- fit$summary(c("alpha_phi", "alpha_p"))
print(summary_df[, c("variable", "mean", "rhat", "ess_bulk")])
