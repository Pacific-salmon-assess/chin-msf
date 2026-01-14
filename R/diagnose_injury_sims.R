# DIAGNOSTIC CODE FOR INJURY EFFECT ISSUE

fit <- readRDS(here::here("data", "model_fits", "cjs_simulation_fit.rds"))

draws <- fit$draws(format = "draws_df")


# After fitting model and extracting draws
n_samples <- nrow(draws)
n_injury_levels <- 4

# Reconstruct delta_inj from posterior
delta_inj_samples <- matrix(0, nrow = n_samples, ncol = n_injury_levels)
delta_inj_samples[, 1] <- 0
delta_inj_samples[, 2] <- draws$`delta[1]`
delta_inj_samples[, 3] <- draws$`delta[2]`
delta_inj_samples[, 4] <- draws$`delta[3]`

# Calculate cumulative effects
beta_injury <- draws$beta_injury_phi
cumulative_effects <- matrix(0, nrow = n_samples, ncol = n_injury_levels)

for(inj in 1:n_injury_levels) {
  cumulative_effects[, inj] <- beta_injury * rowSums(delta_inj_samples[, 1:inj, drop = FALSE])
}

# TRUE VALUES (from your simulation)
true_delta_inj <- true_params$delta_inj

cat("\n=== DELTA COMPARISON ===\n")
cat("True delta (from simulation):\n")
true_delta <- diff(true_params$delta_inj)  # [0.06, 0.47, 0.47]
cat("True delta (increments from simulation):\n")
for(i in 1:(n_injury_levels - 1)) {
  cat(sprintf("delta[%d]: %.3f\n", i, true_delta[i]))
}


cat("\nEstimated delta:\n")
cat(sprintf("delta[1]: %.3f [%.3f, %.3f]\n",
            mean(draws$`delta[1]`),
            quantile(draws$`delta[1]`, 0.025),
            quantile(draws$`delta[1]`, 0.975)))
cat(sprintf("delta[2]: %.3f [%.3f, %.3f]\n",
            mean(draws$`delta[2]`),
            quantile(draws$`delta[2]`, 0.025),
            quantile(draws$`delta[2]`, 0.975)))
cat(sprintf("delta[3]: %.3f [%.3f, %.3f]\n",
            mean(draws$`delta[3]`),
            quantile(draws$`delta[3]`, 0.025),
            quantile(draws$`delta[3]`, 0.975)))

cat("\n=== CUMULATIVE DELTA_INJ COMPARISON ===\n")
cat("(These are what get multiplied by beta_injury_phi)\n\n")
for(inj in 1:n_injury_levels) {
  true_cumulative <- sum(true_delta_inj[1:inj])
  est_cumulative <- mean(rowSums(delta_inj_samples[, 1:inj, drop = FALSE]))
  cat(sprintf("Injury %d - True cumulative: %.3f, Estimated: %.3f\n",
              inj, true_cumulative, est_cumulative))
}

cat("\n=== BETA COMPARISON ===\n")
cat(sprintf("True beta_injury_phi: %.3f\n", true_params$beta_injury_phi))
cat(sprintf("Estimated beta_injury_phi: %.3f [%.3f, %.3f]\n",
            mean(draws$beta_injury_phi),
            quantile(draws$beta_injury_phi, 0.025),
            quantile(draws$beta_injury_phi, 0.975)))

cat("\n=== TOTAL EFFECTS COMPARISON ===\n")
cat("(beta_injury_phi × cumulative_delta_inj)\n\n")
for(inj in 1:n_injury_levels) {
  true_cumulative <- sum(true_delta_inj[1:inj])
  true_effect <- true_params$beta_injury_phi * true_cumulative
  est_effect <- mean(cumulative_effects[, inj])
  
  cat(sprintf("Injury %d - True: %6.3f, Estimated: %6.3f (diff: %6.3f)\n",
              inj, true_effect, est_effect, est_effect - true_effect))
}

cat("\n=== SURVIVAL PROBABILITIES ===\n")
cat("(Converting effects to probability scale)\n\n")
baseline_logit <- mean(draws$alpha_phi)
for(inj in 1:n_injury_levels) {
  true_cumulative <- sum(true_delta_inj[1:inj])
  true_effect <- true_params$beta_injury_phi * true_cumulative
  true_phi <- plogis(true_params$alpha_phi + true_effect)
  
  est_effect <- mean(cumulative_effects[, inj])
  est_phi <- plogis(baseline_logit + est_effect)
  
  cat(sprintf("Injury %d - True phi: %.3f, Estimated phi: %.3f\n",
              inj, true_phi, est_phi))
}

## note that predictions are well recovered even though individual parameters 
# are not
