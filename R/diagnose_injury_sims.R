# DIAGNOSTIC CODE FOR INJURY EFFECT ISSUE

draws <- results$fit$draws(format = "draws_df")


# After running simulation, add these diagnostics:

cat("\n=== INJURY EFFECT DIAGNOSTICS ===\n")

# 1. Check empirical survival by injury level
cat("\nEmpirical survival by injury level:\n")
for(inj in 1:n_injury_levels) {
  idx <- individual_data$injury == inj
  
  # Calculate proportion surviving to each occasion
  surv_by_occ <- numeric(n_occasions)
  for(t in 1:n_occasions) {
    # Survived to t if seen at t or later
    survived <- rowSums(sim_data$y[idx, t:n_occasions, drop=FALSE] > 0, na.rm=TRUE) > 0
    surv_by_occ[t] <- mean(survived)
  }
  
  cat("Injury", inj, "- Survival to last occasion:", round(surv_by_occ[n_occasions], 3),
      "- Mean occasions seen:", round(mean(rowSums(sim_data$y[idx,] > 0)), 2), "\n")
}

# 2. Check true injury effect from simulation
cat("\nTrue injury effects (logit scale):\n")
delta_sim <- rep(1/(n_injury_levels-1), n_injury_levels-1)  # Equal spacing assumed
delta_inj_sim <- c(0, delta_sim)
for(inj in 1:n_injury_levels) {
  effect <- true_params$beta_injury_phi * sum(delta_inj_sim[1:inj])
  cat("Injury", inj, "- Cumulative effect:", round(effect, 3), 
      "- Phi adjustment:", round(plogis(1.0 + effect) - plogis(1.0), 3), "\n")
}

# 3. Check estimated delta values
cat("\nEstimated delta values (injury spacing):\n")
for(i in 1:(n_injury_levels - 1)) {
  param_name <- paste0("delta[", i, "]")
  if(param_name %in% names(draws)) {
    est_mean <- mean(draws[[param_name]])
    ci_lower <- quantile(draws[[param_name]], 0.025)
    ci_upper <- quantile(draws[[param_name]], 0.975)
    cat(sprintf("delta[%d]: %6.3f [%6.3f, %6.3f] (true ~ %6.3f)\n",
                i, est_mean, ci_lower, ci_upper, 1/(n_injury_levels-1)))
  }
}

# 4. Check if injury is correlated with other covariates
cat("\nInjury correlations with other predictors:\n")
cat("Injury vs Stock correlation:", round(cor(individual_data$injury, individual_data$stock), 3), "\n")
cat("Injury vs Year correlation:", round(cor(individual_data$injury, individual_data$year), 3), "\n")
cat("Injury vs Tag date correlation:", round(cor(individual_data$injury, individual_data$tag_date_z), 3), "\n")

# 5. Check sample sizes by injury
cat("\nSample sizes by injury level:\n")
print(table(individual_data$injury))

# 6. Plot empirical vs expected survival by injury
if(require(ggplot2)) {
  
  # Calculate empirical survival to end
  surv_data <- data.frame(
    injury = individual_data$injury,
    survived_to_end = rowSums(sim_data$y[, n_occasions, drop=FALSE] > 0) > 0
  )
  
  empirical <- aggregate(survived_to_end ~ injury, surv_data, mean)
  
  # Expected survival (compound across intervals)
  expected <- data.frame(injury = 1:n_injury_levels)
  for(inj in 1:n_injury_levels) {
    effect <- true_params$beta_injury_phi * sum(delta_inj_sim[1:inj])
    phi_mean <- plogis(true_params$alpha_phi + effect)
    # Compound over n_occ_minus_1 intervals
    expected$surv_prob[inj] <- phi_mean^(n_occasions - 1)
  }
  
  comparison <- merge(empirical, expected, by="injury")
  names(comparison) <- c("injury", "empirical", "expected")
  
  cat("\nEmpirical vs Expected survival to end:\n")
  print(comparison)
  
  # Calculate what beta would give empirical pattern
  cat("\nImplied beta from empirical data:\n")
  # Using injury 1 as baseline
  for(inj in 2:n_injury_levels) {
    # Ratio of survival probabilities
    ratio <- comparison$empirical[inj] / comparison$empirical[1]
    # Convert to per-interval
    ratio_per_interval <- ratio^(1/(n_occasions-1))
    # Convert to logit difference
    logit_diff <- qlogis(ratio_per_interval * plogis(true_params$alpha_phi)) - true_params$alpha_phi
    # Divide by cumulative delta
    implied_beta <- logit_diff / sum(delta_inj_sim[1:inj])
    cat("Injury", inj, "- Implied beta_injury:", round(implied_beta, 3), "\n")
  }
}
