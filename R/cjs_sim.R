### CJS Model Simulation and Validation
## Simulate data for MSF CJS model and test model performance
## Created to evaluate stan/msf-cjs-v3.stan

library(tidyverse)
library(cmdstanr)


set.seed(123)


# Simulation parameters
n_individuals <- 500
n_occasions <- 5
n_occ_minus_1 <- n_occasions - 1

# Create individual covariates
n_stocks <- 3
n_years <- 3
n_injury_levels <- 4  # New ordinal predictor

# True parameter values for simulation

true_params <- list(
  # Survival parameters - moderate survival with clear injury effect
  alpha_phi = 1.5,              # ~80% per-interval survival
  alpha_t_phi = c(-0.1, 0, 0.05, 0.1, 0.15),  # Slight increasing trend
  alpha_stk_phi = c(-0.2, 0, 0.2),            # Modest stock variation
  alpha_yr_phi = c(-0.15, 0, 0.15),           # Modest year variation
  beta_date_phi = 0.25,                        # Tag date effect
  beta_injury_phi = -0.6,                      # Strong negative injury effect
  
  # Detection parameters - good detection with stability
  alpha_p = 0.8,                # ~69% average detection
  alpha_t_p = c(-0.1, -0.05, 0, 0.05, 0.1),  # Modest time variation (occasions 2-6)
  alpha_yr_p = c(-0.1, 0, 0.1),              # Modest year variation
  
  # Exit parameters - low early, moderate late
  alpha_psi = -3.0,             # Low baseline exit (~4.7%)
  alpha_t_psi = c(-0.15, -0.1, 0, 0.1, 0.2),  # Small random variation
  beta_date_psi = 0.3,          # Tag date effect
  beta_t_psi = 1.5              # Moderate increasing trend (not extreme)
)

# Verify these produce sensible probabilities
cat("\n=== EXPECTED PROBABILITIES ===\n")

cat("\nSurvival probabilities by injury level (average across other covariates):\n")
for(inj in 1:n_injury_levels) {
  # Calculate cumulative effect for this injury level
  if(inj == 1) {
    delta_effect <- 0
  } else {
    # Assume equal spacing for preview (will be estimated)
    delta_effect <- (inj - 1) / (n_injury_levels - 1)
  }
  phi_mean <- plogis(true_params$alpha_phi + true_params$beta_injury_phi * delta_effect)
  cat("  Injury", inj, ":", round(phi_mean, 3), "\n")
}

cat("\nDetection probabilities by occasion:\n")
cat("  Occasion 1: 1.000 (fixed at release)\n")
for(t in 2:n_occasions) {
  p_mean <- plogis(true_params$alpha_p + true_params$alpha_t_p[t - 1])
  cat("  Occasion", t, ":", round(p_mean, 3), "\n")
}

cat("\nExit probabilities by interval:\n")
for(t in 1:n_occ_minus_1) {
  t_idx <- t - (n_occ_minus_1 + 1) / 2.0
  psi_mean <- plogis(true_params$alpha_psi + true_params$alpha_t_psi[t] + 
                       true_params$beta_t_psi * t_idx)
  cat("  Interval", t, ":", round(psi_mean, 3), "\n")
}

# Individual data with weighted injury distribution
individual_data <- tibble(
  individual = 1:n_individuals,
  stock = sample(1:n_stocks, n_individuals, replace = TRUE),
  year = sample(1:n_years, n_individuals, replace = TRUE),
  tag_date_z = rnorm(n_individuals, 0, 1),
  # Injury: levels 1-2 more common (70%), 3-4 less common (30%)
  injury = sample(1:n_injury_levels, n_individuals, replace = TRUE,
                  prob = c(0.40, 0.30, 0.20, 0.10))
)



# Function to simulate detection histories
params <- true_params
ind_data <- individual_data
n_occ <- n_occasions


simulate_cjs_data <- function(params, ind_data, n_occ) {
  n_ind <- nrow(ind_data)
  n_occ_minus_1 <- n_occ - 1
  
  # Create time index for psi time trend
  t_index <- 1:n_occ_minus_1 - (n_occ_minus_1 + 1) / 2.0
  
  # Initialize detection history matrix
  y <- matrix(0, nrow = n_ind, ncol = n_occ)
  
  # All individuals detected at release (first occasion)
  y[, 1] <- 1
  
  # Calculate parameters for each individual and time
  phi <- array(NA, dim = c(n_ind, n_occ_minus_1))
  psi <- array(NA, dim = c(n_ind, n_occ_minus_1)) 
  p <- array(NA, dim = c(n_ind, n_occ))
  
  # Detection probability (p) - first occasion is 1 by definition
  # Remove RIs for now
  p[, 1] <- 1
  for (i in 1:n_ind) {
    for (t in 2:n_occ) {
      p[i, t] <- plogis(params$alpha_p + 
                        params$alpha_t_p[t] + 
                        params$alpha_yr_p[ind_data$year[i]]
                        )
    }
    
    # Survival and exit probabilities
    for (t in 1:n_occ_minus_1) {
      phi[i, t] <- plogis(params$alpha_phi + 
                          params$alpha_stk_phi[ind_data$stock[i]] +
                          params$alpha_yr_phi[ind_data$year[i]] +
                          params$alpha_t_phi[t] + 
                          params$beta_date_phi * ind_data$tag_date_z[i] +
                          params$beta_injury_phi * ind_data$injury[i])
      
      psi[i, t] <- plogis(params$alpha_psi + 
                          params$alpha_t_psi[t] + 
                          params$beta_t_psi * t_index[t] + 
                          params$beta_date_psi * ind_data$tag_date_z[i])
    }
  }
  
  # Simulate individual encounter histories
  for (i in 1:n_ind) {
    state <- 1  # 1=alive-in-system, 2=exited, 3=dead
    
    for (t in 2:n_occ) {
      if (state == 1) {
        # Survival
        survive <- rbinom(1, 1, phi[i, t - 1])
        if (survive == 1) {
          # Exit conditional on survival
          exit <- rbinom(1, 1, psi[i, t - 1])
          if (exit == 1) {
            state <- 2
            # Exit detection: only observed if "detected" at this occasion
            exit_detected <- rbinom(1, 1, p[i, t])
            if (exit_detected == 1) {
              y[i, t] <- 2  # Observed exit
              # ONLY mask if exit was observed
              if (t < n_occ) y[i, (t + 1):n_occ] <- -1
            } else {
              y[i, t] <- 0  # Unobserved exit - just looks like non-detection
              # Do NOT mask - we don't know fish left!
              # Subsequent occasions remain 0 (will naturally stay 0 due to break)
            }
            break  # Either way, fish is gone from system
          } else {
            # Detection while alive in system
            y[i, t] <- rbinom(1, 1, p[i, t])
          }
        } else {
          # Death: trailing entries remain 0 (nondetections), NOT -1
          state <- 3
          y[i, t] <- 0
          break
        }
      } else {
        # Already exited or dead (shouldn't reach here due to break)
        break
      }
    }
  }
  
  return(list(
    y = y,
    phi_true = phi,
    psi_true = psi, 
    p_true = p,
    individual_data = ind_data
  ))
}


# Simulate data
sim_data <- simulate_cjs_data(true_params, individual_data, n_occasions)



# ============================================================================
# DATA DIAGNOSTICS
# ============================================================================

cat("\n=== SIMULATED DATA DIAGNOSTICS ===\n")

cat("\nObservations by type:\n")
cat("Total obs (not -1):", sum(sim_data$y != -1), "\n")
cat("Detections (y=1):", sum(sim_data$y == 1, na.rm = TRUE), "\n")
cat("Non-detections (y=0):", sum(sim_data$y == 0, na.rm = TRUE), "\n")
cat("Observed exits (y=2):", sum(sim_data$y == 2, na.rm = TRUE), "\n")

cat("\nObserved exits by occasion:\n")
total_observed_exits <- 0
for(t in 1:n_occasions) {
  n_exit <- sum(sim_data$y[,t] == 2, na.rm = TRUE)
  total_observed_exits <- total_observed_exits + n_exit
  cat("Occasion", t, ":", n_exit, "observed exits\n")
}

# Note: We can't directly count unobserved exits from y matrix alone
# (they look identical to deaths), but we know the true exit rate from simulation
cat("\nNote: Unobserved exits look identical to deaths/censoring in the observed data.\n")
cat("Total observed exits (y=2):", total_observed_exits, "\n")
cat("Expected detection rate of exits ~", round(mean(sim_data$p_true[,2:n_occasions]), 2), 
    "(based on average detection probability)\n")

cat("\nAverage detection probability by occasion (from simulation):\n")
for(t in 1:n_occasions) {
  cat("Occasion", t, ":", round(mean(sim_data$p_true[, t]), 3), "\n")
}

cat("\nSurvival by injury level (mean occasions seen):\n")
for(inj in 1:n_injury_levels) {
  idx <- individual_data$injury == inj
  last_seen <- rowSums(sim_data$y[idx,] > 0, na.rm = TRUE)
  cat("Injury", inj, ": mean =", round(mean(last_seen), 2), 
      ", SD =", round(sd(last_seen), 2), "\n")
}


## VISUALIZE SIMS --------------------------------------------------------------

dd <- sim_data$individual_data
dd$det <- apply(sim_data$y[, 2:5], 1, function(x) any(x > 0)) %>% 
  as.numeric()
dd$exit <- apply(sim_data$y[, 2:5], 1, function(x) any(x > 1)) %>% 
  as.numeric()

dd_ppn <- dd %>% 
  group_by(stock, year) %>% 
  summarize(
    n = length(unique(individual)),
    mean_det = sum(det) / n,
    mean_exit = sum(exit) / n)

ggplot(dd_ppn, aes(x = as.factor(stock), y = mean_det)) +
  geom_point() +
  facet_wrap(~year)


dd_inj <- dd %>% 
  group_by(injury) %>% 
  summarize(
    n = length(unique(individual)),
    mean_det = sum(det) / n)

ggplot(dd_inj, aes(x = as.factor(injury), y = mean_det)) +
  geom_point() 


qq <- quantile(dd$tag_date_z, probs = seq(0, 1, 0.25), na.rm = TRUE)

dd_date <- dd %>% 
  mutate(
    date_cat = cut(tag_date_z, breaks = qq, include.lowest = TRUE,
                     labels = c("Q1", "Q2", "Q3", "Q4"))
  ) %>% 
  group_by(date_cat) %>% 
  summarize(
    n = length(unique(individual)),
    mean_det = sum(det) / n,
    mean_exit = sum(exit) / n)

ggplot(dd_date, aes(x = date_cat, y = mean_det)) +
  geom_point() 
ggplot(dd_date, aes(x = date_cat, y = mean_exit)) +
  geom_point() 




## RECOVER SIMULATED PARAMETERS ------------------------------------------------

# Prepare data for Stan model
stan_data <- list(
  nind = n_individuals,
  n_occasions = n_occasions,
  y = sim_data$y,
  nyear = n_years,
  year = individual_data$year,
  nstock = n_stocks,
  stock = individual_data$stock,
  tag_date_z = individual_data$tag_date_z,
  n_injury = length(unique(individual_data$injury)),
  injury = individual_data$injury,
  alpha_injury = rep(3, length(unique(individual_data$injury)) - 1)
)

# Function to fit model and evaluate performance
fit_and_evaluate <- function(stan_data, true_params, sim_data) {
  
  # Compile model
  model_file <- here::here("stan", "msf-cjs-v3.1.stan")
  if (!file.exists(model_file)) {
    stop("Model file not found: ", model_file)
  }
  
  mod <- cmdstan_model(model_file)
  
  # Fit model
  cat("Fitting Stan model...\n")
  fit <- mod$sample(
    data = stan_data,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 1000,
    iter_sampling = 1000,
    refresh = 250,
    seed = 123
  )
  
  # Extract posterior samples
  draws <- fit$draws(format = "draws_df")
  
  # Compare estimates to true values
  comparison_results <- list()
  
  # Key parameters to compare
  key_params <- c("alpha_phi", "alpha_p", "alpha_psi", 
                  "beta_date_phi", "beta_injury_phi",
                  "beta_date_psi", "beta_t_psi")
  
  cat("\nParameter Recovery Assessment:\n")
  cat("Parameter       True    Estimate  95% CI Coverage\n")
  cat("============================================\n")
  
  for (param in key_params) {
    if (param %in% names(draws)) {
      true_val <- true_params[[param]]
      est_samples <- draws[[param]]
      est_mean <- mean(est_samples)
      ci_lower <- quantile(est_samples, 0.025)
      ci_upper <- quantile(est_samples, 0.975)
      coverage <- true_val >= ci_lower && true_val <= ci_upper
      
      cat(sprintf("%-12s %7.3f %7.3f  [%6.3f, %6.3f] %s\n", 
                  param, true_val, est_mean, ci_lower, ci_upper,
                  ifelse(coverage, "✓", "✗")))
      
      comparison_results[[param]] <- list(
        true = true_val,
        estimate = est_mean,
        ci_lower = ci_lower,
        ci_upper = ci_upper,
        coverage = coverage
      )
    }
  }
  
  # Model diagnostics
  cat("\nModel Diagnostics:\n")
  diag_summary <- fit$diagnostic_summary()
  # cat("Max Rhat:", round(max(diag_summary$rhat, na.rm = TRUE), 4), "\n")
  # cat("Min ESS bulk:", round(min(diag_summary$ess_bulk, na.rm = TRUE), 0), "\n")
  # cat("Min ESS tail:", round(min(diag_summary$ess_tail, na.rm = TRUE), 0), "\n")
  cat("Divergences:", sum(diag_summary$num_divergent), "\n")
  
  return(list(
    fit = fit,
    comparison = comparison_results,
    diagnostics = diag_summary
  ))
}

# Run the simulation study
cat("\n", paste(rep("=", 50), collapse=""), "\n")
cat("RUNNING SIMULATION STUDY\n")
cat(paste(rep("=", 50), collapse=""), "\n")

tryCatch({
  results <- fit_and_evaluate(stan_data, true_params, sim_data)
  cat("\nSimulation study completed successfully!\n")
}, error = function(e) {
  cat("Error in simulation study:", e$message, "\n")
  cat("This may indicate structural issues in the Stan model.\n")
})



# Save results for further analysis
saveRDS(list(
  simulated_data = sim_data,
  stan_data = stan_data,
  true_params = true_params,
  individual_data = individual_data
), file = here::here("data", "cjs_simulation_results.rds"))

cat("\nSimulation data saved to data/cjs_simulation_results.rds\n")