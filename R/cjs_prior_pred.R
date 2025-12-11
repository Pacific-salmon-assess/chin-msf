### CJS Model Prior Predictive Check
## Created based on stan/msf-cjs-v3.stan
## 1) Internal R version (no conditional dependence)
## 2) Run with Stan model with likelihood removed

library(tidyverse)
library(tidybayes)


# Set number of individuals and time bins
nind <- 50
n_occasions <- 5


## R ONLY ----------------------------------------------------------------------

set.seed(123)

n_draws <- 1000
n_t <- 4  # Number of time steps

ind_key <- data.frame(
  t_ind = 1:n_t - (n_t + 1) / 2.0,
  t_f = seq(1, 4, by = 1) %>% as.factor()
)

sim_prior <- tibble(
    draw = rep(1:n_draws, each = n_t),
    t = rep(1:n_t, times = n_draws),
    t_f = as.factor(t),
    date_z = rnorm(n_draws * n_t, 0, 1),
    
    alpha_phi = rnorm(n_draws, 1.5, 1) %>% rep(each = n_t),
    beta_date_phi = rnorm(n_draws * n_t, 0.25, 0.5),
    alpha_phi_size = rnorm(n_draws * n_t, 0, 1),
    alpha_t_phi = rnorm(n_draws * n_t, 0, 1),
    
    alpha_psi = rnorm(n_draws, -1.5, 1) %>% rep(each = n_t),
    alpha_t_psi = rnorm(n_draws * n_t, 0, 1),
    beta_date_psi = rnorm(n_draws * n_t, 0.25, 0.5),
    beta_t_psi = rnorm(n_draws * n_t, 0.5, 0.5),
    
    alpha_p = rnorm(n_draws, 0, 1) %>% rep(each = n_t),
    alpha_t_p = rnorm(n_draws * n_t, 0, 1)
  ) %>%
  left_join(., ind_key, by = "t_f") %>% 
  mutate(
    phi = plogis(alpha_phi + alpha_t_phi + beta_date_phi * date_z),
    psi = plogis(alpha_psi + alpha_t_psi + beta_date_psi * date_z +
                   beta_t_psi * t_ind
                   ),
    p = plogis(alpha_p + alpha_t_p)
  ) %>% 
  arrange(draw, t) %>% 
  group_by(draw) %>%
  mutate(cum_surv = cumprod(phi)) 

# Plot
ggplot(sim_prior) +
  stat_halfeye(aes(x = psi), fill = "blue", alpha = 0.3) +
  labs(title = "Prior predictive distribution of stage-specific exit prob") +
  facet_wrap(~t)

ggplot(sim_prior) +
  stat_halfeye(aes(x = p), fill = "green", alpha = 0.3) +
  labs(title = "Prior predictive distribution of stage-specific exit prob") +
  facet_wrap(~t)

ggplot(sim_prior) +
  stat_halfeye(aes(x = phi), fill = "red", alpha = 0.3) +
  labs(title = "Prior predictive distribution of stage-specific survival") +
  facet_wrap(~t)

ggplot(sim_prior, aes(x = cum_surv)) +
  stat_halfeye() +
  labs(title = "Prior predictive distribution of cumulative survival") +
  facet_wrap(~t)

ggplot(sim_prior, aes(x = cum_surv)) +
  stat_halfeye() +
  labs(title = "Prior predictive distribution of cumulative survival") +
  facet_wrap(~t)


## STAN VERSION ----------------------------------------------------------------

## INCOMPLETE ## 


priors_mod <- stan_model(
  here::here("stan", "msf-cjs-v2-prior-pred.stan")
)

# Minimal detection matrix: release only
y_fake <- matrix(0, nind, n_occasions)
y_fake[, 1] <- 1

# Or, all -1 to represent fully missing
# y_fake <- matrix(-1, nind, n_occasions)

# Provide fake covariates
prior_data_list <- list(
  nind = nind,
  n_occasions = n_occasions,
  y = y_fake,
  nyear = 1,
  year = rep(1, nind),
  nstock = 1,
  stock = rep(1, nind),
  tag_date_z = rep(0, nind)
)

fit_prior <- sampling(
  priors_mod,
  data = prior_data_list,  # Minimal or synthetic data
  chains = 4,
  iter = 1000,
  seed = 123,
  refresh = 200
)


# Extract posterior draws for core parameters
draws <-  as_draws_df(fit_prior)
phi_draws <- draws %>% 
  select(alpha_phi, starts_with("alpha_t_phi"), starts_with(".")) 
psi_draws <- draws %>% 
  select(alpha_psi, starts_with("alpha_t_psi"), starts_with(".")) 


# Create long-form tibble of survival and exit probabilities
posterior_long <- phi_draws %>%
  select(.draw, alpha_phi, starts_with("alpha_t_phi")) %>%
  pivot_longer(cols = starts_with("alpha_t_phi"),
               names_to = "t", names_pattern = "alpha_t_phi\\[(\\d+)\\]",
               values_to = "alpha_t_phi") %>%
  left_join(
    psi_draws %>%
      pivot_longer(cols = starts_with("alpha_t_psi"),
                   names_to = "t", names_pattern = "alpha_t_psi\\[(\\d+)\\]",
                   values_to = "alpha_t_psi"),
    by = c(".draw", "t")
  ) %>%
  mutate(
    t = as.integer(t),
    phi = plogis(alpha_phi + alpha_t_phi),
    psi = plogis(alpha_psi + alpha_t_psi),
    surv_step = phi * (1 - psi)
  ) 


group_by(.draw) %>%
  arrange(t) %>%
  mutate(
    cum_surv = cumprod(surv_step)
  ) %>%
  ungroup() %>% 
  glimpse()

# Summarize posterior for plotting
summarized <- posterior_long %>%
  group_by(t) %>%
  median_qi(phi, psi, surv_step, cum_surv, .width = c(0.5, 0.8, 0.95))

# Example plot: cumulative survival with uncertainty intervals
ggplot(summarized, aes(x = t, y = cum_surv)) +
  geom_line(color = "black") +
  geom_ribbon(aes(ymin = .lower, ymax = .upper), fill = "skyblue", alpha = 0.4) +
  geom_ribbon(aes(ymin = .lower.80, ymax = .upper.80), fill = "skyblue", alpha = 0.6) +
  geom_ribbon(aes(ymin = .lower.50, ymax = .upper.50), fill = "skyblue", alpha = 0.8) +
  labs(
    x = "Time step",
    y = "Cumulative survival probability",
    title = "Posterior estimate of cumulative survival (accounting for exit)"
  ) +
  theme_minimal()

# Optional: Add individual step survival plot
ggplot(summarized, aes(x = t, y = surv_step)) +
  geom_line(color = "darkgreen") +
  geom_ribbon(aes(ymin = .lower, ymax = .upper), fill = "lightgreen", alpha = 0.4) +
  labs(
    x = "Time step",
    y = "Step survival probability",
    title = "Per-interval survival (accounting for exit)"
  ) +
  theme_minimal()


cumprod_mat <- t(apply(x[ , i, ], 1, cumprod))
dimnames(cumprod_mat) = dims[1:2]

