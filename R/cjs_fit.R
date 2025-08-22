### CJS survival models
## Aug 15, 2025
## Fit CJS survival models to estimate survival across irregularly spaced
# temporal intervals


library(tidyverse)
library(cmdstanr)
library(rstan)
library(shinystan)
library(loo)
library(posterior)
library(tidybayes)

rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores() - 1)
set.seed(123)

## Import occurence matrix (generated in chinTagging/prep_detection_histories.R 
# and cleaned in data_clean.R)
det_dat <- readRDS(
  here::here(
    "data", "detections_matrix.rds"
    )
  ) 


mod <- stan_model(
  here::here("stan", "msf-cjs-v2.stan")
)
priors_mod <- stan_model(
  here::here("stan", "msf-cjs-v2-prior-pred.stan")
)



## PRIOR PREDICTIVE CHECK ------------------------------------------------------

# Set number of individuals and time bins
nind <- 50
n_occasions <- 5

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



n_draws <- 4000
n_t <- 4  # Number of time steps

set.seed(123)
dat_tab <- 
sim_prior <- tibble(
  draw = rep(1:n_draws, each = n_t),
  t = rep(1:n_t, times = n_draws),
  date_z = rnorm(n_draws * n_t, 0, 1),
  alpha_phi = rnorm(n_draws, 2, 1) %>% rep(each = n_t),
  beta_date_phi = rnorm(n_draws * n_t, 0, 0.5),
  alpha_phi_size = rnorm(n_draws * n_t, 0, 1),
  alpha_t_phi = rnorm(n_draws * n_t, 0, 1),
  alpha_psi = rnorm(n_draws, -2, 1) %>% rep(each = n_t),
  alpha_t_psi = rnorm(n_draws * n_t, 0, 1),
  beta_date_psi = rnorm(n_draws * n_t, 0.25, 0.5)
) %>%
  mutate(
    phi = plogis(alpha_phi + alpha_t_phi + beta_date_phi * date_z),
    psi = plogis(alpha_psi + alpha_t_psi + beta_date_psi * date_z +
                   delta_psi * t_index)
  ) %>% 
  arrange(draw, t) %>% 
  group_by(draw) %>%
  mutate(cum_surv = cumprod(phi)) 

# Plot
ggplot(sim_prior) +
  stat_halfeye(aes(x = phi), fill = "red", alpha = 0.3) +
  labs(title = "Prior predictive distribution of stage-specific survival") +
  facet_wrap(~t)

ggplot(sim_prior) +
  stat_halfeye(aes(x = psi), fill = "blue", alpha = 0.3) +
  labs(title = "Prior predictive distribution of stage-specific exit prob") +
  facet_wrap(~t)

# Compute cumulative survival (assume no psi for now)
ggplot(sim_prior, aes(x = cum_surv)) +
  stat_halfeye() +
  labs(title = "Prior predictive distribution of cumulative survival") +
  facet_wrap(~t)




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


## FORMAT INPUT DATA -----------------------------------------------------------

# Function to convert wide DF to list input for Stan models
y <- dat %>% 
  dplyr::select(starts_with("det_")) %>% 
  as.matrix()
n_occasions <- ncol(y)
nind <- nrow(y)

tag_date_z <- scale(dat$yday) %>% as.numeric()
stock <- dat$stock_group %>% 
  as.factor() %>% 
  droplevels() %>% 
  as.numeric()
n_stock <- length(unique(stock))

dat_list <- list(y = y, n_occasions = n_occasions, nind = nind, 
                 tag_date_z = tag_date_z)


## FIT -------------------------------------------------------------------------

# MCMC settings
n_chains = 4
n_iter = 2000
n_warmup = n_iter / 2
pars_in <- c(
  "alpha_phi", "alpha_t_phi", "alpha_yr_phi_z", "sigma_alpha_yr_phi",
  "beta_date_phi", "L_Rho_yr", "alpha_p", "alpha_yr_p",
  # transformed pars or estimated quantities
  "Rho_yr", "alpha_yr_phi", "phi_yr", "p_yr", "beta_yr", "y_hat", "log_lik"
)

cjs_hier_sims <- pmap(
  list(x = dat_tbl_trim$dat_in, stock_group = dat_tbl_trim$stock_group,
       bio_dat = dat_tbl_trim$bio_dat),
  .f = function(x, stock_group, bio_dat) {
    
    if (stock_group == "Fraser") {
      mod <- hier_mod_sims_stk
      x$nstock <- bio_dat$agg %>% unique() %>% length()
      x$stock <- bio_dat$agg %>%
        as.factor() %>%
        droplevels() %>%
        as.numeric()
      
      pars <- c(pars_in,
                # stock specific pars and quants
                "alpha_stk_phi", "sigma_alpha_stk_phi", "phi_stk",
                "alpha_stk_phi_z")
      
      inits <- lapply(1:n_chains, function (i) {
        list(
          alpha_phi = rnorm(1, 0, 0.5),
          # note z transformed so inverted compared to beta_phi or beta_p
          alpha_yr_phi_z = matrix(
            rnorm(x$nyear * (x$n_occasions - 1), 0, 0.5),
            nrow = (x$n_occasions - 1)
          ),
          alpha_stk_phi_z = rnorm(x$nstock, 0, 0.5),
          alpha_t_phi = rnorm(x$n_occasions - 1, 0, 0.5),
          sigma_alpha_yr_phi = rexp((x$n_occasions - 1), 2),
          sigma_alpha_stk_phi = rexp(1, 2),
          # replace with rlkjcorr(XXX, K = 2, eta = 2) from rethinking package
          L_Rho_yr = matrix(
            runif((x$n_occasions - 1)^2, -0.5, 0.5), nrow = (x$n_occasions - 1)
          ),
          alpha_p = rnorm(1, 0, 0.5),
          alpha_yr_p = matrix(
            rnorm(x$nyear * (x$n_occasions), 0, 0.5), nrow = x$nyear
          ),
          beta_date_phi = rnorm(1, 0, 0.5)
        )
      })
      
    } else{
      mod <- hier_mod_sims
      
      pars <- pars_in
      
      # matrix of inits with same dims as estimated parameter matrices
      inits <- lapply(1:n_chains, function (i) {
        list(
          alpha_phi = rnorm(1, 0, 0.5),
          # note z transformed so inverted compared to beta_phi or beta_p
          alpha_yr_phi_z = matrix(
            rnorm(x$nyear * (x$n_occasions - 1), 0, 0.5),
            nrow = (x$n_occasions - 1)
          ),
          alpha_t_phi = rnorm(x$n_occasions - 1, 0, 0.5),
          sigma_alpha_yr_phi = rexp((x$n_occasions - 1), 2),
          # replace with rlkjcorr(XXX, K = 2, eta = 2) from rethinking package
          L_Rho_yr = matrix(
            runif((x$n_occasions - 1)^2, -0.5, 0.5),
            nrow = (x$n_occasions - 1)
          ),
          alpha_p = rnorm(1, 0, 0.5),
          alpha_yr_p = matrix(rnorm(x$nyear * (x$n_occasions), 0, 0.5),
                              nrow = x$nyear),
          beta_date_phi = rnorm(1, 0, 0.5)
        )
      })
    }
    
    sampling(
      mod, data = x, pars = pars,
      init = inits, chains = n_chains, iter = n_iter, warmup = n_warmup,
      open_progress = FALSE,
      control = list(adapt_delta = 0.94)
    )
  }
)