### CJS survival models
## Aug 15, 2025
## Fit CJS survival models to estimate survival across irregularly spaced
# temporal intervals


library(tidyverse)
library(cmdstanr)
library(shinystan)
library(loo)
library(posterior)
library(tidybayes)

rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores() - 1)
set.seed(123)

## Import occurence matrix (generated in chinTagging/prep_detection_histories.R 
# and cleaned in data_clean.R)
dat <- readRDS(
  here::here(
    "data", "detections_matrix.rds"
    )
  ) 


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
                 tag_date_z = tag_date_z#,
                 # ignore stock for now
                 # stock, n_stock
                 )


## FIT -------------------------------------------------------------------------

mod <- cmdstan_model(
  here::here("stan", "msf-cjs-v1.stan")
)

fit <- mod$sample(
  data = dat_list,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  refresh = 250,
  seed = 123
)


## POSTERIOR -------------------------------------------------------------------

key_params <- c("alpha_phi",
                "beta_date_phi",
                "alpha_p",
                "alpha_psi",
                "beta_date_psi",
                paste("alpha_t_phi[", seq(1, n_occasions - 1), "]", sep = ""),
                paste("alpha_t_p[", seq(1, n_occasions), "]", sep = ""),
                paste("alpha_t_psi[", seq(1, n_occasions - 1), "]", sep = "")
                )

draws <- fit$draws(format = "draws_df") %>% 
  select(all_of(key_params)) %>%
  mutate(
    .draw = row_number()
  ) 


## TODO: VISUALIZE POSTERIOR

posterior_long <- draws %>%
  select(.draw, alpha_phi, starts_with("alpha_t_phi")) %>%
  pivot_longer(cols = starts_with("alpha_t_phi"),
               names_to = "t", names_pattern = "alpha_t_phi\\[(\\d+)\\]",
               values_to = "alpha_t_phi") %>%
  left_join(
    draws %>%
      select(.draw, alpha_psi, starts_with("alpha_t_psi")) %>%
      pivot_longer(cols = starts_with("alpha_t_psi"),
                   names_to = "t", names_pattern = "alpha_t_psi\\[(\\d+)\\]",
                   values_to = "alpha_t_psi"),
    by = c(".draw", "t")
  ) %>%
  
  glimpse()
  mutate(
    t = as.integer(t),
    phi = plogis(alpha_phi + alpha_t_phi),
    psi = plogis(alpha_psi + alpha_t_psi),
    surv_step = phi * (1 - psi)
  ) 