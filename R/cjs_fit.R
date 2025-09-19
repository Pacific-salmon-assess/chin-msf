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
  here::here("stan", "msf-cjs-v1b.stan")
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

saveRDS(fit, here::here("data", "model_fits", "msf_cjs_v1.rds"))


## POSTERIOR -------------------------------------------------------------------

fit <- readRDS(here::here("data", "model_fits", "msf_cjs_v1.rds"))

key_params <- c(
  "alpha_phi",
  # "beta_date_phi",
  "alpha_p",
  "alpha_psi",
  "beta_t_psi",
  # "beta_date_psi",
  paste("alpha_t_phi[", seq(1, n_occasions - 1), "]", sep = ""),
  paste("alpha_t_p[", seq(1, n_occasions - 1), "]", sep = ""),
  paste("alpha_t_psi[", seq(1, n_occasions - 1), "]", sep = "")
)

draws <- fit$draws(format = "draws_df") %>% 
  select(all_of(key_params)) %>%
  mutate(
    .draw = row_number()
  ) 


## make key for t_index variable
t_key <- data.frame(
  t_index = 1:(ncol(y) - 1) - ((ncol(y) - 1) + 1) / 2.0,
  t = seq(1, ncol(y) - 1, by = 1) %>% as.character()
) 



## phi and psi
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
  left_join(
    draws %>%
      select(.draw, alpha_p, starts_with("alpha_t_p[")) %>%
      pivot_longer(cols = starts_with("alpha_t_p"),
                   names_to = "t", names_pattern = "alpha_t_p\\[(\\d+)\\]",
                   values_to = "alpha_t_p"),
    by = c(".draw", "t")
  ) %>%
  left_join(
    draws %>%
      select(.draw, beta_t_psi),
    by = ".draw"
  ) %>%
  left_join(., t_key, by = "t") %>% 
  mutate(
    t = as.integer(t),
    phi = plogis(alpha_phi + alpha_t_phi),
    psi = plogis(alpha_psi + alpha_t_psi + beta_t_psi * t_index),
    p = plogis(alpha_p + alpha_t_p),
    phi_adj = ifelse(t == "6", phi * p, phi) # last time step incorporates p
  ) %>% 
  arrange(.draw, t) %>% 
  group_by(.draw) %>%
  mutate(cum_phi = cumprod(phi_adj)) 


ggplot(posterior_long) +
  stat_halfeye(aes(x = psi), fill = "blue", alpha = 0.3) +
  labs(title = "Stage-specific Exit Prob") +
  facet_wrap(~t)
ggplot(posterior_long) +
  stat_halfeye(aes(x = alpha_t_psi), fill = "blue", alpha = 0.3) +
  labs(title = "Stage-specific Exit Prob") +
  facet_wrap(~t)
ggplot(posterior_long) +
  stat_halfeye(aes(x = phi), fill = "red", alpha = 0.3) +
  labs(title = "Stage-specific Survival Rate") +
  facet_wrap(~t)

ggplot(posterior_long) +
  stat_halfeye(aes(x = alpha_t_phi), fill = "red", alpha = 0.3) +
  labs(title = "Stage-specific Survival Rate") +
  facet_wrap(~t)


# post_date <- draws %>%
#   select(.draw, beta_date_phi, beta_date_psi)  %>% 
#   pivot_longer(cols = starts_with("beta"),
#                names_to = "par",
#                values_to = "value")
# ggplot(post_date) +
#   stat_halfeye(aes(x = value), alpha = 0.3) +
#   labs(title = "Stage-specific Detection Probability") +
#   facet_wrap(~par)

post_t <- draws %>%
  select(.draw, beta_t_psi)  %>% 
  pivot_longer(cols = starts_with("beta"),
               names_to = "par",
               values_to = "value")
ggplot(post_t) +
  stat_halfeye(aes(x = value), alpha = 0.3) +
  labs(title = "Effect of Stage on Exit Probability")

# detection probability 
ggplot(posterior_long) +
  stat_halfeye(aes(x = p), fill = "green", alpha = 0.3) +
  labs(title = "Stage-specific Detection Probability") +
  facet_wrap(~t)



post_long_med <- posterior_long %>%  
  select(.draw, t, phi, psi, p, cum_phi) %>%
  pivot_longer(
    cols = c(phi, psi, cum_phi, p),
    names_to = "par",
    values_to = "est"
  ) %>% 
  group_by(
    t, par
  ) %>% 
  filter(!is.na(est)) %>% 
  summarize(
    med = median(est),
    lo = rethinking::HPDI(est, prob = 0.9)[1],
    up = rethinking::HPDI(est, prob = 0.9)[2]
  )  %>%
  ungroup() %>% 
  mutate(
    segment_name = factor(
      t,
      labels = c("Day 0-1", "Day 1-5", "Day 5-10", "Day 10-15", "Day 15-30", 
                 "Day >30")
      )
  )

fill_pal <- c(rep("white", 5), "red")
names(fill_pal) <- levels(post_long_med$segment_name)

det_prob <- ggplot(post_long_med %>% filter(par == "p")) +
  geom_pointrange(
    aes(x = segment_name, y = med, ymin = lo, ymax = up, fill = segment_name),
    shape = 21
  )  +
  ggsidekick::theme_sleek() +
  ylim(c(0, 1)) +
  scale_fill_manual(values = fill_pal, guide = "none") +
  labs(y = "Detection Probability") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank())


exit_prob <- ggplot(post_long_med %>% filter(par == "psi")) +
  geom_pointrange(
    aes(x = segment_name, y = med, ymin = lo, ymax = up, fill = segment_name),
    shape = 21
  )  +
  ggsidekick::theme_sleek() +
  ylim(c(0, 1)) +
  scale_fill_manual(values = fill_pal, guide = "none") +
  labs(y = "Exit Probability") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank())


phi <- ggplot(post_long_med %>% filter(par == "phi")) +
  geom_pointrange(
    aes(x = segment_name, y = med, ymin = lo, ymax = up, fill = segment_name),
    shape = 21
  )  +
  ggsidekick::theme_sleek() +
  ylim(c(0, 1)) +
  scale_fill_manual(values = fill_pal, guide = "none") +
  labs(y = "Survival Rate") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank())


cum_phi <- ggplot(post_long_med %>% 
         filter(par == "cum_phi",
                !(par == "cum_phi" & t == "6"))) +
  geom_pointrange(
    aes(x = segment_name, y = med, ymin = lo, ymax = up),
    shape = 21, fill = "#5ab4ac"
  ) +
  ylim(c(0, 1)) +
  ggsidekick::theme_sleek() +
  labs(y = "Cumulative Survival Rate") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank())


# export
png(
  units = "in", res = 250, height = 4, width = 4,
  here::here("figs", "det_prob.png")
)
det_prob
dev.off()

png(
  units = "in", res = 250, height = 4, width = 4,
  here::here("figs", "exit_prob.png")
)
exit_prob
dev.off()

png(
  units = "in", res = 250, height = 4, width = 4,
  here::here("figs", "phi.png")
)
phi
dev.off()

png(
  units = "in", res = 250, height = 4, width = 4,
  here::here("figs", "cum_phi.png")
)
cum_phi
dev.off()
