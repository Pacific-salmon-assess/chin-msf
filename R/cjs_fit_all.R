### CJS Model Fit
## Jan 14, 2026
## Fit relatively simple CJS model outside causal inference framework
## Adapt msf-cjs-v3.1 to msf-cjs-v3.2 by adding FEs for study and fork length on
## survival as well fixed effects for study-year on detection probability (remove
## stock effects)


library(tidyverse)
library(cmdstanr)
library(posterior)


det_mat_list <- readRDS(
  here::here(
    "data", "detections_matrix_list.rds"
  )
)


## import biological data
det_mat <- det_mat_list$det_mat_50 
det_dat <- det_mat %>% 
  # for now exclude Bamfield due to missing detections
  filter(
    !project %in% c("cr-bam")
  ) %>% 
  mutate(
    project = ifelse(project == "cr", "cr-di", project),
    year_project = paste(year, project, sep = "_") %>% 
      as.factor(),
    yday_z = scale(yday) %>%
      as.numeric(),
    fl_z = scale(fl) %>% 
      as.numeric(),
    year_project_n = as.numeric(year_project),
    fish_n = row_number(),
    # define individuals with high probability of observing terminal detection
    # (i.e. exit) based on stock, year and project
    sg_terminal = case_when(
      project == "cr-bam" & stock_group == "WCVI" ~ 1,
      stock_group %in% c("Fraser", "S_Puget") ~ 1,
      project == "msf" & stock_group %in% c("Col") ~ 1,
      TRUE ~ 0
    )
  )

yp_key <- det_dat %>% 
  select(year, project, year_project, yr_proj = year_project_n) %>% 
  arrange(year, project) %>% 
  distinct()


# identify detection timestamp columns (variable based on input matrix) and
# clean for use as factor levels
det_colnames <- colnames(det_mat) %>% 
  grep("^det_", x = ., value = TRUE) %>% 
  sub("^det_", "", x = .)

det_dat_long <- det_dat %>% 
  pivot_longer(
    cols = starts_with("det_"), names_to = "interval", values_to = "obs",
    names_prefix = "det_"
    ) %>% 
  mutate(
    interval = factor(
      interval,
      levels = det_colnames
    ),
    interval_n = as.numeric(interval)
  ) 

ggplot(det_dat_long, aes(x = interval, fill = as.factor(obs))) +
  geom_bar(position = "fill") +
  facet_wrap(~ project) +
  scale_y_continuous(labels = scales::percent) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )


## MODEL FIT -------------------------------------------------------------------

y <- det_dat %>% 
  select(
    starts_with("det_")
  ) %>% 
  as.matrix()

stan_data <- list(
  nind = length(unique(det_dat$fish)),
  y = y,
  n_occasions = ncol(y),
  n_yr_proj = length(unique(det_dat$year_project_n)),
  yr_proj = det_dat$year_project_n,
  tag_date_z = det_dat$yday_z,
  fl_z = det_dat$fl_z,
  n_injury = length(unique(det_dat$hook_inj)),
  hook_injury = det_dat$hook_inj + 1,
  hndl_injury = det_dat$hndl_inj + 1,
  alpha_injury = c(2, 3, 3), # data informed asymmetric prior but only weakly informative
  sg_terminal = det_dat$sg_terminal + 1
)


# set up dirs
mod_name <- "v3.6"
file_name <- "v3.6_50day"

model_file <- here::here(
  "stan", 
  paste("msf-cjs-", mod_name, ".stan", sep = "")
)

fig_dir <- here::here("figs", paste0("cjs_", file_name))
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)


mod <- cmdstan_model(model_file)

fit <- mod$sample(
  data = stan_data,
  chains = 6,
  parallel_chains = 6,
  iter_warmup = 750,
  iter_sampling = 1000,
  seed = 123
)
saveRDS(
  fit,
  here::here("data", "model_fits",
             paste("fit_", file_name, ".rds", sep = ""))
)
fit <- readRDS(
  here::here("data", "model_fits",
             paste("fit_", file_name, ".rds", sep = ""))
)

# save draws
draws <- fit$draws(format = "draws_matrix")
saveRDS(draws,
        here::here("data", "model_fits", 
                   paste("draws_", file_name, ".rds", sep = "")))

draws <- readRDS(here::here("data", "model_fits", 
                            paste("draws_", file_name, ".rds", sep = "")))



# check n_eff/rhat
summary_all <- fit$summary()
main_params <- c(
  "alpha_phi", "alpha_t_phi_z", "sigma_alpha_t_phi",
  "sigma_alpha_yr_proj_phi", "alpha_yr_proj_phi_z",
  "beta_date_phi", "beta_fl_phi", 
  "beta_hook_injury_phi", "beta_hndl_injury_phi", "delta",
  "alpha_p", "alpha_yr_proj_t_p",
  "alpha_psi", "alpha_t_psi_z", "sigma_alpha_t_psi",
  "beta_date_psi", "beta_sg_terminal_psi"
)

diags <- fit$summary(
  variables = main_params,  c("rhat", "ess_bulk", "ess_tail")
  )
diags %>% 
  filter(rhat > 1.01)
diags %>% 
  filter(ess_bulk < 1000 | ess_tail < 1000)


## POSTERIOR PREDICTIVE CHECK --------------------------------------------------


# focus on detection rate (ie. 1 and 2 vs 0 in yrep, excluding -1)
yrep_draws <- subset_draws(draws, variable = c("y_rep")) %>% 
  as_draws_df()

yrep_long <- yrep_draws %>%
  pivot_longer(
    cols = starts_with("y_rep"),
    names_to = c("fish", "occasion"),
    names_pattern = "y_rep\\[(\\d+),(\\d+)\\]",
    values_to = "y_rep"
  ) %>%
  mutate(
    fish_n = as.integer(fish),
    interval_n = as.integer(occasion)
  ) %>% 
  left_join(
    det_dat_long %>% 
      select(fish_n, interval_n, obs, project, year, year_project, 
             yday_z, fl_z, hook_inj, hndl_inj), 
    by = c("fish_n", "interval_n")
  )

# # Calculate detection rate
# ppc_pred <- yrep_long %>%
#   filter(y_rep != -1) %>%  # Exclude masked observations
#   group_by(.draw, year_project, interval_n) %>%
#   summarise(
#     # Detection = observed (y_rep == 1 or y_rep == 2)
#     det_rate = mean(y_rep >= 1),  # TRUE for 1 or 2, FALSE for 0
#     .groups = "drop"
#   ) %>%
#   group_by(year_project, interval_n) %>%
#   summarise(
#     med = median(det_rate),
#     lo = quantile(det_rate, 0.1),
#     hi = quantile(det_rate, 0.9),
#     .groups = "drop"
#   ) %>%
#   filter(interval_n != 1)  # Use != instead of !interval_n == "1"
# 
# # Calculate observed detection rate similarly
# obs_det <- det_dat_long %>%
#   filter(obs != -1) %>%  # Exclude masked
#   group_by(year_project, interval_n) %>%
#   summarise(
#     det_rate = mean(obs >= 1),  # Detection if obs == 1 or 2
#     .groups = "drop"
#   ) %>%
#   filter(interval_n != 1)
# 
# ggplot(ppc_pred, aes(x = as.factor(interval_n))) +
#   geom_pointrange(aes(y = med, ymin = lo, ymax = hi)) +
#   geom_point(
#     data = obs_det,
#     aes(y = det_rate),
#     color = "red",
#     size = 2,
#     alpha = 0.6
#   ) +
#   facet_wrap(~ year_project) +
#   labs(
#     y = "Detection Rate (P(detected | observable))",
#     x = "Interval"
#   ) +
#   scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
#   ggsidekick::theme_sleek()


## as above but focus on different outcomes to determine where deviations occur
ppc_outcomes <- yrep_long %>%
  filter(y_rep != -1) %>%
  group_by(.draw, year_project, interval_n) %>%
  summarise(
    det_in_system = mean(y_rep == 1),      # Detected in system
    det_exit = mean(y_rep == 2),           # Observed exit
    not_detected = mean(y_rep == 0),       # Not detected
    any_detection = mean(y_rep >= 1),      # Any detection (1 or 2)
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(det_in_system, det_exit, not_detected, any_detection),
    names_to = "outcome_type",
    values_to = "rate"
  ) %>%
  group_by(year_project, interval_n, outcome_type) %>%
  summarise(
    med = median(rate),
    lo = quantile(rate, 0.1),
    hi = quantile(rate, 0.9),
    .groups = "drop"
  ) %>% 
  filter(interval_n != 1)

# Observed outcome rates
obs_outcomes <- det_dat_long %>%
  filter(obs != -1) %>%
  group_by(year_project, interval_n) %>%
  summarise(
    det_in_system = mean(obs == 1),
    det_exit = mean(obs == 2),
    not_detected = mean(obs == 0),
    any_detection = mean(obs >= 1),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(det_in_system, det_exit, not_detected, any_detection),
    names_to = "outcome_type",
    values_to = "rate"
  ) %>% 
  filter(interval_n != 1)

ppc_out <- ggplot(ppc_outcomes, aes(x = as.factor(interval_n))) +
  geom_pointrange(aes(y = med, ymin = lo, ymax = hi)) +
  geom_point(
    data = obs_outcomes,
    aes(y = rate),
    color = "red",
    alpha = 0.6
  ) +
  facet_grid(outcome_type ~ year_project, 
             labeller = labeller(outcome_type = c(
               "any_detection" = "Any Detection",
               "det_in_system" = "Detected in System",
               "det_exit" = "Exit Observed",
               "not_detected" = "Not Detected"
             ))) +
  labs(
    y = "Rate",
    x = "Interval"
  ) +
  scale_y_continuous(limits = c(0, 1)) +
  ggsidekick::theme_sleek()


png(here::here("figs", 
               paste("cjs_", file_name, sep = ""), "ppc_out.png"), 
    height = 5, width = 8.5, res = 250, units = "in")
ppc_out
dev.off()


# check whether biases in cr-jdf are a result of sparsity in final intervals
det_dat_long %>%
  filter(interval_n == "8") %>%   # exclude masked & release occasion
  group_by(year_project, interval) %>%
  summarise(
    n_observable  = n(),
    n_detected    = sum(obs >= 1),           # in-system (1) or exit (2)
    n_in_system   = sum(obs == 1),
    n_exit        = sum(obs == 2),
    n_undetected  = sum(obs == 0),
    n_exited_prev  = sum(obs == -1),
    det_rate      = mean(obs >= 1),
    .groups = "drop"
  ) %>%
  arrange(year_project, interval) %>%
  print(n = Inf)


# note that absolute number of estimated exits is approximately correct, timing 
# is just misallocated resulting in biases that are accentuated as denominator
# shrinks 
yrep_long %>%
  filter(str_detect(year_project, "cr-jdf|cr-bute")) %>%
  group_by(.draw, year_project, interval_n) %>%
  summarise(n_exit_rep = sum(y_rep == 2), .groups = "drop") %>%
  group_by(year_project, interval_n) %>%
  summarise(
    med_exits = median(n_exit_rep),
    lo = quantile(n_exit_rep, 0.1),
    hi = quantile(n_exit_rep, 0.9),
    .groups = "drop"
  ) %>%
  left_join(
    det_dat_long %>%
      filter(str_detect(year_project, "cr-jdf|cr-bute")) %>%
      group_by(year_project, interval_n) %>%
      summarise(n_exit_obs = sum(obs == 2), .groups = "drop"),
    by = c("year_project", "interval_n")
  ) %>%
  ggplot(aes(x = interval_n)) +
  geom_pointrange(aes(y = med_exits, ymin = lo, ymax = hi)) +
  geom_point(aes(y = n_exit_obs), color = "red") +
  facet_wrap(~year_project) +
  labs(x = "Interval", y = "Number of Exits") +
  ggsidekick::theme_sleek()


## DETECTION PROB POSTERIOR ----------------------------------------------------

draws_p <- subset_draws(draws, variable = c("alpha_p", "alpha_yr_proj_t_p"))


alpha_p_draws <- as.vector(draws_p[, "alpha_p"])
n_yr_proj <- stan_data$n_yr_proj
n_occ_minus_1 <- stan_data$n_occasions - 1

# Create matrix to store results
p_calcs <- array(NA, dim = c(nrow(draws_p), n_yr_proj, n_occ_minus_1))

for (j in 1:n_yr_proj) {
  for (t in 1:n_occ_minus_1) {
    col_name <- paste0("alpha_yr_proj_t_p[", j, ",", t, "]")
    logit_p <- alpha_p_draws + draws_p[, col_name]
    p_calcs[, j, t] <- plogis(logit_p)
  }
}

p_summary <- expand.grid(
  yr_proj = 1:n_yr_proj,
  occasion = 2:(n_occ_minus_1 + 1)  
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA
  ) %>% 
  left_join(., yp_key, by = "yr_proj")

for (i in 1:nrow(p_summary)) {
  j <- p_summary$yr_proj[i]
  t <- p_summary$occasion[i] - 1  # Convert back to index
  
  p_summary$median[i] <- median(p_calcs[, j, t])
  p_summary$lower_90[i] <- quantile(p_calcs[, j, t], 0.05)
  p_summary$upper_90[i] <- quantile(p_calcs[, j, t], 0.95)
}
p_summary$occasion <- factor(
  p_summary$occasion,
  labels = c(det_colnames[-1])
)

p_t <- ggplot(p_summary, aes(x = occasion, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point(aes(fill = project), shape = 21) +
  facet_wrap(~year_project) +
  labs(
    x = "Detection Occasion",
    y = "Detection Probability",
  ) +
  scale_y_continuous(limits = c(0, 1)) +
  ggsidekick::theme_sleek() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

png(here::here("figs", 
               paste("cjs_", file_name, sep = ""), "p_t.png"), 
    height = 6, width = 7.5, res = 250, units = "in")
p_t
dev.off()


## SURVIVAL PROB POSTERIOR -----------------------------------------------------

## stage specific average probs 
draws_phi <- subset_draws(draws, variable = c("alpha_phi", "alpha_t_phi"))

alpha_phi_draws <- as.vector(draws_phi[, "alpha_phi"])
n_occ_minus_1 <- stan_data$n_occasions - 1

phi_calcs <- matrix(NA, nrow = nrow(draws_phi), ncol = n_occ_minus_1)
for (t in 1:n_occ_minus_1) {
  col_name <- paste0("alpha_t_phi[", t, "]")
  logit_phi <- alpha_phi_draws + draws_phi[, col_name]
  phi_calcs[, t] <- plogis(logit_phi)
}

phi_summary <- expand.grid(
  occasion = 2:(n_occ_minus_1 + 1)  
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA
  ) 

for (i in 1:nrow(phi_summary)) {
  t <- phi_summary$occasion[i] - 1  # Convert back to index
  
  phi_summary$median[i] <- median(phi_calcs[, t])
  phi_summary$lower_90[i] <- quantile(phi_calcs[, t], 0.05)
  phi_summary$upper_90[i] <- quantile(phi_calcs[, t], 0.95)
}
phi_summary$occasion <- factor(
  phi_summary$occasion,
  labels = c(det_colnames[-1])
)

phi_t <- ggplot(phi_summary, aes(x = occasion, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point() +
  labs(
    x = "Detection Occasion",
    y = "Survival Probability",
  ) +
  ggsidekick::theme_sleek() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

png(here::here("figs", paste("cjs_", file_name, sep = ""), "phi_t.png"), 
    height = 4, width = 5, res = 250, units = "in")
phi_t
dev.off()


# cumulative survival (ignore last stage due to confounding)
n_draws <- nrow(phi_calcs)
cum_surv_calcs <- matrix(1, nrow = n_draws, ncol = n_occ_minus_1 + 1)

for (draw in 1:n_draws) {
  # Cumulative product of interval survivals
  cum_surv_calcs[draw, 2:(n_occ_minus_1 + 1)] <- cumprod(phi_calcs[draw, ])
}

cum_surv_calcs <- cbind(
  rep(1, n_draws),  # Occasion 1: all alive
  t(apply(phi_calcs, 1, cumprod))  # Cumulative product for each draw
)

# for 25 day matrix
# interval_days <- c(0, 1, 4, 5, 5, 5, 5)  # Days at each occasion
# days_elapsed <- cumsum(interval_days)     # Cumulative days: 0, 1, 6, 11, 16, 21, 26
# for 50 day matrix
interval_days <- c(0, 1, 4, 5, 10, 10, 10, 10)  # Days at each occasion
days_elapsed <- cumsum(interval_days)     # Cumulative days: 0, 1, 6, 11, 16, 21, 26


cum_surv_summary <- data.frame(
  occasion = 1:(n_occ_minus_1 + 1),
  median = apply(cum_surv_calcs, 2, median),
  lower_90 = apply(cum_surv_calcs, 2, quantile, probs = 0.05),
  upper_90 = apply(cum_surv_calcs, 2, quantile, probs = 0.95)
) %>% 
  filter(
    !occasion == "8"
  ) %>% 
  mutate(
    day = days_elapsed
  )

cum_phi_t <- ggplot(cum_surv_summary, aes(x = day, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point(size = 3) +
  labs(
    x = "Days Since Tagging",
    y = "Cumulative Survival Probability"
  ) +
  ggsidekick::theme_sleek()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "cum_phi_t.png"), 
    height = 4, width = 5, res = 250, units = "in")
cum_phi_t
dev.off()


## project year random effects
draws_phi_yp <- subset_draws(
  draws, 
  variables = c("alpha_phi", "alpha_yr_proj_phi")
)


n_yr_proj <- stan_data$n_yr_proj

phi_calcs_yp <- matrix(NA, nrow = nrow(draws_phi_yp), ncol = n_yr_proj)
for (i in 1:n_yr_proj) {
  col_name <- paste0("alpha_yr_proj_phi[", i, "]")
  logit_phi <- draws_phi_yp[, col_name]
  phi_calcs_yp[, i] <- logit_phi#plogis(logit_phi)
  # phi_calcs_yp[, i] <- draws_phi_yp[, col_name]
}

phi_summary_yp <- data.frame(
  yr_proj = 1:n_yr_proj
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA
  ) %>% 
  left_join(., yp_key, by = "yr_proj")

for (i in 1:nrow(phi_summary_yp)) {
  phi_summary_yp$median[i] <- median(phi_calcs_yp[, i])
  phi_summary_yp$lower_90[i] <- quantile(phi_calcs_yp[, i], 0.05)
  phi_summary_yp$upper_90[i] <- quantile(phi_calcs_yp[, i], 0.95)
}

phi_yp_logit <- ggplot(phi_summary_yp, aes(x = as.factor(year), y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point() +
  labs(
    x = "Year",
    y = "Survival Probability",
  ) +
  facet_wrap(~project, scales = "free_x") +
  ggsidekick::theme_sleek()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "logit_phi_yp.png"), 
    height = 4, width = 5, res = 250, units = "in")
phi_yp_logit
dev.off()


## size effects 
draws_phi_fl <- subset_draws(
  draws, 
  variables = c("alpha_phi", "beta_fl_phi")
)


alpha_phi_draws <- as.vector(draws_phi_fl[, "alpha_phi"])
beta_fl_draws <- as.vector(draws_phi_fl[ , "beta_fl_phi"])
new_fl_seq <- seq(-2.3, 2.4, length = 100)

phi_calcs_fl <- matrix(NA, nrow = nrow(draws_phi_fl), ncol = length(new_fl_seq))
for (i in seq_along(new_fl_seq)) {
  logit_phi <- alpha_phi_draws + beta_fl_draws * new_fl_seq[i]
  phi_calcs_fl[, i] <- plogis(logit_phi)
}

phi_summary_fl <- data.frame(
  fl_z = new_fl_seq
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA,
    fl = (fl_z * sd(det_dat$fl)) + mean(det_dat$fl)
  ) 

for (i in 1:nrow(phi_summary_fl)) {
  phi_summary_fl$median[i] <- median(phi_calcs_fl[, i])
  phi_summary_fl$lower_90[i] <- quantile(phi_calcs_fl[, i], 0.05)
  phi_summary_fl$upper_90[i] <- quantile(phi_calcs_fl[, i], 0.95)
}

phi_fl <- ggplot(phi_summary_fl, aes(x = fl, y = median)) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90), alpha = 0.3) +
  geom_line() +
  labs(
    x = "Fork Length",
    y = "Survival Probability",
  ) +
  ggsidekick::theme_sleek()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "phi_fl.png"), 
    height = 4, width = 5, res = 250, units = "in")
phi_fl
dev.off()



## date effects 
draws_phi_day <- subset_draws(
  draws, 
  variables = c("alpha_phi", "beta_date_phi")
)

alpha_phi_draws <- as.vector(draws_phi_day[, "alpha_phi"])
beta_day_draws <- as.vector(draws_phi_day[ , "beta_date_phi"])
new_day_seq <- seq(-2.3, 3.05, length = 100)

phi_calcs_day <- matrix(
  NA, nrow = nrow(draws_phi_day), ncol = length(new_day_seq)
  )
for (i in seq_along(new_day_seq)) {
  logit_phi <- alpha_phi_draws + beta_day_draws * new_day_seq[i]
  phi_calcs_day[, i] <- plogis(logit_phi)
}

phi_summary_day <- data.frame(
  day_z = new_day_seq
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA,
    yday = (day_z * sd(det_dat$yday)) + mean(det_dat$yday)
  ) 

for (i in 1:nrow(phi_summary_day)) {
  phi_summary_day$median[i] <- median(phi_calcs_day[, i])
  phi_summary_day$lower_90[i] <- quantile(phi_calcs_day[, i], 0.05)
  phi_summary_day$upper_90[i] <- quantile(phi_calcs_day[, i], 0.95)
}

phi_date <- ggplot(phi_summary_day, aes(x = yday, y = median)) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90), alpha = 0.3) +
  geom_line() +
  labs(
    x = "Tagging Day",
    y = "Survival Probability",
  ) +
  ggsidekick::theme_sleek()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "phi_date.png"), 
    height = 4, width = 5, res = 250, units = "in")
phi_date
dev.off()


## injury effects
draws_phi_injury <- subset_draws(
  draws, 
  variables = c("alpha_phi", "beta_hook_injury_phi", "beta_hndl_injury_phi",
                "delta")
)

alpha_phi_draws <- as.vector(draws_phi_injury[, "alpha_phi"])
beta_hook_injury_draws <- as.vector(draws_phi_injury[, "beta_hook_injury_phi"])
beta_hndl_injury_draws <- as.vector(draws_phi_injury[, "beta_hndl_injury_phi"])
n_injury <- stan_data$n_injury
delta_draws <- draws_phi_injury[, grepl("delta\\[", colnames(draws_phi_injury))]

# Calculate cumulative injury effect for each injury level
# Recreate delta_inj transformation: delta_inj = append_row(0, delta)
# NOTE: assumed to be shared between hook/hndl
n_draws <- nrow(draws_phi_injury)
phi_calcs_hndl_injury <- matrix(NA, nrow = n_draws, ncol = n_injury)
phi_calcs_hook_injury <- matrix(NA, nrow = n_draws, ncol = n_injury)
phi_calcs_injury <- matrix(NA, nrow = n_draws, ncol = n_injury)

for (inj in 1:n_injury) {
  if (inj == 1) {
    # First injury level: cumsum = 0
    cum_delta <- rep(0, n_draws)
  } else {
    # Subsequent levels: cumsum of delta[1] through delta[inj-1]
    cum_delta <- rowSums(as.matrix(delta_draws[, 1:(inj - 1), drop = FALSE]))
  }
  
  logit_hndl_phi <- alpha_phi_draws + beta_hndl_injury_draws * cum_delta
  phi_calcs_hndl_injury[, inj] <- plogis(logit_hndl_phi)
  
  logit_hook_phi <- alpha_phi_draws + beta_hook_injury_draws * cum_delta
  phi_calcs_hook_injury[, inj] <- plogis(logit_hook_phi)
  
  # total additive injury effect
  logit_phi <- alpha_phi_draws + beta_hook_injury_draws * cum_delta +
    beta_hndl_injury_draws * cum_delta
  phi_calcs_injury[, inj] <- plogis(logit_phi)
}

# Summarize across injury levels
phi_summary_injury <- data.frame(
  injury_level = 1:n_injury
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA,
    injury_label = factor(
      as.factor(injury_level),
      labels = c("Negligble", "Minor", "Moderate", "Severe")
    )
  )

for (i in 1:n_injury) {
  phi_summary_injury$hook_median[i] <- median(phi_calcs_hook_injury[, i])
  phi_summary_injury$hook_lower_90[i] <- quantile(phi_calcs_hook_injury[, i], 0.05)
  phi_summary_injury$hook_upper_90[i] <- quantile(phi_calcs_hook_injury[, i], 0.95)
  phi_summary_injury$hndl_median[i] <- median(phi_calcs_hndl_injury[, i])
  phi_summary_injury$hndl_lower_90[i] <- quantile(phi_calcs_hndl_injury[, i], 0.05)
  phi_summary_injury$hndl_upper_90[i] <- quantile(phi_calcs_hndl_injury[, i], 0.95)
  phi_summary_injury$total_median[i] <- median(phi_calcs_injury[, i])
  phi_summary_injury$total_lower_90[i] <- quantile(phi_calcs_injury[, i], 0.05)
  phi_summary_injury$total_upper_90[i] <- quantile(phi_calcs_injury[, i], 0.95)
}

phi_summary_inj_long <- phi_summary_injury %>% 
  pivot_longer(
    cols = -c(injury_level, injury_label),
    names_to = c("source", ".value"),
    names_pattern = "^(.+)_(median|lower_90|upper_90)$"
  ) %>% 
  filter(
    !is.na(source)
  )

phi_injury <- ggplot(phi_summary_inj_long, aes(x = injury_label, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point() +
  labs(
    x = "Injury Level",
    y = "Survival Probability"
  ) +
  ggsidekick::theme_sleek() +
  facet_wrap(~source)

png(here::here("figs", paste("cjs_", file_name, sep = ""), "phi_injury_average.png"), 
    height = 4, width = 7.5, res = 250, units = "in")
phi_injury
dev.off()


# how does delta change across levels?
cum_delta_summary <- data.frame(
  injury_level = 1:n_injury,
  median = NA,
  lower_90 = NA,
  upper_90 = NA
)

for (inj in 1:n_injury) {
  if (inj == 1) {
    cum_delta_summary$median[inj] <- 0
    cum_delta_summary$lower_90[inj] <- 0
    cum_delta_summary$upper_90[inj] <- 0
  } else {
    cum_delta <- rowSums(as.matrix(delta_draws[, 1:(inj - 1), drop = FALSE]))
    cum_delta_summary$median[inj] <- median(cum_delta)
    cum_delta_summary$lower_90[inj] <- quantile(cum_delta, 0.05)
    cum_delta_summary$upper_90[inj] <- quantile(cum_delta, 0.95)
  }
}

phi_delta <- ggplot(cum_delta_summary, aes(x = injury_level, y = median)) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90), alpha = 0.3) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  labs(
    x = "Injury Level",
    y = "Cumulative Delta (Injury Severity Score)"
  ) +
  ggsidekick::theme_sleek()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "phi_injury_delta.png"), 
    height = 4, width = 5, res = 250, units = "in")
phi_delta
dev.off()


## EXIT PROBABILITY ------------------------------------------------------------

# how does exit probability vary among events
draws_psi <- subset_draws(
  draws, 
  variables = c("alpha_psi", #"beta_t_psi",
                "alpha_t_psi")
)


alpha_psi_draws <- as.vector(draws_psi[, "alpha_psi"])
# beta_t_psi_draws <- as.vector(draws_psi[, "beta_t_psi"])

# Extract time-specific random effects
n_occ_minus_1 <- stan_data$n_occasions - 1
alpha_t_psi_draws <- draws_psi[, grepl("alpha_t_psi\\[", colnames(draws_psi))]

# Calculate t_index (centered time index from transformed data)
# t_index <- 1:n_occ_minus_1 - (n_occ_minus_1 + 1) / 2.0

# Calculate exit probability for each time period
n_draws <- nrow(draws_psi)
psi_calcs <- matrix(NA, nrow = n_draws, ncol = n_occ_minus_1)

for (t in 1:n_occ_minus_1) {
  logit_psi <- alpha_psi_draws + 
    alpha_t_psi_draws[, t] #+
    # beta_t_psi_draws * t_index[t]
  psi_calcs[, t] <- plogis(logit_psi)
}

# Summarize across detection events
psi_summary <- data.frame(
  interval = 1:n_occ_minus_1,
  occasion = 2:(n_occ_minus_1 + 1)  # Exit happens between occasions
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA
  )

for (i in 1:n_occ_minus_1) {
  psi_summary$median[i] <- median(psi_calcs[, i])
  psi_summary$lower_90[i] <- quantile(psi_calcs[, i], 0.05)
  psi_summary$upper_90[i] <- quantile(psi_calcs[, i], 0.95)
}

psi_summary$occasion <- factor(
  psi_summary$occasion,
  labels = c(det_colnames[-1])
)

psi_t <- ggplot(psi_summary, aes(x = occasion, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point() +
  labs(
    x = "Detection Occasion",
    y = "Exit Probability"
    ) +
  ggsidekick::theme_sleek() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


## stock group effects
# how does exit probability vary among events
draws_psi_sg <- subset_draws(
  draws, 
  variables = c("alpha_psi", "beta_sg_terminal_psi")
)

alpha_psi_draws <- as.vector(draws_psi_sg[, "alpha_psi"])
beta_sg_psi_draws <- as.vector(draws_psi_sg[, "beta_sg_terminal_psi"])

psi_calcs_sg <- matrix(NA, nrow = n_draws, ncol = 2)
psi_calcs_sg[, 1] <- plogis(alpha_psi_draws)
psi_calcs_sg[, 2] <- plogis(alpha_psi_draws + beta_sg_psi_draws)

psi_summary_sg <- data.frame(
  sg_terminal_det = c("low", "high") 
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA
  )

for (i in 1:2) {
  psi_summary_sg$median[i] <- median(psi_calcs_sg[, i])
  psi_summary_sg$lower_90[i] <- quantile(psi_calcs_sg[, i], 0.05)
  psi_summary_sg$upper_90[i] <- quantile(psi_calcs_sg[, i], 0.95)
}

psi_sg_beta <- ggplot(psi_summary_sg, aes(x = sg_terminal_det, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point() +
  labs(
    x = "Detection Occasion",
    y = "Stock Group Terminal Detection Probability"
  ) +
  ggsidekick::theme_sleek()



## date effects 
draws_psi_day <- subset_draws(
  draws, 
  variables = c("alpha_psi", "beta_date_psi")
)

alpha_psi_draws <- as.vector(draws_psi_day[, "alpha_psi"])
beta_day_draws <- as.vector(draws_psi_day[ , "beta_date_psi"])
new_day_seq <- seq(-2.3, 3.05, length = 100)

psi_calcs_day <- matrix(
  NA, nrow = nrow(draws_psi_day), ncol = length(new_day_seq)
)
for (i in seq_along(new_day_seq)) {
  logit_psi <- alpha_psi_draws + beta_day_draws * new_day_seq[i]
  psi_calcs_day[, i] <- plogis(logit_psi)
}

psi_summary_day <- data.frame(
  day_z = new_day_seq
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA,
    yday = (day_z * sd(det_dat$yday)) + mean(det_dat$yday)
  ) 

for (i in 1:nrow(psi_summary_day)) {
  psi_summary_day$median[i] <- median(psi_calcs_day[, i])
  psi_summary_day$lower_90[i] <- quantile(psi_calcs_day[, i], 0.05)
  psi_summary_day$upper_90[i] <- quantile(psi_calcs_day[, i], 0.95)
}

psi_day <- ggplot(psi_summary_day, aes(x = yday, y = median)) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90), alpha = 0.3) +
  geom_line() +
  labs(
    x = "Tagging Day",
    y = "Exit Probability",
  ) +
  ggsidekick::theme_sleek()


## project year random effects
draws_psi_yp <- subset_draws(
  draws, 
  variables = c("alpha_psi", "alpha_yr_proj_psi")
)
alpha_psi_draws <- as.vector(draws_psi_yp[, "alpha_psi"])
n_yr_proj <- stan_data$n_yr_proj

psi_calcs_yp <- matrix(NA, nrow = nrow(draws_psi_yp), ncol = n_yr_proj)
for (i in 1:n_yr_proj) {
  col_name <- paste0("alpha_yr_proj_psi[", i, "]")
  logit_psi <- draws_psi_yp[, col_name] + alpha_psi_draws
  psi_calcs_yp[, i] <- plogis(logit_psi)
}

psi_summary_yp <- data.frame(
  yr_proj = 1:n_yr_proj
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA
  ) %>% 
  left_join(., yp_key, by = "yr_proj")

for (i in 1:nrow(psi_summary_yp)) {
  psi_summary_yp$median[i] <- median(psi_calcs_yp[, i])
  psi_summary_yp$lower_90[i] <- quantile(psi_calcs_yp[, i], 0.05)
  psi_summary_yp$upper_90[i] <- quantile(psi_calcs_yp[, i], 0.95)
}

psi_yp <- ggplot(psi_summary_yp, aes(x = as.factor(year), y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point() +
  labs(
    x = "Year",
    y = "Exit Probability",
  ) +
  facet_wrap(~project, scales = "free_x") +
  ggsidekick::theme_sleek()


png(here::here("figs", paste("cjs_", file_name, sep = ""), "psi_t.png"), 
    height = 4, width = 5, res = 250, units = "in")
psi_t
dev.off()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "psi_sg_beta.png"), 
    height = 4, width = 5, res = 250, units = "in")
psi_sg_beta
dev.off()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "psi_day.png"), 
    height = 4, width = 5, res = 250, units = "in")
psi_day
dev.off()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "psi_yp.png"), 
    height = 4, width = 5, res = 250, units = "in")
psi_yp
dev.off()


## Exit probability for final interval, all year/project groups, sg_terminal = low
draws_psi_final <- subset_draws(
  draws, 
  variables = c("alpha_psi", "alpha_t_psi", "alpha_yr_proj_psi")
)

alpha_psi_draws   <- as.vector(draws_psi_final[, "alpha_psi"])
# Final interval index = n_occ_minus_1 (last interval)
t_final           <- n_occ_minus_1
alpha_t_final_col <- paste0("alpha_t_psi[", t_final, "]")
alpha_t_final_draws <- as.vector(draws_psi_final[, alpha_t_final_col])

n_yr_proj <- stan_data$n_yr_proj

psi_calcs_final <- matrix(NA, nrow = nrow(draws_psi_final), ncol = n_yr_proj)
for (i in 1:n_yr_proj) {
  col_name <- paste0("alpha_yr_proj_psi[", i, "]")
  logit_psi <- alpha_psi_draws +
    alpha_t_final_draws +               # final interval time deviation
    as.vector(draws_psi_final[, col_name])  # yr_proj random effect
  # sg_terminal = low: beta_sg_terminal_psi contribution omitted (= 0)
  psi_calcs_final[, i] <- boot::inv.logit(logit_psi)
}

psi_summary_final <- data.frame(yr_proj = 1:n_yr_proj) %>%
  mutate(
    median    = NA,
    lower_90  = NA,
    upper_90  = NA
  ) %>%
  left_join(yp_key, by = "yr_proj")

for (i in 1:n_yr_proj) {
  psi_summary_final$median[i]   <- median(psi_calcs_final[, i])
  psi_summary_final$lower_90[i] <- quantile(psi_calcs_final[, i], 0.05)
  psi_summary_final$upper_90[i] <- quantile(psi_calcs_final[, i], 0.95)
}

ggplot(
  psi_summary_final, 
  aes(x = as.factor(year), y = median)
) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point() +
  labs(
    x = "Year",
    y = "Exit Probability (final interval, sg_terminal = low)"
  ) +
  facet_wrap(~project, scales = "free_x") +
  ggsidekick::theme_sleek()



# AMONG GROUP VARIABILITY ------------------------------------------------------

## i.e. sigmas for all parameters
sigma_draws <- fit$draws(variables = c("sigma_alpha_t_phi", 
                                       "sigma_alpha_yr_proj_phi",
                                       "sigma_alpha_t_psi",
                                       "sigma_alpha_yr_proj_psi",
                                       "sigma_alpha_yr_proj_t_p"),
                         format = "draws_df")


sigma_long_post <- sigma_draws %>%
  select(starts_with("sigma")) %>%
  pivot_longer(
    cols = everything(),
    names_to = "parameter",
    values_to = "value"
  ) %>%
  mutate(
    # Create cleaner labels
    param_label = case_when(
      parameter == "sigma_alpha_t_phi" ~ "Interval (phi)",
      parameter == "sigma_alpha_yr_proj_phi" ~ "Project-Year (phi)",
      parameter == "sigma_alpha_t_psi" ~ "Interval (psi)",
      parameter == "sigma_alpha_yr_proj_psi" ~ "Project-Year (psi)",
      parameter == "sigma_alpha_yr_proj_t_p" ~ "Project-Year x Interval (p)"
    ),
    param_type = case_when(
      str_detect(parameter, "phi") ~ "Survival (phi)",
      str_detect(parameter, "psi") ~ "Exit (psi)",
      str_detect(parameter, "p$") ~ "Detection (p)"
    ),
    distribution = "Posterior"
  )

# include prior for context
prior_samples <- data.frame(
  sigma_alpha_t_phi = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_yr_proj_phi = rexp(nrow(sigma_draws), rate = 2),
  sigma_alpha_t_psi = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_yr_proj_psi = rexp(nrow(sigma_draws), rate = 2),
  sigma_alpha_yr_proj_t_p = rexp(nrow(sigma_draws), rate = 1)
)

sigma_long_prior <- prior_samples %>%
  pivot_longer(
    cols = everything(),
    names_to = "parameter",
    values_to = "value"
  ) %>%
  mutate(
    param_label = case_when(
      parameter == "sigma_alpha_t_phi" ~ "Interval (phi)",
      parameter == "sigma_alpha_yr_proj_phi" ~ "Project-Year (phi)",
      parameter == "sigma_alpha_t_psi" ~ "Interval (psi)",
      parameter == "sigma_alpha_yr_proj_psi" ~ "Project-Year (psi)",
      parameter == "sigma_alpha_yr_proj_t_p" ~ "Project-Year x Interval (p)"
    ),
    param_type = case_when(
      str_detect(parameter, "phi") ~ "Survival (phi)",
      str_detect(parameter, "psi") ~ "Exit (psi)",
      str_detect(parameter, "p$") ~ "Detection (p)"
    ),
    distribution = "Prior"
  )

# Combine
sigma_combined <- bind_rows(sigma_long_post, sigma_long_prior)

sigma <- ggplot(sigma_combined, aes(x = value, fill = distribution, 
                                    color = distribution)) +
  geom_density(alpha = 0.4, linewidth = 1) +
  facet_wrap(~ param_label, ncol = 2) +
  labs(
    x = "Variance Parameter Value",
    y = "Density",
    fill = "Distribution",
    color = "Distribution"
  ) +
  scale_fill_manual(values = c("Prior" = "gray50", "Posterior" = "#E69F00"),
                    labels = c("Prior", "Posterior")) +
  scale_color_manual(values = c("Prior" = "gray30", "Posterior" = "#D55E00"),
                     labels = c("Prior", "Posterior")) +
  ggsidekick::theme_sleek() +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "bottom"
  )

png(here::here("figs", paste("cjs_", file_name, sep = ""), "sigma.png"), 
    height = 4, width = 5, res = 250, units = "in")
sigma
dev.off()
