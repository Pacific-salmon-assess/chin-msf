### CJS Model Fit
## Apr 27, 2026
## Evaluate impact of only modeling injured fish; refit model adapted from 
## cjs_fit_all (dropping injury effects) to estimate cumulative survival of 
## and ensure injury scores are being qualitatively recovered


library(tidyverse)
library(cmdstanr)
library(posterior)


det_mat_list <- readRDS(
  here::here(
    "data", "detections_matrix_list.rds"
  )
)


## import biological data
det_mat <- det_mat_list$det_mat_25 
det_dat <- det_mat %>% 
  # for now exclude Bamfield due to missing detections
  filter(
    !project %in% c("cr-bam"),
    hndl_inj > 1 | hook_inj > 1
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
  sg_terminal = det_dat$sg_terminal + 1
)


# set up dirs
mod_name <- "v3.6b"
file_name <- "v3.6_25day_injured"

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
interval_days <- c(0, 1, 4, 5, 5, 5, 5)  # Days at each occasion
days_elapsed <- cumsum(interval_days)     # Cumulative days: 0, 1, 6, 11, 16, 21, 26
# for 50 day matrix
# interval_days <- c(0, 1, 4, 5, 10, 10, 10, 10)  # Days at each occasion
# days_elapsed <- cumsum(interval_days)     # Cumulative days: 0, 1, 6, 11, 16, 21, 26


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
