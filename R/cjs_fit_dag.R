### CJS Model Fit
## Jan 14, 2026
## Fit relatively simple CJS model outside causal inference framework
## Adapt cjs_fit_all to include causal inference framework and submodels


library(tidyverse)
library(cmdstanr)
library(posterior)


det_mat_list <- readRDS(
  here::here(
    "data", "detections_matrix_list.rds"
  )
)


## import biological data
det_dat_list <- purrr::map(det_mat_list,
  function (x) {
    x %>% 
      filter(
        !project %in% c("cr-jdf")
      ) %>%
      droplevels() %>% 
      mutate(
        project = ifelse(project == "cr", "cr-di", project) %>% 
          as.factor(),
        year_project = paste(year, project, sep = "_") %>% 
          as.factor(),
        net_use_n = as.numeric(as.factor(net_use)) - 1,
        hook_gap_z = scale(hook_gap) %>% 
          as.numeric(),
        yday_z = scale(yday) %>%
          as.numeric(),
        fl_z = scale(fl) %>% 
          as.numeric(),
        project_n = as.numeric(project),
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
      ) %>% 
      # add within project hook gap and net use for mundlak decomp
      group_by(
        project
      ) %>% 
      mutate(
        project_mean_hook_gap = mean(hook_gap_z),
        project_mean_net_use = mean(net_use_n)
      ) %>% 
      ungroup() %>% 
      mutate(
        hook_gap_within = hook_gap_z - project_mean_hook_gap,
        net_use_within = net_use_n - project_mean_net_use
      ) 
  }
)
names(det_dat_list) <- names(det_mat_list)


# focus on 25 day 
det_dat <- det_dat_list$det_mat_25


# label keys
yp_key <- det_dat %>% 
  select(year, project, project_n, year_project, yr_proj = year_project_n) %>% 
  arrange(year, project) %>% 
  distinct() %>% 
  mutate(
    project_label = case_when(
      project == "cr-di" ~ "Discovery\nIslands",
      project == "cr-bam" ~ "Barkley\nSound",
      project == "cr-bute" ~ "Bute\nInlet",
      project == "msf" ~ "Eastern\nJuan de Fuca",
      project == "cr-psc" ~ "Central\nJuan de Fuca"
    ),
    year_project_label = paste(project_label, year, sep = "\n")
  ) %>% 
  mutate(
    project_label = factor(
      project_label,
      levels = c("Discovery\nIslands", "Barkley\nSound", "Bute\nInlet",
                 "Eastern\nJuan de Fuca", "Central\nJuan de Fuca")),
    year_project_label = fct_reorder(
      as.factor(year_project_label),
      as.numeric(project_label)
    )
  )



# identify detection timestamp columns (variable based on input matrix) and
# clean for use as factor levels
det_colnames_list <- purrr::map(
  det_mat_list, 
  ~ colnames(.x) %>% 
    grep("^det_", x = ., value = TRUE) %>% 
    sub("^det_", "", x = .)
)
det_colnames <- det_colnames_list[[2]]

det_dat_long <- det_dat %>% 
  pivot_longer(
    cols = starts_with("det_"), names_to = "interval", values_to = "obs",
    names_prefix = "det_"
    ) %>% 
  mutate(
    interval = factor(
      interval,
      levels = det_colnames_list[[2]]
    ),
    interval_n = as.numeric(interval)
  ) 
# 
# ggplot(det_dat_long, aes(x = interval, fill = as.factor(obs))) +
#   geom_bar(position = "fill") +
#   facet_wrap(~ project) +
#   scale_y_continuous(labels = scales::percent) +
#   theme_minimal() +
#   theme(
#     axis.text.x = element_text(
#       angle = 45,
#       hjust = 1
#     )
#   )
# 
# ggplot(det_dat, aes(x = project, fill = as.factor(hook_inj))) +
#   geom_bar(position = "fill") +
#   scale_y_continuous(labels = scales::percent) +
#   theme_minimal() +
#   theme(
#     axis.text.x = element_text(
#       angle = 45,
#       hjust = 1
#     )
#   )
# 
# ggplot(det_dat, aes(x = project, fill = as.factor(hndl_inj))) +
#   geom_bar(position = "fill") +
#   scale_y_continuous(labels = scales::percent) +
#   theme_minimal() +
#   theme(
#     axis.text.x = element_text(
#       angle = 45,
#       hjust = 1
#     )
#   )


## MODEL FIT -------------------------------------------------------------------

file_names <- paste("v4.7", c("15day", "25day", "50day"), sep = "_") #v4.6_25day

fit_foo <- function(det_dat, mod_name = "v4.7") {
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
    n_proj = length(unique(det_dat$project_n)),
    proj = det_dat$project_n,
    tag_date_z = det_dat$yday_z,
    hook_gap_within = det_dat$hook_gap_within,
    project_mean_hook_gap = det_dat$project_mean_hook_gap,
    net_use_within = det_dat$net_use_within,
    project_mean_net_use = det_dat$project_mean_net_use,
    fl_z = det_dat$fl_z,
    n_injury = length(unique(det_dat$hook_inj)),
    hook_injury = det_dat$hook_inj + 1,
    hndl_injury = det_dat$hndl_inj + 1,
    alpha_injury = c(2, 3), # data informed asymmetric prior but only weakly informative
    sg_terminal = det_dat$sg_terminal + 1
  )

  model_file <- here::here(
    "stan", paste("msf-cjs-", mod_name, ".stan", sep = "")
  )
  mod <- cmdstan_model(model_file)

  fit <- mod$sample(
    data = stan_data,
    chains = 6,
    parallel_chains = 6,
    iter_warmup = 500,
    iter_sampling = 1500,
    seed = 123
  )

  return(fit)
}

fit_15day <- fit_foo(det_dat_list$det_mat_15, mod_name = "v4.7")
fit_25day <- fit_foo(det_dat_list$det_mat_25, mod_name = "v4.7")
fit_50day <- fit_foo(det_dat_list$det_mat_50, mod_name = "v4.7")

draws <- fit_25day$draws(format = "draws_matrix")

# save draws
fit_list <- list(fit_15day, fit_25day, fit_50day)
purrr::map2(
  fit_list[1:3], file_names[1:3],
  function (x, y) {
    draws <- x$draws(format = "draws_matrix")
    saveRDS(draws,
            here::here("data", "model_fits",
                       paste("draws_", y, ".rds", sep = "")))
  }
)

# check n_eff/rhat
summary_all <- fit_25day$summary()
summary_all %>% 
  filter(ess_bulk < 1000 | ess_tail < 1000 | rhat > 1.01) %>% 
  print(n = Inf)
#alpha_p currently ahs 750 bulk, all others pass


# focal model
file_name <- file_names[2]
draws <- readRDS(here::here("data", "model_fits", 
                            paste("draws_", file_name, ".rds", sep = "")))


n_yr_proj <- length(unique(det_dat$year_project_n))
n_occ_minus_1 <- length(det_colnames) - 1

fig_dir <- here::here("figs", paste0("cjs_", file_name))
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)


occasion_key <- data.frame(
 occasion_f = factor(c("1", "5", "10", "15", "20", "25", ">25"),
                        levels = c("1", "5", "10", "15", "20", "25", ">25"))
) %>% 
  mutate(
    occasion = ifelse(
      occasion_f == ">25", "past_day25", paste("day", occasion_f, sep = "")
    ) 
  )


## HELPER FUNCTIONS ------------------------------------------------------------

ord_logistic_probs <- function(mu, cuts) {
  cum_p <- c(plogis(cuts - mu), 1)
  diff(c(0, cum_p))
}


# Reference: direct effects only
interval_phi <- function(draws_in, det_dat_in,
                         fl = 0, date_z = 0, hook_eff, hndl_eff) {
  n_occ_minus_1 <- det_dat_in %>% 
    select(starts_with("det_")) %>% 
    ncol() - 1
  
  alpha_phi_draws <- as.vector(draws_in[, "alpha_phi"])
  alpha_t_phi_draws <- as.matrix(
    draws_in[, paste0("alpha_t_phi[", seq_len(n_occ_minus_1), "]")])
  beta_date_phi_draws <- as.vector(draws_in[, "beta_date_phi"])
  beta_fl_phi_draws <- as.vector(draws_in[, "beta_fl_phi"])
  beta_hook_inj_draws <- as.vector(draws_in[, "beta_hook_injury_phi"])
  beta_hndl_inj_draws <- as.vector(draws_in[, "beta_hndl_injury_phi"])
  
  phi_mat <- matrix(NA, nrow = n_draws, ncol = n_occ_minus_1)
  for (t in seq_len(n_occ_minus_1)) {
    phi_mat[, t] <- plogis(
      alpha_phi_draws +
        alpha_t_phi_draws[, t] +
        beta_date_phi_draws * date_z +
        beta_fl_phi_draws * fl +
        beta_hook_inj_draws * hook_eff +
        beta_hndl_inj_draws * hndl_eff
    )
  }
  phi_mat
}

# General implied-injury function: jointly marginalises over
# hook and handling injury given fl, date, net use, and hook gap.
interval_phi_implied <- function(draws_in, det_dat_in,
                                 fl = 0, date_z = 0, net_val = 0,
                                 hooksize_z = 0) {
  
  n_occ_minus_1 <- det_dat_in %>% 
    select(starts_with("det_")) %>% 
    ncol() - 1
  n_draws <- nrow(draws_in)
  n_injury <- length(unique(det_dat_in$hook_inj))
  
  beta_date_hook_draws <- as.vector(draws_in[, "beta_date_hook"])
  beta_date_hndl_draws <- as.vector(draws_in[, "beta_date_hndl"])
  beta_fl_hook_draws <- as.vector(draws_in[, "beta_fl_hook"])
  beta_fl_hndl_draws <- as.vector(draws_in[, "beta_fl_hndl"])
  beta_hooksize_hook_draws <- as.vector(draws_in[, "beta_gap_hook_within"])    # hook gap main effect on hook injury
  beta_fl_hooksize_hook_draws <- as.vector(draws_in[, "beta_int_hook"]) # FL x hook gap interaction
  beta_net_hndl_draws <- as.vector(draws_in[, "beta_net_hndl_within"]) # net_use effect on handling injury
  c_hook_draws <- as.matrix(
    draws_in[, paste0("c_hook[", seq_len(n_injury - 1), "]")]
  )
  c_hndl_draws <- as.matrix(
    draws_in[, paste0("c_hndl[", seq_len(n_injury - 1), "]")]
  )
  
  alpha_phi_draws <- as.vector(draws_in[, "alpha_phi"])
  alpha_t_phi_draws <- as.matrix(
    draws_in[, paste0("alpha_t_phi[", seq_len(n_occ_minus_1), "]")])
  beta_date_phi_draws <- as.vector(draws_in[, "beta_date_phi"])
  beta_fl_phi_draws <- as.vector(draws_in[, "beta_fl_phi"])
  beta_hook_inj_draws <- as.vector(draws_in[, "beta_hook_injury_phi"])
  beta_hndl_inj_draws <- as.vector(draws_in[, "beta_hndl_injury_phi"])
  
  cum_delta_draws <- matrix(0, nrow = n_draws, ncol = n_injury)
  
  delta_draws <- as.matrix(
    draws_in[, paste0("delta[", seq_len(n_injury - 1), "]")]
  )
  
  for (k in 2:n_injury) {
    cum_delta_draws[, k] <- rowSums(delta_draws[, seq_len(k - 1), drop = FALSE])
  }
  
  phi_mat <- matrix(0, nrow = n_draws, ncol = n_occ_minus_1)
  for (d in seq_len(n_draws)) {
    p_hook <- ord_logistic_probs(
      beta_date_hook_draws[d] * date_z +
        beta_fl_hook_draws[d] * fl +
        beta_hooksize_hook_draws[d] * hooksize_z +
        beta_fl_hooksize_hook_draws[d] * hooksize_z * fl,
      c_hook_draws[d, ]
    )
    p_hndl <- ord_logistic_probs(
      beta_date_hndl_draws[d] * date_z +
        beta_fl_hndl_draws[d] * fl +
        beta_net_hndl_draws[d] * net_val,
      c_hndl_draws[d, ]
    )
    for (h in seq_len(n_injury)) {
      for (j in seq_len(n_injury)) {
        w <- p_hook[h] * p_hndl[j]
        for (t in seq_len(n_occ_minus_1)) {
          phi_mat[d, t] <- phi_mat[d, t] + w * plogis(
            alpha_phi_draws[d] +
              alpha_t_phi_draws[d, t] +
              beta_date_phi_draws[d] * date_z +
              beta_fl_phi_draws[d] * fl +
              beta_hook_inj_draws[d] * cum_delta_draws[d, h] +
              beta_hndl_inj_draws[d] * cum_delta_draws[d, j]
          )
        }
      }
    }
  }
  phi_mat
}

# Collapse interval-wise phi to a single point + 90% interval
# at the penultimate occasion (excludes final interval, where
# phi is confounded with p)
cum_surv_penultimate <- function(phi_mat, label = NULL, summarize = TRUE) {
  cum_mat <- cbind(
    rep(1, n_draws),
    t(apply(phi_mat, 1, cumprod))
  )
  penultimate_col <- ncol(cum_mat) - 1
  penultimate_draws <- cum_mat[, penultimate_col] 
  if (summarize == TRUE) {
    data.frame(
      label = label,
      median = median(penultimate_draws),
      lower_90 = quantile(penultimate_draws, probs = 0.05),
      upper_90 = quantile(penultimate_draws, probs = 0.95)
    )
  } else if (summarize == FALSE) {
    penultimate_draws
  }
}

cum_surv_difference <- function(phi_mat1, phi_mat2, label = NULL) {
  cs1 <- cum_surv_penultimate(phi_mat1, summarize = FALSE)
  cs2 <- cum_surv_penultimate(phi_mat2, summarize = FALSE)
  
  cs_diff <- cs1 -  cs2
  
  data.frame(
    label = label,
    median = median(cs_diff),
    lower_90 = quantile(cs_diff, probs = 0.05),
    upper_90 = quantile(cs_diff, probs = 0.95)
  )
}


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


ppc_outcomes <- yrep_long %>%
  # this filter conditions on individuals that were actually observed and should
  # result in closer match between ppc and obs
  filter(obs != 3, obs != -1, y_rep != -1) %>%
  # this filter generates data independent of which individuals were actually
  # observed (i.e. does model create reasonable data)
  # filter(y_rep != -1) %>%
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
  filter(interval_n != 1)  %>% 
  left_join(., yp_key %>% select(year, year_project, year_project_label),
            by = "year_project") %>% 
  mutate(
    interval_f = factor(
      interval_n,
      labels = c(det_colnames[-1])
    )
  )

# Observed outcome rates
obs_outcomes <- det_dat_long %>%
  filter(obs != 3, obs != -1) %>%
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
  filter(interval_n != 1) %>% 
  left_join(., yp_key %>% select(year, year_project, year_project_label),
            by = "year_project") %>% 
  mutate(
    interval_f = factor(
      interval_n,
      labels = c(det_colnames[-1])
    )
  )

ppc_out <- ggplot(ppc_outcomes %>% 
                    filter(!outcome_type == "any_detection"),
                  aes(x = as.factor(interval_f))) +
  geom_pointrange(aes(y = med, ymin = lo, ymax = hi)) +
  geom_point(
    data = obs_outcomes %>% 
      filter(!outcome_type == "any_detection"),
    aes(y = rate),
    color = "red",
    alpha = 0.6
  ) +
  facet_grid(year_project_label ~ outcome_type, 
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
  ggsidekick::theme_sleek() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


png(here::here("figs", 
               paste("cjs_", file_name, sep = ""), "ppc_out.png"), 
    height = 8.5, width = 5.5, res = 250, units = "in")
ppc_out
dev.off()


# check whether biases in cr-jdf are a result of sparsity in final intervals
det_dat_long %>%
  # filter(interval_n == "8") %>%   # exclude masked & release occasion
  filter(grepl("cr-bam", year_project)) %>% 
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
ppc_outcomes_counts <- yrep_long %>%
  filter(str_detect(year_project, "cr-bam"),
         obs != -1, obs != 3) %>%   # condition on observed at-risk pool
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
      filter(str_detect(year_project, "cr-bam")) %>%
      group_by(year_project, interval_n) %>%
      summarise(n_exit_obs = sum(obs == 2), .groups = "drop"),
    by = c("year_project", "interval_n")
  )  %>% 
  filter(!interval_n == "1") %>% 
  left_join(., yp_key %>% select(year, year_project, project_label),
            by = "year_project") %>% 
  mutate(
    year_project_label = paste(project_label, year, sep = "\n"),
    interval_f = factor(
      interval_n,
      labels = c(det_colnames[-1])
    )
  )

ppc_counts <- ggplot(data = ppc_outcomes_counts, aes(x = interval_f)) +
  geom_pointrange(aes(y = med_exits, ymin = lo, ymax = hi)) +
  geom_point(aes(y = n_exit_obs), color = "red") +
  facet_wrap(~year_project_label) +
  labs(x = "Interval", y = "Number of Exits") +
  ggsidekick::theme_sleek() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


png(here::here("figs", 
               paste("cjs_", file_name, sep = ""), "ppc_counts_out.png"), 
    height = 3, width = 5.5, res = 250, units = "in")
ppc_counts
dev.off()


## DETECTION PROB POSTERIOR ----------------------------------------------------

draws_p <- subset_draws(draws, variable = c("alpha_p", "alpha_yr_proj_t_p"))


alpha_p_draws <- as.vector(draws_p[, "alpha_p"])

# Create matrix to store results
p_calcs <- array(NA, dim = c(nrow(draws_p), n_yr_proj, n_occ_minus_1))

for (j in 1:n_yr_proj) {
  for (t in 1:n_occ_minus_1) {
    col_name <- paste0("alpha_yr_proj_t_p[", j, ",", t, "]")
    p_calcs[, j, t] <- alpha_p_draws + draws_p[, col_name]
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
  left_join(., yp_key, by = "yr_proj") %>% 
  mutate(
    year_project_label2 = str_replace_all(year_project_label, "\n", " ")
  )

for (i in 1:nrow(p_summary)) {
  j <- p_summary$yr_proj[i]
  t <- p_summary$occasion[i] - 1  # Convert back to index
  
  p_summary$median[i] <- plogis(median(p_calcs[, j, t]))
  p_summary$lower_90[i] <- plogis(quantile(p_calcs[, j, t], 0.05))
  p_summary$upper_90[i] <- plogis(quantile(p_calcs[, j, t], 0.95))
}

p_summary$occasion <- factor(
  p_summary$occasion,
  labels = c(det_colnames[-1])
)

p_t <- ggplot(p_summary, aes(x = occasion, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point(aes(fill = project), shape = 21) +
  facet_wrap(
    ~ fct_reorder(
      as.factor(year_project_label2), as.numeric(year_project_label)
      )
    ) +
  labs(
    x = "Detection Occasion",
    y = "Detection Probability",
  ) +
  scale_y_continuous(limits = c(0, 1)) +
  ggsidekick::theme_sleek() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

png(here::here("figs", 
               paste("cjs_", file_name, sep = ""), "p_t.png"), 
    height = 6, width = 7.5, res = 250, units = "in")
p_t
dev.off()


## SURVIVAL PROB POSTERIOR -----------------------------------------------------

## stage specific average probs 
draws_phi <- subset_draws(draws, variable = c("alpha_phi", "alpha_t_phi"))

alpha_phi_draws <- as.vector(draws_phi[, "alpha_phi"])

phi_calcs <- matrix(NA, nrow = nrow(draws_phi), ncol = n_occ_minus_1)
for (t in 1:n_occ_minus_1) {
  col_name <- paste0("alpha_t_phi[", t, "]")
  phi_calcs[, t] <- alpha_phi_draws + draws_phi[, col_name]
}

phi_summary <- expand.grid(
  occasion = 2:(n_occ_minus_1 + 1)  
) %>%
  mutate(
    median = NA,
    lower_90 = NA,
    upper_90 = NA,
    par = ifelse(occasion == n_occ_minus_1 + 1, "beta", "phi")
  )

for (i in 1:nrow(phi_summary)) {
  t <- phi_summary$occasion[i] - 1  # Convert back to index
  
  phi_summary$median[i] <- plogis(median(phi_calcs[, t]))
  phi_summary$lower_90[i] <- plogis(quantile(phi_calcs[, t], 0.05))
  phi_summary$upper_90[i] <- plogis(quantile(phi_calcs[, t], 0.95))
}
phi_summary$occasion <- factor(
  phi_summary$occasion,
  labels = c(det_colnames[-1])
)
phi_summary <- left_join(phi_summary, occasion_key, by = "occasion")


fill_pal_par <- c("black", "white")
names(fill_pal_par) <- c("phi", "beta")

phi_t <- ggplot(phi_summary, aes(x = occasion_f, y = median, fill = par)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point(shape = 21) +
  labs(
    x = "Detection Occasion (Days Post-Release)",
    y = "Survival Probability",
  ) +
  scale_fill_manual(values = fill_pal_par) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "none")

png(here::here("figs", paste("cjs_", file_name, sep = ""), "phi_t.png"), 
    height = 4, width = 5, res = 250, units = "in")
phi_t
dev.off()


# cumulative survival (ignore last stage due to confounding)
n_draws <- nrow(phi_calcs)
cum_surv_calcs <- matrix(1, nrow = n_draws, ncol = n_occ_minus_1 + 1)

for (draw in 1:n_draws) {
  # Cumulative product of interval survivals
  cum_surv_calcs[draw, 2:(n_occ_minus_1 + 1)] <- cumprod(plogis(phi_calcs[draw, ]))
}

cum_surv_calcs <- cbind(
  rep(1, n_draws),  # Occasion 1: all alive
  t(apply(plogis(phi_calcs), 1, cumprod))  # Cumulative product for each draw
)

interval_days <- if (grepl("25day", file_name)) {
  # for 25 day matrix
  c(0, 1, 4, 5, 5, 5, 5)  
} else if (grepl("50day", file_name)) {
  # for 50 day matrix
  c(0, 1, 4, 5, 10, 10, 10, 10)
} else if (grepl("15day", file_name)) {
  # for 15 day matrix
  c(0, 1, 1, 1, 2, 5, 5)
}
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
    x = "Days Post-Release",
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
    y = "Random Intercept (logit scale)",
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~project_label, scales = "free_x") +
  ggsidekick::theme_sleek() +
  theme(axis.title.x = element_blank())

png(here::here("figs", paste("cjs_", file_name, sep = ""), "logit_phi_yp.png"), 
    height = 4, width = 5, res = 250, units = "in")
phi_yp_logit
dev.off()


## MULTIPLANEL CONDITIONAL EFFECTS

## size effects (include both direct effect and total effect mediated by 
# correlation with injury scores) 
n_draws <- nrow(draws)
new_fl_seq <- seq(min(det_dat$fl_z), max(det_dat$fl_z), length = 50)
n_injury <- length(unique(det_dat$hook_inj))

alpha_phi_draws <- as.vector(draws[, "alpha_phi"])
beta_fl_phi_draws <- as.vector(draws[, "beta_fl_phi"])
beta_hook_inj_draws <- as.vector(draws[, "beta_hook_injury_phi"])
beta_hndl_inj_draws <- as.vector(draws[, "beta_hndl_injury_phi"])
delta_draws <- as.matrix(
  draws[, paste0("delta[", seq_len(n_injury - 1), "]")]
  )

beta_fl_hook_draws <- as.vector(draws[, "beta_fl_hook"])
beta_fl_hndl_draws <- as.vector(draws[, "beta_fl_hndl"])
c_hook_draws <- as.matrix(
  draws[, paste0("c_hook[", seq_len(n_injury - 1), "]")]
  )
c_hndl_draws <- as.matrix(
  draws[, paste0("c_hndl[", seq_len(n_injury - 1), "]")]
  )

# recompute cumulative delta for each injury level
cum_delta_draws <- matrix(0, nrow = n_draws, ncol = n_injury)
for (k in 2:n_injury) {
  cum_delta_draws[, k] <- rowSums(delta_draws[, seq_len(k - 1), drop = FALSE])
}

combo <- expand.grid(h = seq_len(n_injury), j = seq_len(n_injury))  # h varies fastest

phi_direct   <- matrix(NA, n_draws, length(new_fl_seq))
phi_indirect <- matrix(NA, n_draws, length(new_fl_seq))
phi_total    <- matrix(NA, n_draws, length(new_fl_seq))

for (d in seq_len(n_draws)) {
  # survival logit at each of the n_injury^2 injury combinations (no FL term)
  base <- alpha_phi_draws[d] +
    beta_hook_inj_draws[d] * cum_delta_draws[d, combo$h] +
    beta_hndl_inj_draws[d] * cum_delta_draws[d, combo$j]
  
  # injury weights at fl = 0 (reference)
  w0 <- ord_logistic_probs(0, c_hook_draws[d, ])[combo$h] *
    ord_logistic_probs(0, c_hndl_draws[d, ])[combo$j]
  
  for (i in seq_along(new_fl_seq)) {
    fl <- new_fl_seq[i]
    
    # injury weights at this FL
    w <- ord_logistic_probs(beta_fl_hook_draws[d] * fl, c_hook_draws[d, ])[combo$h] *
      ord_logistic_probs(beta_fl_hndl_draws[d] * fl, c_hndl_draws[d, ])[combo$j]
    
    fl_term <- beta_fl_phi_draws[d] * fl
    
    phi_direct[d, i]   <- sum(w0 * plogis(base + fl_term))  # FL -> survival only
    phi_indirect[d, i] <- sum(w  * plogis(base))            # FL -> injury -> survival only
    phi_total[d, i]    <- sum(w  * plogis(base + fl_term))  # both
  }
}


summarise_matrix <- function(mat, fl_seq, effect_label) {
  data.frame(
    fl_z = fl_seq,
    effect = effect_label,
    median = apply(mat, 2, median),
    lower_90 = apply(mat, 2, quantile, probs = 0.05),
    upper_90 = apply(mat, 2, quantile, probs = 0.95)
  ) |>
    mutate(fl = (fl_z * sd(det_dat$fl)) + mean(det_dat$fl))
}

phi_fl_effects <- bind_rows(
  summarise_matrix(phi_direct, new_fl_seq, "Direct"),
  summarise_matrix(phi_indirect,  new_fl_seq, "Indirect"),
  summarise_matrix(phi_total,  new_fl_seq, "Total"),
)

phi_fl_total <- ggplot(phi_fl_effects %>% filter(!effect == "Total"),
                       aes(x = fl, y = median,
                           colour = effect, fill = effect)) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90),
              alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(
    values = c(Direct = "#2166AC", Indirect = "#A50026"),
    name = "Effect"
    ) +
  scale_fill_manual(
    values = c(Direct = "#2166AC", Indirect = "#A50026"),
    name = "Effect"
  ) +
  labs(
    x = "Fork Length",
    y = "Survival Probability"
  ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(55, 75, 95)
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "bottom")

png(
  here::here(
    "figs", paste("cjs_", file_name, sep = ""), "phi_fl_total_vs_direct.png"
    ),
  height = 4, width = 5, res = 250, units = "in"
)
phi_fl_total
dev.off()


direct_fl_effect <- phi_direct[ , ncol(phi_direct)] - phi_direct[ , 1]
total_fl_effect <- phi_total[ , ncol(phi_total)] - phi_total[ , 1]
fl_hist_dat <- data.frame(
  effect = c(
    rep("Direct", times = nrow(phi_direct)),
    rep("Total", times = nrow(phi_direct))
    ),
  est = c(direct_fl_effect, total_fl_effect),
  var = "Fork Length"
)

fl_dens <- ggplot(fl_hist_dat, aes(x = est)) +
  geom_density(aes(colour = effect, fill = effect), alpha = 0.4) + 
  scale_colour_manual(values = c(Direct = "#2166AC", Total = "#A50026"),
                      name = "Effect") +
  scale_fill_manual(values   = c(Direct = "#2166AC", Total = "#A50026"),
                    name = "Effect") +
  geom_vline(aes(xintercept = 0)) +
  labs(
    x = "Maximum Fork Length Effect",
    y = "Posterior Probability Density"
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "none")



## date effects (direct, direct + injury, direct + injury + total_fl)
beta_date_phi_draws <- as.vector(draws[, "beta_date_phi"])
beta_date_fl_draws <- as.vector(draws[, "beta_date_fl"])
beta_date_hook_draws <- as.vector(draws[, "beta_date_hook"])
beta_date_hndl_draws <- as.vector(draws[, "beta_date_hndl"])
sigma_fl_draws <- as.vector(draws[, "sigma_fl"])

new_date_seq <- seq(min(det_dat$yday_z), max(det_dat$yday_z), length = 50)

phi_date_direct <- matrix(NA, nrow = n_draws, ncol = length(new_date_seq))
phi_date_via_inj <- matrix(NA, nrow = n_draws, ncol = length(new_date_seq))
phi_date_total <- matrix(NA, nrow = n_draws, ncol = length(new_date_seq))

for (i in seq_along(new_date_seq)) {
  date <- new_date_seq[i]
  
  for (d in seq_len(n_draws)) {
    
    # 1. Direct effect only (fl = 0, injury = baseline)
    p_hook0 <- ord_logistic_probs(0, c_hook_draws[d, ])
    p_hndl0 <- ord_logistic_probs(0, c_hndl_draws[d, ])
    
    phi_date_weighted0 <- 0
    for (h in seq_len(n_injury)) {
      for (j in seq_len(n_injury)) {
        logit_phi0 <- alpha_phi_draws[d] +
          beta_date_phi_draws[d] * date +                       # fl varies here
          beta_hook_inj_draws[d] * cum_delta_draws[d, h] +
          beta_hndl_inj_draws[d] * cum_delta_draws[d, j]
        phi_date_weighted0 <- phi_date_weighted0 + p_hook0[h] * p_hndl0[j] * plogis(logit_phi0)
      }
    }
    phi_date_direct[d, i] <- phi_date_weighted0
    
    # 2. Direct + via injury (fl fixed at 0, marginalise over injury | date)
    p_hook_date <- ord_logistic_probs(
      beta_date_hook_draws[d] * date, c_hook_draws[d, ]
    )
    p_hndl_date <- ord_logistic_probs(
      beta_date_hndl_draws[d] * date, c_hndl_draws[d, ]
    )
    
    phi_inj <- 0
    for (h in seq_len(n_injury)) {
      for (j in seq_len(n_injury)) {
        phi_inj <- phi_inj + p_hook_date[h] * p_hndl_date[j] * plogis(
          alpha_phi_draws[d] +
            beta_date_phi_draws[d] * date +
            beta_hook_inj_draws[d] * cum_delta_draws[d, h] +
            beta_hndl_inj_draws[d] * cum_delta_draws[d, j]
        )
      }
    }
    phi_date_via_inj[d, i] <- phi_inj
    
    # 3. Total effect: draw fl from its predictive distribution given date,
    #    then marginalise over injury | fl, date
    fl <- rnorm(1,
                mean = beta_date_fl_draws[d] * date,
                sd   = sigma_fl_draws[d])
    
    p_hook_total <- ord_logistic_probs(
      beta_date_hook_draws[d] * date + beta_fl_hook_draws[d] * fl,
      c_hook_draws[d, ]
    )
    p_hndl_total <- ord_logistic_probs(
      beta_date_hndl_draws[d] * date + beta_fl_hndl_draws[d] * fl,
      c_hndl_draws[d, ]
    )
    
    phi_total_acc <- 0
    for (h in seq_len(n_injury)) {
      for (j in seq_len(n_injury)) {
        phi_total_acc <- phi_total_acc + p_hook_total[h] * p_hndl_total[j] *
          plogis(
            alpha_phi_draws[d] +
              beta_date_phi_draws[d] * date +
              beta_fl_phi_draws[d] * fl +
              beta_hook_inj_draws[d] * cum_delta_draws[d, h] +
              beta_hndl_inj_draws[d] * cum_delta_draws[d, j]
          )
      }
    }
    phi_date_total[d, i] <- phi_total_acc
  }
}

summarise_date_matrix <- function(mat, date_seq, effect_label) {
  data.frame(
    date_z = date_seq,
    effect = effect_label,
    median = apply(mat, 2, median),
    lower_90 = apply(mat, 2, quantile, probs = 0.05),
    upper_90 = apply(mat, 2, quantile, probs = 0.95)
  ) |>
    mutate(date = (date_z * sd(det_dat$yday)) + mean(det_dat$yday))
}

phi_date_effects <- bind_rows(
  summarise_date_matrix(phi_date_direct,  new_date_seq, "Direct"),
  summarise_date_matrix(phi_date_via_inj, new_date_seq, "Direct + injury"),
  summarise_date_matrix(phi_date_total,   new_date_seq, "Total (incl. fl)")
)

phi_date_total_plot <- ggplot(
  phi_date_effects %>% filter(!effect == "Direct + injury"),
  aes(x = date, y = median, colour = effect, fill = effect)
) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90),
              alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(
    values = c(
      "Direct" = "#2166AC",
      # "Direct + injury" = "#F4A582",
      "Total (incl. fl)" = "#A50026"
    ),
    name = "Effect"
  ) +
  scale_fill_manual(
    values = c(
      "Direct" = "#2166AC",
      "Total (incl. fl)" = "#A50026"
    ),
    name = "Effect"
  ) +
  labs(x = "Tagging Date", y = "Survival Probability") +
  scale_x_continuous(
    breaks = c(104, 181, 243),
    labels = format(as.Date(c(104, 181, 243), origin = "2023-01-01"),
                    "%b %d"),
    expand = c(0, 0)
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "bottom")

png(
  here::here("figs", paste("cjs_", file_name, sep = ""),
             "phi_date_total_vs_direct.png"),
  height = 4, width = 5, res = 250, units = "in"
)
phi_date_total_plot
dev.off()


direct_date_effect <- phi_date_direct[ , ncol(phi_date_direct)] - phi_date_direct[ , 1]
total_date_effect <- phi_date_total[ , ncol(phi_date_total)] - phi_date_total[ , 1]
date_hist_dat <- data.frame(
  effect = c(
    rep("Direct", times = nrow(phi_direct)),
    rep("Total", times = nrow(phi_direct))
  ),
  est = c(direct_date_effect, total_date_effect),
  var = "Tagging Date"
)

date_dens <- ggplot(date_hist_dat, aes(x = est)) +
  geom_density(aes(colour = effect, fill = effect), alpha = 0.4) + 
  scale_colour_manual(values = c(Direct = "#2166AC", Total = "#A50026"),
                      name = "Effect") +
  scale_fill_manual(values   = c(Direct = "#2166AC", Total = "#A50026"),
                    name = "Effect") +
  geom_vline(aes(xintercept = 0)) +
  labs(
    x = "Maximum Tagging Date Effect",
    y = "Posterior Probability Density"
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "none")


## injury effects
alpha_phi_draws <- as.vector(draws[, "alpha_phi"])
beta_hook_injury_draws <- as.vector(draws[, "beta_hook_injury_phi"])
beta_hndl_injury_draws <- as.vector(draws[, "beta_hndl_injury_phi"])
delta_draws <- draws[, grepl("delta\\[", colnames(draws))]

# Calculate cumulative injury effect for each injury level
# Recreate delta_inj transformation: delta_inj = append_row(0, delta)
# NOTE: assumed to be shared between hook/hndl
n_draws <- nrow(draws)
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
  
  phi_calcs_hndl_injury[, inj] <- alpha_phi_draws +
    beta_hndl_injury_draws * cum_delta

  phi_calcs_hook_injury[, inj] <- alpha_phi_draws +
    beta_hook_injury_draws * cum_delta

  # total additive injury effect
  phi_calcs_injury[, inj] <- alpha_phi_draws + 
    beta_hook_injury_draws * cum_delta +
    beta_hndl_injury_draws * cum_delta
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
      labels = c("Negligble", "Moderate", "Severe")
    )
  )

for (i in 1:n_injury) {
  phi_summary_injury$hook_median[i] <- plogis(median(phi_calcs_hook_injury[, i]))
  phi_summary_injury$hook_lower_90[i] <- plogis(quantile(phi_calcs_hook_injury[, i], 0.05))
  phi_summary_injury$hook_upper_90[i] <- plogis(quantile(phi_calcs_hook_injury[, i], 0.95))
  phi_summary_injury$hndl_median[i] <- plogis(median(phi_calcs_hndl_injury[, i]))
  phi_summary_injury$hndl_lower_90[i] <- plogis(quantile(phi_calcs_hndl_injury[, i], 0.05))
  phi_summary_injury$hndl_upper_90[i] <- plogis(quantile(phi_calcs_hndl_injury[, i], 0.95))
  phi_summary_injury$total_median[i] <- plogis(median(phi_calcs_injury[, i]))
  phi_summary_injury$total_lower_90[i] <- plogis(quantile(phi_calcs_injury[, i], 0.05))
  phi_summary_injury$total_upper_90[i] <- plogis(quantile(phi_calcs_injury[, i], 0.95))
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

phi_hook_injury <- ggplot(phi_summary_inj_long %>% filter(source == "hook"),
                          aes(x = injury_label, y = median)) +
  geom_pointrange(
    aes(ymin = lower_90, ymax = upper_90),
    shape = 21, fill = "#2166AC", linewidth = 0.9, size = 0.8
  ) +
  labs(
    x = "Hook Injury Severity",
    y = "Survival Probability"
  ) +
  ggsidekick::theme_sleek() 

png(
  here::here(
    "figs", paste("cjs_", file_name, sep = ""), "phi_hook_injury_average.png"
    ), 
  height = 4, width = 4.5, res = 250, units = "in"
)
phi_hook_injury
dev.off()


hook_hist_dat <- data.frame(
  effect = "Direct",
  est = phi_calcs_hook_injury[ , ncol(phi_calcs_hook_injury)] - phi_calcs_hook_injury[ , 1],
  var = "Hooking Injury"
)

hook_dens <- ggplot(hook_hist_dat, aes(x = est)) +
  geom_density(colour = "#2166AC", fill = "#2166AC", alpha = 0.4) + 
  geom_vline(aes(xintercept = 0)) +
  labs(
    x = "Maximum Hooking Injury Effect",
    y = "Posterior Probability Density"
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "none")




phi_handle_injury <- ggplot(phi_summary_inj_long %>% filter(source == "hndl"),
                          aes(x = injury_label, y = median)) +
  geom_pointrange(
    aes(ymin = lower_90, ymax = upper_90),
    shape = 21, fill = "#2166AC", linewidth = 0.9, size = 0.8
  ) +
  labs(
    x = "Handling Injury Severity",
    y = "Survival Probability"
  ) +
  ggsidekick::theme_sleek() 

png(
  here::here(
    "figs", paste("cjs_", file_name, sep = ""), "phi_handle_injury_average.png"
  ), 
  height = 4, width = 4.5, res = 250, units = "in"
)
phi_handle_injury
dev.off()

hndl_hist_dat <- data.frame(
  effect = "Direct",
  est = phi_calcs_hndl_injury[ , ncol(phi_calcs_hndl_injury)] - phi_calcs_hndl_injury[ , 1],
  var = "Handling Injury"
)

hndl_dens <- ggplot(hndl_hist_dat, aes(x = est)) +
  geom_density(colour = "#2166AC", fill = "#2166AC", alpha = 0.4) + 
  geom_vline(aes(xintercept = 0)) +
  labs(
    x = "Maximum Handling Injury Effect",
    y = "Posterior Probability Density"
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "none")


# Proportional contribution of injury levels (shared by hooking and handling)
cum_delta_summary <- data.frame(
  injury_level = 1:n_injury,
  injury_label = c("Negligible", "Moderate", "Severe"),
  median = NA,
  lower_90 = NA,
  upper_90 = NA
) %>% 
  mutate(
    injury_label = fct_reorder(injury_label, injury_level)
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

phi_delta <- ggplot(cum_delta_summary, 
                    aes(x = injury_label, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90), alpha = 0.3) +
  geom_point(size = 3) +
  labs(
    x = "Injury Level",
    y = "Cumulative Delta (Injury Severity Score)"
  ) +
  ggsidekick::theme_sleek()

png(
  here::here(
    "figs", paste("cjs_", file_name, sep = ""), "phi_injury_delta.png"
    ), 
    height = 4, width = 5, res = 250, units = "in")
phi_delta
dev.off()


## net use
beta_net_hndl_draws <- as.vector(draws[, "beta_net_hndl_within"]) # net_use effect on handling injury

phi_net <- matrix(NA, nrow = n_draws, ncol = 2)
colnames(phi_net) <- c("No net", "Net used")


for (d in seq_len(n_draws)) {
  
  for (net_val in 0:1) {  # 0 = no net, 1 = net used (matches net_use[i] - 1 coding)
    
    # NOTE: hook injury fixed at reference (no contribution to phi), consistent
    # with how the FL/date "direct effect" lines treat injury 
    p_hndl <- ord_logistic_probs(
      beta_net_hndl_draws[d] * net_val,
      c_hndl_draws[d, ]
    )
    
    phi_acc <- 0
    for (j in seq_len(n_injury)) {
      phi_acc <- phi_acc + p_hndl[j] * plogis(
        alpha_phi_draws[d] +
          beta_hndl_inj_draws[d] * cum_delta_draws[d, j]
      )
    }
    
    phi_net[d, net_val + 1] <- phi_acc
  }
}

phi_net_summary <- data.frame(
  net_use = factor(c("No net", "Net used"), levels = c("No net", "Net used")),
  median   = apply(phi_net, 2, median),
  lower_90 = apply(phi_net, 2, quantile, probs = 0.05),
  upper_90 = apply(phi_net, 2, quantile, probs = 0.95)
)

phi_net_plot <- ggplot(
  phi_net_summary,
  aes(x = net_use, y = median)
) +
  geom_pointrange(
    aes(ymin = lower_90, ymax = upper_90),
    shape = 21, fill = "#A50026", linewidth = 0.9, size = 0.8
  ) +
  labs(x = "Landing Net", y = "Survival Probability") +
  ggsidekick::theme_sleek()

png(
  here::here("figs", paste("cjs_", file_name, sep = ""),
             "phi_net_pointrange.png"),
  height = 4, width = 3.5, res = 250, units = "in"
)
phi_net_plot
dev.off()

net_hist_dat <- data.frame(
  effect = "Total",
  est = phi_net[ , ncol(phi_net)] - phi_net[ , 1],
  var = "Net Use"
)

net_dens <- ggplot(net_hist_dat, aes(x = est)) +
  geom_density(colour = "#A50026", fill = "#A50026", alpha = 0.4) + 
  geom_vline(aes(xintercept = 0)) +
  labs(
    x = "Maximum Net Use Effect",
    y = "Posterior Probability Density"
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "none")


## hook size 
beta_hooksize_hook_draws <- as.vector(draws[, "beta_gap_hook_within"])    # hook gap main effect on hook injury
beta_fl_hooksize_hook_draws <- as.vector(draws[, "beta_int_hook"]) # FL x hook gap interaction

hooksize_seq <- seq(
  min(det_dat$hook_gap_within), max(det_dat$hook_gap_within), length = 100
  )

fl_levels <- c(
  "10th percentile" = quantile(det_dat$fl_z, 0.1) %>% as.numeric(),
  "Median" = 0,
  "90th percentile" = quantile(det_dat$fl_z, 0.9) %>% as.numeric()
)

phi_hooksize <- array(
  NA,
  dim = c(n_draws, length(hooksize_seq), length(fl_levels)),
  dimnames = list(NULL, NULL, names(fl_levels))
)

for (f in seq_along(fl_levels)) {
  fl_val <- unname(fl_levels[f])
  
  for (i in seq_along(hooksize_seq)) {
    hooksize <- hooksize_seq[i]
    
    for (d in seq_len(n_draws)) {
      
      p_hook <- ord_logistic_probs(
        beta_hooksize_hook_draws[d] * hooksize +
          beta_fl_hook_draws[d] * fl_val +
          beta_fl_hooksize_hook_draws[d] * hooksize * fl_val,
        c_hook_draws[d, ]
      )
      
      # NOTE: handling injury fixed at reference, paralleling the net-use
      # panel's treatment of hook injury 
      phi_acc <- 0
      for (h in seq_len(n_injury)) {
        phi_acc <- phi_acc + p_hook[h] * plogis(
          alpha_phi_draws[d] +
            beta_fl_phi_draws[d] * fl_val +
            beta_hook_inj_draws[d] * cum_delta_draws[d, h]
        )
      }
      
      phi_hooksize[d, i, f] <- phi_acc
    }
  }
}

summarise_hooksize_slice <- function(mat_slice, hooksize_seq, fl_label) {
  data.frame(
    hooksize_z = hooksize_seq,
    fl_level = fl_label,
    median = apply(mat_slice, 2, median),
    lower_90 = apply(mat_slice, 2, quantile, probs = 0.05),
    upper_90 = apply(mat_slice, 2, quantile, probs = 0.95)
  ) |>
    mutate(
      hook_gap = (hooksize_z * sd(det_dat$hook_gap)) + mean(det_dat$hook_gap)
    )
}

# hook_col_pal <- c("#92C5DE", "#2166AC", "#053061")
# names(hook_col_pal) <- names(fl_levels) 
  
phi_hooksize_effects <- bind_rows(
  lapply(names(fl_levels), function(lbl) {
    summarise_hooksize_slice(phi_hooksize[, , lbl], hooksize_seq, lbl)
  })
) |>
  mutate(fl_level = factor(fl_level, levels = names(fl_levels)))

# substantial overlap amongst fork lengths so only present median
phi_hooksize_plot <- ggplot(
  phi_hooksize_effects %>% filter(fl_level == "Median"),
  aes(x = hook_gap, y = median)
) +
  geom_ribbon(
    aes(ymin = lower_90, ymax = upper_90),
    alpha = 0.12, colour = NA,  fill = "#A50026"
  ) +
  geom_line(
    aes(linewidth = fl_level == "Mean FL"),
    colour = "#A50026"
  ) +
  scale_linewidth_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.5), guide = "none") +
  labs(x = "Hook Gap (mm)", y = "Survival Probability") +
  ggsidekick::theme_sleek() +
  scale_x_continuous(
    expand = c(0, 0)
  ) +
  theme(legend.position = "bottom")

png(
  here::here("figs", paste("cjs_", file_name, sep = ""),
             "phi_hooksize_ribbon.png"),
  height = 4, width = 5, res = 250, units = "in"
)
phi_hooksize_plot
dev.off()


# calculate for median size class
hooksize_hist_dat <- data.frame(
  effect = "Total",
  est = phi_hooksize[ , ncol(phi_hooksize), 2] - phi_hooksize[ , 1, 2],
  var = "Hook Size"
)

hooksize_dens <- ggplot(hooksize_hist_dat, aes(x = est)) +
  geom_density(colour = "#A50026", fill = "#A50026", alpha = 0.4) + 
  geom_vline(aes(xintercept = 0)) +
  labs(
    x = "Maximum Hook Size Effect",
    y = "Posterior Probability Density"
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "none")



library(cowplot)

p_grid_inj_surv <- plot_grid(
  phi_fl_total + theme(legend.position = "none", axis.title.y = element_blank()), 
  phi_date_total_plot + theme(legend.position = "none", axis.title.y = element_blank()),
  phi_hook_injury + theme(axis.title.y = element_blank()),
  phi_handle_injury + theme(axis.title.y = element_blank()),
  phi_hooksize_plot + theme(axis.title.y = element_blank()),
  phi_net_plot + theme(axis.title.y = element_blank()), 
  nrow = 3
)

y_label <- ggdraw() + 
  draw_label("Survival Rate Per Interval", size = 12, angle = 90)

png(
  here::here("figs", paste("cjs_", file_name, sep = ""),
             "cond_preds_panel.png"),
  height = 7.75, width = 5.5, res = 300, units = "in"
)
plot_grid(y_label, p_grid_inj_surv, ncol = 2, rel_widths = c(0.04, 1))
dev.off()


# make multipanel figure showing density of all covariate effects
dens_dat <- list(
  fl_hist_dat, date_hist_dat, hook_hist_dat, hndl_hist_dat, hooksize_hist_dat,
  net_hist_dat
) %>% 
  bind_rows() %>% 
  group_by(var) %>% 
  mutate(
    median = median(est),
    lower_90 = quantile(est, probs = 0.05),
    upper_90 = quantile(est, probs = 0.95)
  )

ggplot(dens_dat, aes(x = median, y = var)) +
  geom_pointrange(aes(xmax = upper_90, xmin = lower_90, 
                      colour = effect, fill = effect)) + 
  scale_colour_manual(values = c(Direct = "#2166AC", Total = "#A50026"),
                      name = "Effect") +
  scale_fill_manual(values   = c(Direct = "#2166AC", Total = "#A50026"),
                    name = "Effect") +
  geom_vline(aes(xintercept = 0)) +
  labs(
    x = "Maximum Covariate Effect",
    y = "Posterior Probability Density"
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "none") 



## summarize all posteriors
par_list <- list(alpha_phi_draws, beta_fl_phi_draws, beta_date_phi_draws, 
                 beta_hooksize_hook_draws, beta_fl_hook_draws, beta_date_hook_draws,
                 beta_fl_hooksize_hook_draws,
                 beta_net_hndl_draws, beta_hook_inj_draws, beta_hndl_inj_draws)
purrr::map(par_list, quantile)


## Evaluate joint posterior of injury effects to identify potential confounds
n_injury <- length(unique(det_dat$hook_inj))
delta_names <- paste0("delta[", seq_len(n_injury - 1), "]")
vars <- c("beta_hook_injury_phi", "beta_hndl_injury_phi",
          delta_names, "beta_fl_phi", "beta_date_phi")

inj_mat <- as_draws_matrix(draws)[, vars]
inj_df  <- as.data.frame(inj_mat, check.names = FALSE)

# hook vs handling injury effect (joint posterior)
ggplot(inj_df, aes(beta_hook_injury_phi, beta_hndl_injury_phi)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_point(alpha = 0.12, size = 0.6) +
  geom_density_2d(colour = "#A50026", linewidth = 0.4) +
  labs(x = "Hook injury effect on phi (logit)",
       y = "Handling injury effect on phi (logit)") +
  ggsidekick::theme_sleek()

# handling effect vs the shared injury shape (delta)
ggplot(inj_df, aes(.data[["delta[2]"]], beta_hndl_injury_phi)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_point(alpha = 0.12, size = 0.6) +
  labs(x = "delta[1] (share of effect on first step)",
       y = "Handling injury effect on phi (logit)") +
  ggsidekick::theme_sleek()

# full correlation matrix
bayesplot::mcmc_pairs(
  inj_mat,
  off_diag_args = list(size = 0.4, alpha = 0.1)
)


round(cor(inj_df), 2)


## Cumulative survival across scenarios

fl_mean <- 0
fl_p10 <- unname(
  (quantile(det_dat$fl, 0.10) - mean(det_dat$fl)) / sd(det_dat$fl)
  )
fl_p90 <- unname(
  (quantile(det_dat$fl, 0.90) - mean(det_dat$fl)) / sd(det_dat$fl)
)
date_mean <- 0
date_p10 <- unname(
  (quantile(det_dat$yday, 0.10) - mean(det_dat$yday)) / sd(det_dat$yday)
  )
date_p90 <- unname(
  (quantile(det_dat$yday, 0.90) - mean(det_dat$yday)) / sd(det_dat$yday)
)
hooksize_mean <- 0
hooksize_p10 <- unname(quantile(det_dat$hook_gap_within, 0.10))
hooksize_p90 <- unname(quantile(det_dat$hook_gap_within, 0.90))



# Reference: mean FL, mean date, no injury (deterministic)
phi_ref <- interval_phi(
  draws_in = draws, det_dat_in = det_dat,
  fl = fl_mean, date_z = date_mean,
  hook_eff = rep(0, n_draws), hndl_eff = rep(0, n_draws)
)

# Reference implied: mean FL and date with injury drawn from model implied 
# distribution
phi_ref_implied <- interval_phi_implied(
  draws_in = draws, det_dat_in = det_dat,
  fl = fl_mean, date_z = date_mean
)

# FL: 10th percentile FL, FL-implied injury, date/net/hook gap at reference
phi_fl <- interval_phi_implied(
  draws_in = draws, det_dat_in = det_dat, fl = fl_p10
  )

# Date: 10th percentile date, date-implied injury, fl/net/hook gap at reference
phi_date <- interval_phi_implied(
  draws_in = draws, det_dat_in = det_dat, date_z = date_p10
  )

# Net: net present, net-implied handling injury, fl/date/hook gap at reference
phi_net <- interval_phi_implied(
  draws_in = draws, det_dat_in = det_dat, net_val = 1
  )

# Hook gap: 90th percentile hook gap, hook-gap-implied injury (at mean FL),
#    fl/date/net at reference
phi_hook <- interval_phi_implied(
  draws_in = draws, det_dat_in = det_dat, hooksize_z = hooksize_p90
  )

# Optimistic: 90th percentile FL and date, net absent, 10th percentile hook 
# gap
phi_opt <- interval_phi_implied(
  draws_in = draws, det_dat_in = det_dat, 
  fl = fl_p90, date_z = date_p90, net_val = 0, hooksize_z = hooksize_p10
)

# Pessimistic: 10th percentile FL and date, net present, 90th percentile
#    hook gap -- all four simultaneously, so the FL x hook gap interaction
#    contributes to the implied injury distribution
phi_pess <- interval_phi_implied(
  draws_in = draws, det_dat_in = det_dat, 
  fl = fl_p10, date_z = date_p10, net_val = 1, hooksize_z = hooksize_p90
)

scenario_labels <- c("Optimistic", "Reference Implied",
                     "FL", "Date", "Net", "Hook Size", "Pessimistic")

cum_surv_scenarios <- bind_rows(
  cum_surv_penultimate(phi_opt, scenario_labels[1]),
  cum_surv_penultimate(phi_ref_implied, scenario_labels[2]),
  cum_surv_penultimate(phi_fl, scenario_labels[3]),
  cum_surv_penultimate(phi_date, scenario_labels[4]),
  cum_surv_penultimate(phi_net, scenario_labels[5]),
  cum_surv_penultimate(phi_hook, scenario_labels[6]),
  cum_surv_penultimate(phi_pess, scenario_labels[7])
) %>%
  mutate(label = factor(label, levels = scenario_labels))

saveRDS(cum_surv_scenarios,
        here::here("data", "cumulative_surv_scenarios_ref.rds"))

cum_surv_scenarios <- readRDS(here::here("data", "cumulative_surv_scenarios_ref.rds"))

# Sequential blue -> red palette tied to scenario severity, consistent with
# the blue/green/orange/red convention used elsewhere, but ColorBrewer-based
# (RdYlBu, reversed) so it scales cleanly to 6 categories with the mild/severe
# anchors (Reference, Pessimistic) at the visually intuitive ends
scenario_cols <- setNames(
  rev(RColorBrewer::brewer.pal(7, "RdYlBu")),
  scenario_labels
)

cum_phi_scenarios <- ggplot(
  cum_surv_scenarios,
  aes(x = label, y = median, fill = label)
) +
  geom_pointrange(
    aes(ymin = lower_90, ymax = upper_90),
    linewidth = 0.9, size = 0.9, shape = 21
  ) +
  scale_fill_manual(values = scenario_cols, guide = "none") +
  labs(x = NULL, 
       y = "Cumulative Survival Probability\nto 25 Days Post-release") +
  ggsidekick::theme_sleek()

png(
  here::here("figs", paste("cjs_", file_name, sep = ""),
             "cum_surv_scenarios_penultimate.png"),
  height = 4, width = 5.5, res = 250, units = "in"
)
cum_phi_scenarios
dev.off()


# as above but calculate as difference relative to referece_implied
cum_surv_diff <- bind_rows(
  cum_surv_difference(phi_opt, phi_ref, label = scenario_labels[1]),
  cum_surv_difference(phi_ref_implied, phi_ref, label = scenario_labels[2]),
  cum_surv_difference(phi_fl, phi_ref, label = scenario_labels[3]),
  cum_surv_difference(phi_date, phi_ref, label = scenario_labels[4]),
  cum_surv_difference(phi_net, phi_ref, label = scenario_labels[5]),
  cum_surv_difference(phi_hook, phi_ref, label = scenario_labels[6]),
  cum_surv_difference(phi_pess, phi_ref, label = scenario_labels[7])
) %>%
  mutate(label = factor(label, levels = scenario_labels))


png(
  here::here("figs", paste("cjs_", file_name, sep = ""),
             "rel_surv_scenarios_penultimate.png"),
  height = 4, width = 5.5, res = 250, units = "in"
)
ggplot(
  cum_surv_diff,
  aes(x = label, y = median, fill = label)
) +
  geom_pointrange(
    aes(ymin = lower_90, ymax = upper_90),
    linewidth = 0.9, size = 0.9, shape = 21
  ) +
  scale_fill_manual(values = scenario_cols, guide = "none") +
  labs(
    x = NULL,
    y = "Difference in Cumulative Survival\nProbability to 25 Days Post-release"
    ) +
  geom_hline(aes(yintercept = 0), lty = 2) +
  ggsidekick::theme_sleek()
dev.off()


# calc probability of being over current stock assessment
cs_list <- list(
  cum_surv_penultimate(phi_ref_implied, summarize = FALSE), 
  cum_surv_penultimate(phi_fl, summarize = FALSE), 
  cum_surv_penultimate(phi_date, summarize = FALSE), 
  cum_surv_penultimate(phi_net, summarize = FALSE), 
  cum_surv_penultimate(phi_hook, summarize = FALSE), 
  cum_surv_penultimate(phi_pess, summarize = FALSE)
)


purrr::map(
  cs_list,
  ~ length(which(.x > 0.87)) / length(.x)
  )

purrr::map(
  cs_list,
  ~ length(which(.x > 0.80)) / length(.x)
)


# check net injury effects
length(which(beta_hndl_inj_draws > 0.0)) / length(beta_hndl_inj_draws)
length(which(beta_hndl_inj_draws > -0.5)) / length(beta_hndl_inj_draws)



## EXIT PROBABILITY ------------------------------------------------------------

# Extract global intercept
alpha_psi_draws <- as.vector(draws[, "alpha_psi"])

# Extract project-time random effects: alpha_proj_t_psi[proj, t]
n_proj <- length(unique(det_dat$project_n))

alpha_proj_t_psi_draws <- draws[, grepl("alpha_proj_t_psi\\[", colnames(draws))]

n_draws <- nrow(draws)

psi_calcs <- expand.grid(project_n = 1:n_proj, t = 1:n_occ_minus_1) %>%
  as_tibble() %>%
  mutate(
    median   = NA_real_,
    lower_90 = NA_real_,
    upper_90 = NA_real_
  )

for (row in seq_len(nrow(psi_calcs))) {
  proj <- psi_calcs$project_n[row]
  t <- psi_calcs$t[row]
  
  col_name <- paste0("alpha_proj_t_psi[", proj, ",", t, "]")
  
  logit_psi <- alpha_psi_draws + alpha_proj_t_psi_draws[, col_name]
  
  psi_calcs$median[row]   <- plogis(median(logit_psi))
  psi_calcs$lower_90[row] <- plogis(quantile(logit_psi, 0.05))
  psi_calcs$upper_90[row] <- plogis(quantile(logit_psi, 0.95))
}

psi_calcs2 <- psi_calcs %>%
  mutate(
    occasion = factor(t + 1, labels = det_colnames[-1])  # t+1: exit happens between t and t+1
  ) %>% 
  left_join(
    ., 
    yp_key %>% select(project, project_n, project_label) %>% distinct(),
    by = "project_n"
  ) %>% 
  left_join(., occasion_key, by = "occasion")

psi_t <- ggplot(psi_calcs2, aes(x = occasion_f, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_point() +
  facet_wrap(~ project_label) +
  labs(
    x = "Detection Occasion (Days Post-Release)",
    y = "Exit Probability"
  ) +
  ggsidekick::theme_sleek() 


## stock group effects
# how does exit probability vary among events
alpha_psi_draws <- as.vector(draws[, "alpha_psi"])
beta_sg_psi_draws <- as.vector(draws[, "beta_sg_terminal_psi"])

psi_calcs_sg <- matrix(NA, nrow = n_draws, ncol = 2)
psi_calcs_sg[, 1] <- plogis(alpha_psi_draws)
psi_calcs_sg[, 2] <- plogis(alpha_psi_draws + beta_sg_psi_draws)

psi_sg <- data.frame(
  psi_diff = plogis(alpha_psi_draws + beta_sg_psi_draws) - plogis(alpha_psi_draws)
  )

psi_sg_hist <- ggplot(psi_sg, aes(x = psi_diff)) +
  geom_density(alpha = 0.4, linewidth = 1, fill = "#E69F00", color = "#D55E00") +
  labs(
    x = "Difference in Exit Probability Between\nHigh/Low Detection Stock Groups",
    y = "Density",
  ) +
  ggsidekick::theme_sleek() 


## date effects 
alpha_psi_draws <- as.vector(draws[, "alpha_psi"])
beta_day_draws <- as.vector(draws[ , "beta_date_psi"])
new_day_seq <- seq(-2.3, 3.05, length = 100)

psi_calcs_day <- matrix(
  NA, nrow = nrow(draws), ncol = length(new_day_seq)
)
for (i in seq_along(new_day_seq)) {
  psi_calcs_day[, i] <- alpha_psi_draws + beta_day_draws * new_day_seq[i]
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
  psi_summary_day$median[i] <- plogis(median(psi_calcs_day[, i]))
  psi_summary_day$lower_90[i] <- plogis(quantile(psi_calcs_day[, i], 0.05))
  psi_summary_day$upper_90[i] <- plogis(quantile(psi_calcs_day[, i], 0.95))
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
psi_calcs_yp <- matrix(NA, nrow = nrow(draws), ncol = n_yr_proj)
for (i in 1:n_yr_proj) {
  col_name <- paste0("alpha_yr_proj_psi[", i, "]")
  psi_calcs_yp[, i] <- draws[, col_name] 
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
    y = "Logit Exit Probability Effect",
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  facet_wrap(~project_label, scales = "free_x") +
  ggsidekick::theme_sleek()


png(here::here("figs", paste("cjs_", file_name, sep = ""), "psi_t.png"), 
    height = 4, width = 5, res = 250, units = "in")
psi_t
dev.off()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "psi_sg_hist.png"), 
    height = 4, width = 5, res = 250, units = "in")
psi_sg_hist 
dev.off()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "psi_day.png"), 
    height = 4, width = 5, res = 250, units = "in")
psi_day
dev.off()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "psi_yp.png"), 
    height = 4, width = 5, res = 250, units = "in")
psi_yp
dev.off()


# AMONG GROUP VARIABILITY ------------------------------------------------------

## i.e. sigmas for all parameters
sigma_draws <- draws[, c("sigma_alpha_t_phi", 
                         "sigma_alpha_yr_proj_phi",
                         "sigma_alpha_proj_t_psi",
                         "sigma_alpha_yr_proj_psi",
                         "sigma_alpha_yr_proj_t_p",
                         "sigma_alpha_proj_hook",
                         "sigma_alpha_proj_hndl",
                         "sigma_alpha_yr_proj_date",
                         "sigma_alpha_yr_proj_fl"
                         )]


sigma_long_post <- sigma_draws %>%
  as.data.frame() %>% 
  pivot_longer(
    cols = everything(),
    names_to = "parameter",
    values_to = "value"
  ) %>%
  mutate(
    # Create cleaner labels
    param_label = case_when(
      parameter == "sigma_alpha_t_phi" ~ "Interval (phi)",
      parameter == "sigma_alpha_yr_proj_phi" ~ "Cohort (phi)",
      parameter == "sigma_alpha_proj_t_psi" ~ "Study x Interval (psi)",
      parameter == "sigma_alpha_yr_proj_psi" ~ "Cohort (psi)",
      parameter == "sigma_alpha_yr_proj_t_p" ~ "Cohort x Interval (p)",
      parameter == "sigma_alpha_proj_hook" ~ "Study (hook inj)",
      parameter == "sigma_alpha_proj_hndl" ~ "Study (hndl inj)",
      parameter == "sigma_alpha_yr_proj_date" ~ "Cohort (date)",
      parameter == "sigma_alpha_yr_proj_fl" ~ "Cohort (fl)"
    ),
    param_type = case_when(
      str_detect(parameter, "phi") ~ "Survival (phi)",
      str_detect(parameter, "psi") ~ "Exit (psi)",
      str_detect(parameter, "p$") ~ "Detection (p)",
      TRUE ~ "submodel"
    ),
    distribution = "Posterior"
  )

# include prior for context
prior_samples <- data.frame(
  sigma_alpha_t_phi = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_yr_proj_phi = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_proj_t_psi = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_yr_proj_psi = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_yr_proj_t_p = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_proj_hook = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_proj_hndl = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_yr_proj_date = rexp(nrow(sigma_draws), rate = 1),
  sigma_alpha_yr_proj_fl = rexp(nrow(sigma_draws), rate = 1)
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
      parameter == "sigma_alpha_yr_proj_phi" ~ "Cohort (phi)",
      parameter == "sigma_alpha_proj_t_psi" ~ "Study x Interval (psi)",
      parameter == "sigma_alpha_yr_proj_psi" ~ "Cohort (psi)",
      parameter == "sigma_alpha_yr_proj_t_p" ~ "Cohort x Interval (p)",
      parameter == "sigma_alpha_proj_hook" ~ "Study (hook inj)",
      parameter == "sigma_alpha_proj_hndl" ~ "Study (hndl inj)",
      parameter == "sigma_alpha_yr_proj_date" ~ "Cohort (date)",
      parameter == "sigma_alpha_yr_proj_fl" ~ "Cohort (fl)"
    ),
    param_type = case_when(
      str_detect(parameter, "phi") ~ "Survival (phi)",
      str_detect(parameter, "psi") ~ "Exit (psi)",
      str_detect(parameter, "p$") ~ "Detection (p)",
      TRUE ~ "submodel"
    ),
    distribution = "Prior"
  )

# Combine
sigma_combined <- bind_rows(sigma_long_post, sigma_long_prior)

sigma <- ggplot(sigma_combined, aes(x = value, fill = distribution, 
                                    color = distribution)) +
  geom_density(alpha = 0.4, linewidth = 1) +
  facet_wrap(~ param_label) +
  labs(
    x = "Variance Parameter Value",
    y = "Density",
    fill = "Distribution",
    color = "Distribution"
  ) +
  xlim(c(0, 8)) +
  scale_fill_manual(values = c("Prior" = "gray50", "Posterior" = "#E69F00")) +
  scale_color_manual(values = c("Prior" = "gray30", "Posterior" = "#D55E00")) +
  ggsidekick::theme_sleek() +
  theme(
    legend.position = "bottom"
  )

png(here::here("figs", paste("cjs_", file_name, sep = ""), "sigma.png"), 
    height = 6.5, width = 5, res = 250, units = "in")
sigma
dev.off()


# SURVIVAL SUBMODEL ------------------------------------------------------------

ord_logistic_probs <- function(mu, cuts) {
  cum_p <- c(plogis(cuts - mu), 1)
  diff(c(0, cum_p))
}

injury_labels <- c("Negligible", "Moderate", "Severe")[seq_len(n_injury)] 
new_fl_seq <- seq(-2.3, 2.4, length = 100)
n_draws <- nrow(draws)
n_injury <- length(unique(det_dat$hook_inj))


beta_fl_hook_draws <- as.vector(draws[, "beta_fl_hook"])
beta_fl_hndl_draws <- as.vector(draws[, "beta_fl_hndl"])

# Cutpoints: c_hook[1], c_hook[2], ... (ordered[n_injury-1] in Stan)
c_hook_draws <- as.matrix(draws[, paste0("c_hook[", seq_len(n_injury - 1), "]")])
c_hndl_draws <- as.matrix(draws[, paste0("c_hndl[", seq_len(n_injury - 1), "]")])

# Year-project random intercepts for injury submodels
alpha_proj_hook_draws <- as.matrix(
  draws[, paste0("alpha_proj_hook[", seq_len(n_proj), "]")]
)
alpha_proj_hndl_draws <- as.matrix(
  draws[, paste0("alpha_proj_hndl[", seq_len(n_proj), "]")]
)

beta_summary <- data.frame(
  parameter = c("beta_fl_hook", "beta_fl_hndl"),
  source = c("hook", "hndl"),
  median = c(median(beta_fl_hook_draws), median(beta_fl_hndl_draws)),
  lower_90 = c(quantile(beta_fl_hook_draws, 0.05), quantile(beta_fl_hndl_draws, 0.05)),
  upper_90 = c(quantile(beta_fl_hook_draws, 0.95), quantile(beta_fl_hndl_draws, 0.95))
)

phi_beta_inj <- ggplot(beta_summary, aes(x = source, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  labs(
    x = "Injury Type",
    y = expression(beta[fl])
  ) +
  ggsidekick::theme_sleek()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "inj_beta_fl.png"),
    height = 4, width = 4, res = 250, units = "in")
phi_beta_inj
dev.off()


# Marginalised over cutpoint uncertainty; averaged over year-project intercepts
build_fl_probs <- function(beta_draws, cuts_draws, fl_seq) {
  # Returns long data frame: fl_z × category → median + 90% CI
  prob_calcs <- array(NA, dim = c(n_draws, length(fl_seq), n_injury))
  
  for (i in seq_along(fl_seq)) {
    mu <- beta_draws * fl_seq[i]   # n_draws-length vector
    for (d in seq_len(n_draws)) {
      prob_calcs[d, i, ] <- ord_logistic_probs(mu[d], cuts_draws[d, ])
    }
  }
  
  do.call(rbind, lapply(seq_len(n_injury), function(k) {
    data.frame(
      fl_z = fl_seq,
      category = k,
      median = apply(prob_calcs[, , k], 2, median),
      lower_90 = apply(prob_calcs[, , k], 2, quantile, probs = 0.05),
      upper_90 = apply(prob_calcs[, , k], 2, quantile, probs = 0.95)
    )
  }))
}

fl_probs_hook <- build_fl_probs(beta_fl_hook_draws, c_hook_draws, new_fl_seq) |>
  mutate(fl = (fl_z * sd(det_dat$fl)) + mean(det_dat$fl),
         injury_label = factor(category, labels = injury_labels))

fl_probs_hndl <- build_fl_probs(beta_fl_hndl_draws, c_hndl_draws, new_fl_seq) |>
  mutate(fl = (fl_z * sd(det_dat$fl)) + mean(det_dat$fl),
         injury_label = factor(category, labels = injury_labels))

inj_fl_probs_hook <- ggplot(fl_probs_hook,
                       aes(x = fl, y = median,
                           colour = injury_label, fill = injury_label)) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.9) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(1)) +
  labs(
    x = "Fork Length",
    y = "P(injury = k)",
    colour = "Hooking Injury Severity",
    fill = "Hooking Injury Severity"
  ) +
  ggsidekick::theme_sleek() +
  scale_fill_viridis_d() +
  scale_colour_viridis_d() +
  scale_x_continuous(
    expand = c(0, 0)
  ) +
  theme(legend.position = "top")

png(
  here::here("figs", paste("cjs_", file_name, sep = ""), "inj_fl_probs_hook.png"),
  height = 4, width = 4.5, res = 250, units = "in"
  )
inj_fl_probs_hook
dev.off()



# visualize effect of hook gap and hook gap:fl interaction on hooking injuries
beta_gap_hook_draws <- as.vector(draws[, "beta_gap_hook_within"])
beta_fl_hook_draws  <- as.vector(draws[, "beta_fl_hook"])
beta_int_hook_draws <- as.vector(draws[, "beta_int_hook"])

# Representative FL levels, expressed on the z-scale used in the model
fl_quantiles <- quantile(det_dat$fl, probs = c(0.1, 0.5, 0.9))
fl_z_levels <- (fl_quantiles - mean(det_dat$fl)) / sd(det_dat$fl)
fl_labels <- paste0(
  round(fl_quantiles), " mm (", c("10th", "50th", "90th"), " pctile)"
  )

new_gap_seq <- seq(
  min(det_dat$hook_gap_within), max(det_dat$hook_gap_within), length = 100
  )
prob_calcs_gap <- array(
  NA, dim = c(n_draws, length(new_gap_seq), length(fl_z_levels), n_injury)
  )

for (f in seq_along(fl_z_levels)) {
  fl_val <- fl_z_levels[f]
  for (i in seq_along(new_gap_seq)) {
    mu <- beta_gap_hook_draws * new_gap_seq[i] +
      beta_fl_hook_draws  * fl_val +
      beta_int_hook_draws * new_gap_seq[i] * fl_val
    for (d in seq_len(n_draws)) {
      prob_calcs_gap[d, i, f, ] <- ord_logistic_probs(mu[d], c_hook_draws[d, ])
    }
  }
}

gap_probs_hook <- do.call(rbind, lapply(seq_len(n_injury), function(k) {
  do.call(rbind, lapply(seq_along(fl_z_levels), function(f) {
    data.frame(
      hook_gap_z = new_gap_seq,
      category = k,
      fl_level = fl_labels[f],
      median = apply(prob_calcs_gap[, , f, k], 2, median),
      lower_90 = apply(prob_calcs_gap[, , f, k], 2, quantile, probs = 0.05),
      upper_90 = apply(prob_calcs_gap[, , f, k], 2, quantile, probs = 0.95)
    )
  }))
})) |>
  mutate(hook_gap = (hook_gap_z * sd(det_dat$hook_gap)) + mean(det_dat$hook_gap),
         injury_label = factor(category, labels = injury_labels),
         fl_level = factor(fl_level, levels = fl_labels))

png(here::here("figs", paste("cjs_", file_name, sep = ""), 
               "inj_hook_gap_probs.png"),
    height = 3.75, width = 7.5, res = 250, units = "in")
ggplot(gap_probs_hook,
       aes(x = hook_gap, y = median, colour = injury_label, fill = injury_label)) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ fl_level) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(1)) +
  labs(x = "Hook Gap (mm)", y = "P(injury = k)", 
       colour = "Hooking Injury Severity", fill = "Hooking Injury Severity") +
  ggsidekick::theme_sleek() +
  scale_fill_viridis_d() +
  scale_colour_viridis_d() +
  scale_x_continuous(
    expand = c(0, 0)
  ) +
  theme(legend.position = "top")
dev.off()


hook_gap_median <- ggplot(
  gap_probs_hook %>% filter(fl_level == fl_labels[2]),
  aes(x = hook_gap, y = median, colour = injury_label, fill = injury_label)
) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.9) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(1)) +
  labs(x = "Hook Gap (mm)", y = "P(injury = k)", 
       colour = "Hooking Injury Severity", fill = "Hooking Injury Severity") +
  ggsidekick::theme_sleek() +
  scale_fill_viridis_d() +
  scale_colour_viridis_d() +
  scale_x_continuous(
    expand = c(0, 0)
  ) +
  theme(legend.position = "top")


# as above but with date
new_day_seq <- seq(-1.96, 1.76, length = 100)

beta_date_hook_draws <- as.vector(draws[, "beta_date_hook"])
beta_date_hndl_draws <- as.vector(draws[, "beta_date_hndl"])

beta_date_summary <- data.frame(
  parameter = c("beta_date_hook", "beta_date_hndl"),
  source = c("hook", "hndl"),
  median = c(median(beta_date_hook_draws), median(beta_date_hndl_draws)),
  lower_90 = c(quantile(beta_date_hook_draws, 0.05), quantile(beta_date_hndl_draws, 0.05)),
  upper_90 = c(quantile(beta_date_hook_draws, 0.95), quantile(beta_date_hndl_draws, 0.95))
)

phi_beta_date_inj <- ggplot(beta_date_summary, aes(x = source, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  labs(
    x = "Injury Type",
    y = expression(beta[date])
  ) +
  ggsidekick::theme_sleek()

png(here::here("figs", paste("cjs_", file_name, sep = ""), "inj_beta_date.png"),
    height = 4, width = 4, res = 250, units = "in")
phi_beta_date_inj
dev.off()



# Marginalised over cutpoint uncertainty; averaged over year-project intercepts
build_yday_probs <- function(beta_draws, cuts_draws, yday_seq) {
  # Returns long data frame: yday_z × category → median + 90% CI
  prob_calcs <- array(NA, dim = c(n_draws, length(yday_seq), n_injury))
  
  for (i in seq_along(yday_seq)) {
    mu <- beta_draws * yday_seq[i]   # n_draws-length vector
    for (d in seq_len(n_draws)) {
      prob_calcs[d, i, ] <- ord_logistic_probs(mu[d], cuts_draws[d, ])
    }
  }
  
  do.call(rbind, lapply(seq_len(n_injury), function(k) {
    data.frame(
      yday_z = yday_seq,
      category  = k,
      median = apply(prob_calcs[, , k], 2, median),
      lower_90  = apply(prob_calcs[, , k], 2, quantile, probs = 0.05),
      upper_90  = apply(prob_calcs[, , k], 2, quantile, probs = 0.95)
    )
  }))
}

yday_probs_hook <- build_yday_probs(
  beta_date_hook_draws, c_hook_draws, new_day_seq
  ) |>
  mutate(source = "hook",
         yday = (yday_z * sd(det_dat$yday)) + mean(det_dat$yday),
         injury_label = factor(category, labels = injury_labels))

yday_probs_hndl <- build_yday_probs(
  beta_date_hndl_draws, c_hndl_draws, new_day_seq
  ) |>
  mutate(source = "hndl",
         yday = (yday_z * sd(det_dat$yday)) + mean(det_dat$yday),
         injury_label = factor(category, labels = injury_labels))

yday_probs_all <- bind_rows(yday_probs_hook, yday_probs_hndl)

inj_yday_probs <- ggplot(yday_probs_all,
                       aes(x = yday, y = median,
                           colour = injury_label, fill = injury_label)) +
  geom_ribbon(aes(ymin = lower_90, ymax = upper_90), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.9) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(1)) +
  labs(
    x = "Tagging Date",
    y = "P(injury = k)",
    colour = "Injury category",
    fill = "Injury category"
  ) +
  facet_wrap(~source,
             labeller = labeller(
               source = c(hook = "Hooking Injury Severity",
                          hndl = "Handling Injury Severity"))
             ) +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(120, 151, 181, 212, 243),
    labels = format(as.Date(c(120, 151, 181, 212, 243), origin = "2023-01-01"),
                    "%b %d")
  ) +
  scale_fill_viridis_d() +
  scale_colour_viridis_d() +
  ggsidekick::theme_sleek() +
  theme(legend.position = "top")

png(here::here("figs", paste("cjs_", file_name, sep = ""), "inj_yday_probs.png"),
    height = 4, width = 7.5, res = 250, units = "in")
inj_yday_probs
dev.off()


## net effect on handling injuries
beta_net_hndl_draws <- as.vector(draws[, "beta_net_hndl_within"])

net_levels <- c(0, 1)              # 0 = no net (baseline), 1 = net used
net_labels <- c("No net", "Net used")

prob_calcs_net <- array(NA, dim = c(n_draws, length(net_levels), n_injury))

for (g in seq_along(net_levels)) {
  mu <- beta_net_hndl_draws * net_levels[g]   # FL, date, project held at population average (0)
  for (d in seq_len(n_draws)) {
    prob_calcs_net[d, g, ] <- ord_logistic_probs(mu[d], c_hndl_draws[d, ])
  }
}

net_probs_hndl <- do.call(rbind, lapply(seq_len(n_injury), function(k) {
  data.frame(
    net_level = net_labels,
    category  = k,
    median   = apply(prob_calcs_net[, , k], 2, median),
    lower_90 = apply(prob_calcs_net[, , k], 2, quantile, probs = 0.05),
    upper_90 = apply(prob_calcs_net[, , k], 2, quantile, probs = 0.95)
  )
})) |>
  mutate(net_level    = factor(net_level, levels = net_labels),
         injury_label = factor(category, labels = injury_labels))



net_hndl_inj <- ggplot(
  net_probs_hndl,
  aes(x = net_level, y = median, fill = injury_label, group = injury_label)
  ) +
  geom_line(linewidth = 0.9, alpha = 0.6,
            position = position_dodge(width = 0.75) ) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90), 
                  linewidth = 0.9, size = 0.6, shape = 21,
                  position = position_dodge(width = 0.75)) +
  scale_fill_viridis_d() +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(1)) +
  labs(x = NULL, y = "P(injury = k)", fill = "Injury Severity") +
  ggsidekick::theme_sleek() +
  theme(legend.position = "top")

png(here::here("figs", paste("cjs_", file_name, sep = ""), 
               "inj_net_probs.png"),
    height = 4, width = 4.5, res = 250, units = "in")
net_hndl_inj
dev.off()


# build composite for main text
library(cowplot)
p_grid <- plot_grid(
  inj_fl_probs_hook + 
    theme(legend.position = "none", axis.title.y = element_blank()),
  hook_gap_median + 
    theme(legend.position = "none", axis.title.y = element_blank()),
  net_hndl_inj + 
    theme(legend.position = "none", axis.title.y = element_blank()),
  ncol = 1
)

y_label <- ggdraw() + draw_label("P(injury = k)", size = 12, angle = 90)
p_grid2 <- plot_grid(y_label, p_grid, ncol = 2, rel_widths = c(0.04, 1))

inj_legend <- get_legend(net_hndl_inj)


png(here::here("figs", paste("cjs_", file_name, sep = ""), 
               "inj_submodel_main.png"),
    height = 7.75, width = 4, res = 250, units = "in")
plot_grid(inj_legend, p_grid2, ncol = 1, rel_heights = c(0.1, 1))
dev.off()



build_yp_summary <- function(yp_draws, source_label) {
  do.call(rbind, lapply(seq_len(n_proj), function(i) {
    data.frame(
      project_n  = i,
      source = source_label,
      median = median(yp_draws[, i]),
      lower_90 = quantile(yp_draws[, i], 0.05),
      upper_90 = quantile(yp_draws[, i], 0.95)
    )
  }))
}

yp_summary_inj <- bind_rows(
  build_yp_summary(alpha_proj_hook_draws, "hook"),
  build_yp_summary(alpha_proj_hndl_draws, "hndl")
) |>
  left_join(yp_key %>% select(project_n, project_label) %>% distinct(), 
            by = "project_n")

inj_yp <- ggplot(yp_summary_inj, aes(x = project_label, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  labs(
    x = "Project",
    y = "Random intercept (logit scale)"
  ) +
  facet_wrap(~ source,
             labeller = labeller(
               source = c(hook = "Hooking Injury Severity",
                          hndl = "Handling Injury Severity"))
             ) +
  ggsidekick::theme_sleek() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_blank())


png(here::here("figs", paste("cjs_", file_name, sep = ""), "inj_yp_ranef.png"),
    height = 5, width = 7.5, res = 250, units = "in")
inj_yp
dev.off()


## SENSITIVITY ANALSIS ---------------------------------------------------------

fig_dir <- here::here("figs", "cjs_v4.7_sensitivity")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)


draws_15day <- readRDS(
  here::here("data", "model_fits", "draws_v4.7_15day.rds")
)
draws_25day <- readRDS(
  here::here("data", "model_fits", "draws_v4.7_25day.rds")
)
draws_50day <- readRDS(
  here::here("data", "model_fits", "draws_v4.7_50day.rds")
)


## calculate cumulative survival of sens analysis relative to reference analysis

cum_surv_foo <- function(draws_in, det_dat_in) {
  n_occ_minus_1 <- det_dat_in %>% 
    select(starts_with("det_")) %>% 
    ncol() - 1
  
  draws_phi <- subset_draws(draws_in, variable = c("alpha_phi", "alpha_t_phi"))
  
  alpha_phi_draws <- as.vector(draws_phi[, "alpha_phi"])
  
  phi_calcs <- matrix(NA, nrow = nrow(draws_phi), ncol = n_occ_minus_1)
  for (t in 1:n_occ_minus_1) {
    col_name <- paste0("alpha_t_phi[", t, "]")
    phi_calcs[, t] <- alpha_phi_draws + draws_phi[, col_name]
  }
  
  # cumulative survival (ignore last stage due to confounding)
  n_draws <- nrow(phi_calcs)
  cum_surv_calcs <- matrix(1, nrow = n_draws, ncol = n_occ_minus_1 + 1)
  
  for (draw in 1:n_draws) {
    # Cumulative product of interval survivals
    cum_surv_calcs[draw, 2:(n_occ_minus_1 + 1)] <- cumprod(
      plogis(phi_calcs[draw, ])
      )
  }
  
  cum_surv_calcs <- cbind(
    rep(1, n_draws),  # Occasion 1: all alive
    t(apply(plogis(phi_calcs), 1, cumprod))  # Cumulative product for each draw
  )
  
  interval_days <- if (any(grepl("past_day25", colnames(det_dat_in)))) {
    # for 25 day matrix
    c(0, 1, 4, 5, 5, 5, 5)  
  } else if (any(grepl("past_day50", colnames(det_dat_in)))) {
    # for 50 day matrix
    c(0, 1, 4, 5, 10, 10, 10, 10)
  } else if (any(grepl("past_day15", colnames(det_dat_in)))) {
    # for 15 day matrix
    c(0, 1, 1, 1, 2, 5, 5)
  }
  days_elapsed <- cumsum(interval_days)     # Cumulative days: 0, 1, 6, 11, 16, 21, 26
  
  
  data.frame(
    occasion = 1:(n_occ_minus_1 + 1),
    median = apply(cum_surv_calcs, 2, median),
    lower_90 = apply(cum_surv_calcs, 2, quantile, probs = 0.05),
    upper_90 = apply(cum_surv_calcs, 2, quantile, probs = 0.95)
  ) %>% 
    filter(
      !occasion > n_occ_minus_1
    ) %>% 
    mutate(
      day = days_elapsed
    )
}

cum_surv15 <- cum_surv_foo(
  draws_in = draws_15day, det_dat_in = det_dat_list[[1]]
  ) %>% 
  mutate(
    category = "sensitivity"
  )
cum_surv25 <- cum_surv_foo(
  draws_in = draws_25day, det_dat_in = det_dat_list[[2]]
) %>% 
  mutate(
    category = "reference"
  )
cum_surv50 <- cum_surv_foo(
  draws_in = draws_50day, det_dat_in = det_dat_list[[3]]
) %>% 
  mutate(
    category = "sensitivity"
  )

low_sens <- rbind(cum_surv15, cum_surv25) %>% 
  mutate(
    model = "15 day"
  )
high_sens <- rbind(cum_surv25, cum_surv50) %>% 
  mutate(
    model = "50 day"
  )

color_pal <- c("black", "red")
names(color_pal) <- unique(low_sens$category)

cum_phi_t_sens <- rbind(low_sens, high_sens) %>% 
  ggplot(., aes(x = day, y = median)) +
  geom_pointrange(aes(ymin = lower_90, ymax = upper_90, colour = category),
                  alpha = 0.6, position = position_dodge(width = 0.75)) +
  # geom_point(aes(colour = category), size = 3, alpha = 0.6) +
  scale_color_manual(values = color_pal) +
  labs(
    x = "Days Since Tagging",
    y = "Cumulative Survival Probability"
  ) +
  ggsidekick::theme_sleek() +
  facet_wrap(~ model) +
  theme(
    legend.title = element_blank(),
    legend.position = "top"
  )

png(here::here("figs", "cjs_v4.7_sensitivity", "cum_phi_t_sens.png"), 
    height = 3.75, width = 6.5, res = 250, units = "in")
cum_phi_t_sens
dev.off()



## repeat scenarios used above in reference category, but focus on comparing 
# among sens analyses

# same individuals are used for all sens analyses so these values shared
fl_p10 <- unname(
  (quantile(det_dat$fl, 0.10) - mean(det_dat$fl)) / sd(det_dat$fl)
)
date_p10 <- unname(
  (quantile(det_dat$yday, 0.10) - mean(det_dat$yday)) / sd(det_dat$yday)
)
fl_mean <- 0
date_mean <- 0
hooksize_p90 <- unname(quantile(det_dat$hook_gap_within, 0.90))
n_draws <- nrow(draws_15day)

scenario_labels <- c("Reference", "FL", "Date", "Net", "Hook Size",
                     "Pessimistic")

cum_surv_list <- purrr::map2(
  list(draws_15day, draws_25day, draws_50day),
  det_dat_list,
  function (x, y) {
    phi_ref <- interval_phi(
      draws_in = x, det_dat_in = y,
      fl = fl_mean, date_z = date_mean,
      hook_eff = rep(0, n_draws), hndl_eff = rep(0, n_draws)
    )
    phi_fl <- interval_phi_implied(
      draws_in = x, det_dat_in = y, fl = fl_p10
    )
    phi_date <- interval_phi_implied(
      draws_in = x, det_dat_in = y, date_z = date_p10
    )
    phi_net <- interval_phi_implied(
      draws_in = x, det_dat_in = y, net_val = 1
    )
    phi_hook <- interval_phi_implied(
      draws_in = x, det_dat_in = y, hooksize_z = hooksize_p90
    )
    phi_pess <- interval_phi_implied(
      draws_in = x, det_dat_in = y,
      fl = fl_p10, date_z = date_p10, net_val = 1, hooksize_z = hooksize_p90
    )

    # output 1: summary of each scenario
    cum_surv_scenarios <- bind_rows(
      cum_surv_penultimate(phi_ref, scenario_labels[1], summarize = TRUE),
      cum_surv_penultimate(phi_fl, scenario_labels[2], summarize = TRUE),
      cum_surv_penultimate(phi_date, scenario_labels[3], summarize = TRUE),
      cum_surv_penultimate(phi_net, scenario_labels[4], summarize = TRUE),
      cum_surv_penultimate(phi_hook, scenario_labels[5], summarize = TRUE),
      cum_surv_penultimate(phi_pess, scenario_labels[6], summarize = TRUE)
    ) %>%
      mutate(label = factor(label, levels = scenario_labels))

    # output 2 calculate difference relative to reference and save
    cum_surv_diff <- bind_rows(
      cum_surv_difference(phi_fl, phi_ref, label = scenario_labels[2]),
      cum_surv_difference(phi_date, phi_ref, label = scenario_labels[3]),
      cum_surv_difference(phi_net, phi_ref, label = scenario_labels[4]),
      cum_surv_difference(phi_hook, phi_ref, label = scenario_labels[5]),
      cum_surv_difference(phi_pess, phi_ref, label = scenario_labels[6])
    ) %>%
      mutate(label = factor(label, levels = scenario_labels))

    list(
      scenario_summary = cum_surv_scenarios,
      difference_summary = cum_surv_diff
    )
  }
)

names(cum_surv_list) <- c("day15", "day25", "day50")
saveRDS(cum_surv_list,
        here::here("data", "cumulative_surv_scenarios_sens.rds")
        )

cum_surv_list <- readRDS(here::here("data", "cumulative_surv_scenarios_sens.rds"))

# read in reference data from above

cum_surv_all <- list(cum_surv_list$day15$scenario_summary %>% 
       mutate(
         duration = "15 day"
       ),
     cum_surv_list$day50$scenario_summary %>% 
       mutate(
         duration = "50 day"
       ),
     cum_surv_list$day25$scenario_summary %>% 
       mutate(
         duration = "25 day"
       )
     ) %>% 
  bind_rows()


scenario_cols <- setNames(
  rev(RColorBrewer::brewer.pal(6, "RdYlBu")),
  scenario_labels
)

cum_phi_scenarios <- ggplot(
  cum_surv_all,
  aes(x = duration, y = median, fill = label)
) +
  geom_pointrange(
    aes(ymin = lower_90, ymax = upper_90),
    linewidth = 0.9, size = 0.9, shape = 21
  ) +
  scale_fill_manual(values = scenario_cols, guide = "none") +
  labs(x = NULL, 
       y = "Cumulative Survival Probability\n(to penultimate interval)") +
  ggsidekick::theme_sleek() + 
  facet_wrap(~label)

png(here::here("figs", "cjs_v4.7_sensitivity", "cum_phi_scenario.png"), 
    height = 4.5, width = 5.5, res = 300, units = "in")
cum_phi_scenarios
dev.off()


cum_phi_reference <- ggplot(
  cum_surv_all %>% filter(label == "Reference"),
  aes(x = duration, y = median)
) +
  geom_pointrange(
    aes(ymin = lower_90, ymax = upper_90),
    linewidth = 0.9, size = 0.9
  ) +
  # scale_fill_manual(values = scenario_cols, guide = "none") +
  labs(x = NULL, 
       y = "Cumulative Survival Probability\n(to penultimate interval)") +
  ggsidekick::theme_sleek() 

png(here::here("figs", "cjs_v4.7_sensitivity", "cum_phi_reference.png"), 
    height = 4, width = 4, res = 300, units = "in")
cum_phi_reference
dev.off()


cum_surv_diff <- list(
  cum_surv_list$day15$difference_summary %>% 
    mutate(
      duration = "15 day"
    ),
  cum_surv_list$day50$difference_summary %>% 
    mutate(
      duration = "50 day"
    ),
  cum_surv_list$day25$difference_summary %>% 
    mutate(
      duration = "25 day"
    )
) %>% 
  bind_rows()


cum_phi_diff <- ggplot(
  cum_surv_diff,
  aes(x = duration, y = median, fill = label)
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(
    aes(ymin = lower_90, ymax = upper_90),
    linewidth = 0.7, size = 0.8, shape = 21
  ) +
  scale_fill_manual(values = scenario_cols, guide = "none") +
  facet_wrap(~ label) +
  labs(x = NULL, y = "Difference from Reference") +
  ggsidekick::theme_sleek()

png(here::here("figs", "cjs_v4.7_sensitivity", "cum_phi_difference.png"), 
    height = 4.5, width = 5.5, res = 300, units = "in")
cum_phi_diff
dev.off()
