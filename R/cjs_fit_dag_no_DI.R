### CJS Model Fit - no Discovery Islands
## Aug 26, 2026
## Fit equivalent model to cjs_fit_dag, excluding UBC tags deployed in Discovery
# Islands to test whether estimated trends are similar


library(tidyverse)
library(cmdstanr)
library(posterior)


det_mat_list <- readRDS(
  here::here(
    "data", "detections_matrix_list.rds"
  )
)


## import biological data
det_dat_list <- purrr::map(
  det_mat_list,
  function (x) {
    x %>% 
      filter(
        !project %in% c("cr-jdf", "cr")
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


# focus on 50 day 
det_dat <- det_dat_list$det_mat_50

# label keys
yp_key <- det_dat %>% 
  select(year, project, project_n, year_project, yr_proj = year_project_n) %>% 
  arrange(year, project) %>% 
  distinct() %>% 
  mutate(
    project_label = case_when(
      project == "cr-bam" ~ "Barkley\nSound",
      project == "cr-bute" ~ "Bute\nInlet",
      project == "msf" ~ "Eastern\nJuan de Fuca",
      project == "cr-psc" ~ "Western\nJuan de Fuca"
    ),
    year_project_label = paste(project_label, year, sep = "\n")
  )



# identify detection timestamp columns (variable based on input matrix) and
# clean for use as factor levels
det_colnames_list <- purrr::map(
  det_mat_list, 
  ~ colnames(.x) %>% 
    grep("^det_", x = ., value = TRUE) %>% 
    sub("^det_", "", x = .)
)
det_colnames <- det_colnames_list[[3]]

det_dat_long <- det_dat %>% 
  pivot_longer(
    cols = starts_with("det_"), names_to = "interval", values_to = "obs",
    names_prefix = "det_"
  ) %>% 
  mutate(
    interval = factor(
      interval,
      levels = det_colnames_list[[3]]
    ),
    interval_n = as.numeric(interval)
  ) 


## FIT -------------------------------------------------------------------------


file_names <- paste("v4.6", c("15day", "25day", "50day"), sep = "_") #v4.6_25day

fit_foo <- function(det_dat, mod_name = "v4.6") {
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
  
  model_file <- here::here("stan", "msf-cjs-v4.6.stan")
  mod <- cmdstan_model(model_file)
  
  # TODO: bump up sampling for final run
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

fit_50day <- fit_foo(det_dat_list$det_mat_50, mod_name = "v4.6")

draws <- fit_50day$draws(format = "draws_matrix")

file_name <- "v4.6_50day_no_disc_isl"

# save draws
saveRDS(draws,
        here::here("data", "model_fits",
                   paste("draws_", file_name, ".rds", sep = "")))


# check n_eff/rhat
summary_all <- fit_50day$summary()
summary_all %>% 
  filter(ess_bulk < 1000 | ess_tail < 1000 | rhat > 1.01) %>% 
  print(n = Inf)
#alpha_p currently ahs 750 bulk, all others pass



n_yr_proj <- length(unique(det_dat$year_project_n))
n_occ_minus_1 <- length(det_colnames) - 1

fig_dir <- here::here("figs", paste0("cjs_", file_name))
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

occasion_key <- data.frame(
  occasion_f = factor(c("1", "5", "10", "20", "30", "40", ">50"),
                      levels = c("1", "5", "10", "20", "30", "40", ">50"))
) %>% 
  mutate(
    occasion = ifelse(
      occasion_f == ">50", "past_day50", paste("day", occasion_f, sep = "")
    ) 
  )


## EXPLORE POSTERIOR -----------------------------------------------------------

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
    year_project_label = str_replace_all(year_project_label, "\n", " ")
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
  facet_wrap(~year_project_label) +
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
