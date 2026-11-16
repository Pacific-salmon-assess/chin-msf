## SENSITIVITY ANALSIS 
# Use models fit in cjs_fit_dag.R to generate sensitivity analysis figs

library(tidyverse)
library(rethinking)

source(here::here("R", "helper_func.R"))


model_name <- "4.8"
fig_path <- paste("cjs_", model_name, "_sensitivity", sep = "")

fig_dir <- here::here("figs", fig_path)
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)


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

# posterior draws
draws_15day <- readRDS(
  here::here("data", "model_fits", "draws_v4.8_15day.rds")
)
draws_25day <- readRDS(
  here::here("data", "model_fits", "draws_v4.8_25day.rds")
)
draws_50day <- readRDS(
  here::here("data", "model_fits", "draws_v4.8_50day.rds")
)


## calculate cumulative survival of sens analysis relative to reference analysis

cum_surv_foo <- function(draws_in, det_dat_in) {
  n_occ_minus_1 <- det_dat_in %>% 
    select(starts_with("det_")) %>% 
    ncol() - 1
  
  phi_mat_t <- interval_phi_implied(draws_in, det_dat_in, fl = 0, date_z = 0, 
                                    net_val = NULL, hooksize_z = 0)
  
  n_draws <- nrow(phi_mat_t)
  cum_surv_calcs <- matrix(1, nrow = n_draws, ncol = n_occ_minus_1 + 1)
  
  for (draw in 1:n_draws) {
    cum_surv_calcs[draw, 2:(n_occ_minus_1 + 1)] <- cumprod(phi_mat_t[draw, ])
  }
  
  cum_surv_calcs <- cbind(
    rep(1, n_draws),  # Occasion 1: all alive
    t(apply(phi_mat_t, 1, cumprod))  # Cumulative product for each draw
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
    lower_90 = apply(cum_surv_calcs, 2, function(x) HPDI(x, prob = 0.9)[1]),
    upper_90 = apply(cum_surv_calcs, 2, function(x) HPDI(x, prob = 0.9)[2])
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
    category = "main"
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
                  alpha = 0.8, position = position_dodge(width = 0.75)) +
  geom_hline(aes(yintercept = 0.87), lty = 3) +
  geom_hline(aes(yintercept = 0.85), lty = 2) +
  scale_color_manual(values = color_pal) +
  labs(
    x = "Days Since Tagging",
    y = "Cumulative Survival Probability"
  ) +
  ggsidekick::theme_sleek() +
  facet_wrap(~ model, scales = "free_x") +
  theme(
    legend.title = element_blank(),
    legend.position = "top"
  )

png(here::here("figs", fig_path, "cum_phi_t_sens.png"), 
    height = 3.75, width = 6.5, res = 250, units = "in")
cum_phi_t_sens
dev.off()



## repeat scenarios used above in reference category, but focus on comparing 
# among sens analyses

# same individuals are used for all sens analyses so these values shared
fl_p10 <- unname(quantile(det_dat_list[[1]]$fl_z, 0.10))
fl_p90 <- unname(quantile(det_dat_list[[1]]$fl_z, 0.90))
date_p10 <- unname(quantile(det_dat_list[[1]]$yday_z, 0.10))
date_p90 <- unname(quantile(det_dat_list[[1]]$yday_z, 0.90))
hooksize_p10 <- unname(quantile(det_dat_list[[1]]$hook_gap_within, 0.10))
hooksize_p90 <- unname(quantile(det_dat_list[[1]]$hook_gap_within, 0.90))
n_draws <- nrow(draws_15day)

scenario_labels <- c("FL", "Date", "Net", "Hook Size",
                     "Pessimistic", "Optimistic")

cum_surv_list <- purrr::map2(
  list(draws_15day, draws_25day, draws_50day),
  det_dat_list,
  function (x, y) {
    phi_ref <- interval_phi(
      draws_in = x, det_dat_in = y,
      fl = 0, date_z = 0,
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
    phi_opt <- interval_phi_implied(
      draws_in = x, det_dat_in = y, 
      fl = fl_p90, date_z = date_p90, net_val = 0, hooksize_z = hooksize_p10
    )
    
    # output 1: summary of each scenario
    cum_surv_scenarios <- bind_rows(
      cum_surv_penultimate(phi_opt, scenario_labels[6], summarize = TRUE),
      cum_surv_penultimate(phi_fl, scenario_labels[1], summarize = TRUE),
      cum_surv_penultimate(phi_date, scenario_labels[2], summarize = TRUE),
      cum_surv_penultimate(phi_net, scenario_labels[3], summarize = TRUE),
      cum_surv_penultimate(phi_hook, scenario_labels[4], summarize = TRUE),
      cum_surv_penultimate(phi_pess, scenario_labels[5], summarize = TRUE)
    ) %>%
      mutate(label = factor(label, levels = scenario_labels))
    
    # output 2 calculate difference relative to reference and save
    cum_surv_diff <- bind_rows(
      cum_surv_difference(phi_opt, phi_ref, label = scenario_labels[6]),
      cum_surv_difference(phi_fl, phi_ref, label = scenario_labels[1]),
      cum_surv_difference(phi_date, phi_ref, label = scenario_labels[2]),
      cum_surv_difference(phi_net, phi_ref, label = scenario_labels[3]),
      cum_surv_difference(phi_hook, phi_ref, label = scenario_labels[4]),
      cum_surv_difference(phi_pess, phi_ref, label = scenario_labels[5])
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

cum_surv_all <- list(
  cum_surv_list$day15$scenario_summary %>% 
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
  # rev(RColorBrewer::brewer.pal(6, "RdYlBu")),
  c(rep("black", times = 4), "red", "blue"),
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

png(here::here("figs", fig_path, "cum_phi_scenario.png"), 
    height = 4.5, width = 5.5, res = 300, units = "in")
cum_phi_scenarios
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

png(here::here("figs", fig_path, "cum_phi_difference.png"), 
    height = 4.5, width = 5.5, res = 300, units = "in")
cum_phi_diff
dev.off()


# greater than 87%
phi_ref_15 <- interval_phi_implied(
  draws_in = draws_15day, det_dat_in = det_dat_list[[1]],
  fl = fl_mean, date_z = date_mean
)
mat_15 <- cum_surv_penultimate(phi_ref_15, summarize = FALSE) 
length(which(mat_15 > 0.87)) / length(mat_15)
length(which(mat_15 > 0.85)) / length(mat_15)

phi_ref_50 <- interval_phi_implied(
  draws_in = draws_50day, det_dat_in = det_dat_list[[3]],
  fl = fl_mean, date_z = date_mean
)
mat_50 <- cum_surv_penultimate(phi_ref_50, summarize = FALSE) 
length(which(mat_50 > 0.87)) / length(mat_50)
length(which(mat_50 > 0.85)) / length(mat_50)

