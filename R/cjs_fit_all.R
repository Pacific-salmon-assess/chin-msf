### CJS Model Fit
## Jan 14, 2026
## Fit relatively simple CJS model outside causal inference framework
## Adapt msf-cjs-v3.1 to msf-cjs-v3.2 by adding FEs for study and fork length on
## survival as well fixed effects for study-year on detection probability (remove
## stock effects)


library(tidyverse)
library(cmdstanr)


## import biological data
det_dat <- readRDS(
  here::here(
    "data", "detections_matrix.rds"
  )
) %>% 
  # for now exclude Bamfield and Bute due to missing detections
  filter(
    !project %in% c("cr-bam", "cr-bute")
  ) %>% 
  mutate(
    year_project = paste(year, project, sep = "_") %>% 
      as.factor(),
    yday_z = scale(yday) %>%
      as.numeric(),
    fl_z = scale(fl) %>% 
      as.numeric()
  )


det_dat %>% 
  pivot_longer(
    cols = starts_with("det_"), names_to = "interval", values_to = "obs",
    names_prefix = "det_"
    ) %>% 
  mutate(
    interval = factor(
      interval,
      levels = c("release", "day1", "day5", "day10", 
                 "day15", "day20", "past_day20")
    ),
    obs = factor(
      obs,
      levels = c(0, 1, 2, -1),
      labels = c("unobs", "obs", "first_exit", "exit"))
  ) %>% 
  ggplot(., aes(x = interval, fill = obs)) +
  geom_bar(position = "fill") +
  facet_wrap(~ project) +
  scale_y_continuous(labels = scales::percent) +
  theme_minimal()


## model set up ----------------------------------------------------------------

n_individuals <- length(unique(det_dat$fish))
y <- det_dat %>% 
  select(
    starts_with("det_")
  ) %>% 
  as.matrix()
n_occasions <- ncol(y)
n_yr_proj <- length(unique(det_dat$year_project))
yr_proj <- det_dat$year_project
tag_date_z <- det_dat$yday_z
fl_z <- det_dat$fl_z
n_injury <- length(unique(det_dat$new_inj))
injury <- det_dat$new_inj
alpha_injury <- c(2, 3, 3) # data informed asymmetric prior but only weakly informative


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
  alpha_injury = c(2, 3, 3) # data informed asymmetric prior but only weakly informative
)