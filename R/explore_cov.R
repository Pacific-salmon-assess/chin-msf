## Covariate Explore
# Dec 17, 2205
# Examine covariates relevant to CJS models prioritizing variables with direct
# effect on survival, then those with indirect effect


library(tidyverse)


dat <- readRDS(
  here::here("data", "msf_psl_clean.rds")
) %>% 
  mutate(
    yday = lubridate::yday(date),
    # convert F to C
    sst = ifelse(
      project == "msf",
      (sst - 32) * 5 / 9,
      sst
    )
  )


## BODY SIZE 
ggplot(dat, aes(x = project, y = fl)) +
  geom_boxplot() +
  ggsidekick::theme_sleek()


## LIPID
ggplot(dat, aes(x = project, y = lipid)) +
  geom_boxplot() +
  ggsidekick::theme_sleek()

dat %>% 
  mutate(
    energy_score = ifelse(is.na(lipid), "missing", "measured")
  ) %>% 
  group_by(project, year, energy_score) %>% 
  tally()


## TAGGING DATE
ggplot(dat, aes(x = project, y = yday)) +
  geom_boxplot() +
  ggsidekick::theme_sleek()


## TAGGING DATE
ggplot(dat, aes(x = project, y = sst)) +
  geom_boxplot() +
  ggsidekick::theme_sleek()

ggplot(dat, aes(x = yday, y = sst)) +
  geom_point() +
  ggsidekick::theme_sleek() +
  facet_wrap(~project)


## INJURIES
ggplot(dat, aes(x = as.factor(fin_sev), y = fin_num)) +
  geom_boxplot() +
  ggsidekick::theme_sleek()

ggplot(dat, aes(x = project, fill = factor(fin_sev))) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(
    y = "Proportion",
    fill = "Category"
  )

ggplot(dat, aes(x = project, fill = factor(hook_wound))) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(
    y = "Proportion",
    fill = "Category"
  )

ggplot(dat, aes(x = project, fill = factor(bleed))) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(
    y = "Proportion",
    fill = "Category"
  )

ggplot(dat, aes(x = project, fill = factor(eye_wound))) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(
    y = "Proportion",
    fill = "Category"
  )

ggplot(dat, aes(x = project, fill = factor(scale_loss))) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(
    y = "Proportion",
    fill = "Category"
  )
