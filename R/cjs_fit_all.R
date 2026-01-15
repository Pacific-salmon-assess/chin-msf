### CJS Model Fit
## Jan 14, 2026
## Fit relatively simple CJS model outside causal inference framework
## Adapt msf-cjs-v3.1 to msf-cjs-v3.2 by adding FEs for study and fork length on
## survival as well fixed effects for study-year on detection probability (remove
## stock effects)


library(tidyverse)
library(cmdstanr)


## import biological data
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
    ),
    # define new injury score (discuss with KZ and SJ)
    new_inj = case_when(
      eye_wound > 1 ~ 3,
      natural_wound == 3 | hook_wound == 3 | fin_sev == 3 | fin_num > 5 ~ 2,
      eye_wound == 1 | natural_wound == 2 | hook_wound == 2 | fin_sev == 2 ~ 1,
      TRUE ~ 0
    )
  ) %>%
  # remove 2025 releases for now (incomplete detections)
  filter(
    !year == "2025"
  )

dat %>% group_by(new_inj) %>% tally()


bute_det <- readRDS(
  here::here(
    "data", "ubc", "psl_bute_dets.RDS"
  )
)
