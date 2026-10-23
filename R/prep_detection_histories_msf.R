### Generate individual detection histories for MSF data
## Construct binary detection histories for each tagged individual accounting
## for exit status
## July 28, 2025

library(tidyverse)
library(mapdata)


# Import all fish tagdata
dat <- readRDS(
  here::here("data", "msf_psl_clean.rds")
) %>% 
  rename(agg = agg_name) %>% 
  mutate(
    agg = ifelse(grepl("CAPILANO", stock), "ECVI", agg),
    stock_group = ifelse(grepl("Fraser", agg), "Fraser", agg),
    yday = lubridate::yday(date),
    # convert F to C
    sst = ifelse(
      project == "msf",
      (sst - 32) * 5 / 9,
      sst
    ),
    # fill in missing hook gaps
    hook_gap = case_when(
      is.na(hook_gap) & hook_size == "3" ~ 14, #median for all size 3
      is.na(hook_gap) & hook_size == "2" ~ 12, #arbitrary step down (only 3 obs so small effect)
      TRUE ~ hook_gap
    ),
    net_use = ifelse(
      treatment == "0", "no", "yes"
    ),
    # define new injury score (discuss with KZ and SJ)
    hook_inj = case_when(
      eye_wound > 1 | bleed == 3 | hook_wound == 3 ~ 2,
      bleed == 2 | hook_wound == 2 | eye_wound == 1 ~ 1,
      TRUE ~ 0
    ),
    hndl_inj = case_when(
      scale_loss == 3 | fin_num > 5 | fin_sev == 3 ~ 2,
      scale_loss == 2 | fin_sev == 2 | fin_num > 3 ~ 1,
      TRUE ~ 0
    ),
    hndl_inj2 = case_when(
      scale_loss == 3 ~ 2,
      scale_loss == 2 ~ 1,
      TRUE ~ 0
    ),
    hndl_inj3 = case_when(
      fin_num > 5 | fin_sev == 3 ~ 2,
      fin_sev == 2 | fin_num > 3 ~ 1,
      TRUE ~ 0
    ),
    acoustic_year = paste(acoustic, year, sep = "_"),
    stock_group = case_when(
      stock_group %in% c(
        "NorthBC", "Southern Mainland-Southern Fjords_FA_0.x"
      ) ~ "SOMN",
      stock %in% c("SNOHOMISH_RIVER", "NOOKSACK_RIVER", "SKAGIT_RIVER", 
                   "SKYKOMISH_RIVER") ~ "N_Puget",
      stock_group == "PugetSo" ~ "S_Puget",
      TRUE ~ stock_group
    )
  ) %>%
  filter(
    !is.na(acoustic)
  )


## DETECTIONS DATA -------------------------------------------------------------


# detections from UBC projects 
# Port Renfrew (cr-jdf), Bute Inlet (cr-bute), Discovery Islands (cr),  
# Barkeley (cr-bam), and Sooke (cr-psc)
# cleaned in chinTagging repo
dets_ubc <- readRDS(
  here::here(
    "data", "ubc", "psl_detections_clean.RDS"
  )
) %>% 
  mutate(
    marine = ifelse(receiver == "release", "yes", marine),
    # remove lat/lon from capture events since not available
    latitude = ifelse(receiver == "caught", NaN, latitude),
    longitude = ifelse(receiver == "caught", NaN, longitude)
  ) %>% 
  filter(
    # remove UBC detections currently excluded
    vemco_code %in% dat$vemco_code
  )


dets_dfo1 <- readRDS(here::here("data", "detections_all.RDS"))
dets_dfo <- dets_dfo1 %>% 
  filter(
    # remove DFO detections not associated with MSF tagging work
    vemco_code %in% dat$vemco_code#,
    # remove detections of individual detected over multiple weeks on Beecher
    # array; TRUNCATED VERSION ADDED BACK IN BELOW 
    # !(vemco_code == "62101_2024" & receiver != "release")
  ) 

# combine detections and add region classifiers to ID terminal locations
det_dat1 <- rbind(dets_dfo, dets_ubc) %>% 
  left_join(
    ., 
    dat %>% 
      select(vemco_code, fish, release_time, hook_gap, net_use, hndl_inj,
             hndl_inj2, hndl_inj3,
             hook_inj, stock, stock_group, fl, year, project), 
    by = "vemco_code") %>% 
  mutate(
    det = 1,
    region = case_when(
      marine == "no" | grepl("river", region) | grepl("fraser", region) ~ 
        "in_river",
      longitude < -125.5 & latitude < 50 ~ "wcvi",
      longitude < -125.5 & latitude > 50 ~ "qcs",
      # define southgate and homathko as in_river
      latitude > 50.81 & latitude < 51 & longitude > -125 & longitude < -124.4 ~
        "in_river",
      longitude < -124 & latitude > 49.3 ~ "nsog",
      longitude > -123.5 & longitude < -122.75 & 
        latitude > 48 ~ "ssog",
      longitude > -123.65 & longitude < -123 & 
        latitude > 48.5 ~ "ssog",
      longitude <= -124.46 & latitude > 48.5 ~ "wcvi",
      longitude > -124.46 & longitude < -123.3 & 
        latitude > 48 &  latitude < 48.6 ~ "jdf",
      longitude > -123.2 & latitude <= 48.14 & 
        latitude > 46.9 ~ "puget",
      longitude < -124.17 & latitude > 46.9 ~ "nwwa",
      # define columbia estuary as in_river
      longitude > -124.02 & latitude < 46.3 ~ "in_river",
      latitude < 47 ~ "swwa_or",
    ),
    terminal = case_when(
      region == "in_river" ~ "yes",
      # define all marine Barkley Sound stations landward of Lonetree/Cous as
      # terminal based on heavy commercial harvest pressure
      station_name %in% c("Cous", "Fueldock", "Harbour_Quay", "HQ", "Lonetree",
      "LT") ~ "yes",
      region == "puget" & latitude < 47.8 & stock_group == "S_Puget" ~ "yes",
      TRUE ~ "no"
    ),
    # adjust release times for two project-years by one hour given large number 
    # of detections relative to release
    release_time = if_else(
      (project == "cr-jdf" & year == "2020") | 
        (project == "cr" & year == "2021"),
      release_time - hours(1),
      release_time
    ),
    #duration in days
    time_since_tag = as.numeric((date_time - release_time) / (60 * 60 * 24)),
    # adjust to be shortly after release
    time_since_tag = ifelse(
      receiver == "release" & time_since_tag < 0, release_time, time_since_tag
    ),
    # one detection at the same time as release, adjust by small amount
    time_since_tag = ifelse(
     time_since_tag <= 0 & receiver != "release", 
     release_time + 0.01, 
     time_since_tag
    ),
    marine_harvest = case_when(
      receiver == "caught" & marine == "yes" ~ "yes",
      TRUE ~ NA
    ),
    # manually define one Beecher Bay tag plus suspicious DI and Bute tags as
    # confirmed mortalities and filter subsequent detections 
    # NOTE: thinning leads to slight biases in survival rates because true 
    # state is not "known" in model, but best option given small sample size
    presumed_dead = case_when(
      vemco_code %in% c("62101_2024", "5111_2022", "46183_2021", "46174_2021",
                        "47269_2021", "47274_2021", "47270_2021") & 
        time_since_tag > 0.25 ~ "yes", 
      vemco_code == "46195_2021" & time_since_tag > 8 ~ "yes",
      vemco_code == "46244_2021" & time_since_tag > 24 ~ "yes",
      TRUE ~ "no"
    )
  ) %>%
  filter(presumed_dead == "no")


# mort_code <- det_dat1 %>% 
#   filter(
#     marine_harvest == "yes"
#   ) %>% 
#   pull(vemco_code) %>% 
#   unique()
# 
# det_dat1 %>% 
#   filter(vemco_code %in% mort_code) %>% 
#   select(vemco_code, hndl_inj, hook_inj) %>% 
#   distinct() %>% 
#   group_by(hook_inj) %>% 
#   tally()
# 
# # check locations
# w_can <- map_data("worldHires", region = c("usa", "canada")) %>%
#   filter(long < -110) 
# base_map <- ggplot() +
#   geom_polygon(data = w_can, mapping = aes(x = long, y = lat, group = group), 
#                color = "black", fill = "darkgrey") + 
#   labs(x = "", y = "") +
#   ggsidekick::theme_sleek() +
#   theme(strip.background = element_rect(colour="white", fill="white"),
#         legend.position = "top") +
#   coord_fixed(xlim = c(-128.5, -122), ylim = c(48, 51), ratio = 1.3) 
# 
# dd_locs <- det_dat1 %>%
#   mutate(
#     rec = ifelse(receiver == "caught", "capture", "acoustic")
#   ) %>% 
#   select(latitude, longitude, region, rec, marine, station_name
#          ) %>%
#   distinct() %>%
#   filter(!is.na(latitude))
# 
# base_map +
#   geom_point(
#     data = dd_locs %>% filter(region == "wcvi", latitude > 49.15),
#     aes(x = longitude, y = latitude,
#         color = station_name
#         )
#   ) +
#   coord_sf(xlim = c(-125.25, -124.5), ylim = c(49.1, 49.5)) +
#   # coord_sf(xlim = c(-128.5, -122), ylim = c(46, 51)) +
#   ggsidekick::theme_sleek()



## function to screen for impossible detection histories
screen_det_histories <- function(det_mat, fish_ids = rownames(det_mat)) {
  
  issues <- list()
  
  for (i in seq_len(nrow(det_mat))) {
    hist <- det_mat[i, ]
    id   <- if (!is.null(fish_ids)) fish_ids[i] else i
    
    # Find first detection (first 1, 2, or 3)
    first_occ <- which(hist %in% c(1, 2, 3))[1]
    if (is.na(first_occ)) next  # never detected, skip
    
    # Work only with post-release history
    post <- hist[first_occ:length(hist)]
    
    # --- Check 1: any detection (1, 2, or 3) after a -1 ---
    minus1_positions <- which(post == -1)
    for (m in minus1_positions) {
      if (m == length(post)) next  # -1 in last column, nothing after it
      after <- post[(m + 1):length(post)]
      if (any(after %in% c(1, 2, 3))) {
        issues[[length(issues) + 1]] <- data.frame(
          fish_id = id,
          row = i,
          type = "detection_after_absent",
          detail = paste(post, collapse = ",")
        )
        break
      }
    }
    
    # --- Check 2: any non-absent observation after a 2 (live exit) ---
    exit_positions <- which(post == 2)
    for (m in exit_positions) {
      if (m < length(post)) {
        after <- post[(m + 1):length(post)]
        if (any(after %in% c(0, 1, 2, 3))) {
          issues[[length(issues) + 1]] <- data.frame(
            fish_id = id,
            row = i,
            type = "observation_after_exit",
            detail = paste(post, collapse = ",")
          )
          break
        }
      }
    }
    
    # --- Check 3: any non-absent observation after a 3 (confirmed harvest) ---
    mort_positions <- which(post == 3)
    for (m in mort_positions) {
      if (m < length(post)) {
        after <- post[(m + 1):length(post)]
        if (any(after %in% c(0, 1, 2, 3))) {
          issues[[length(issues) + 1]] <- data.frame(
            fish_id = id,
            row = i,
            type = "observation_after_mortality",
            detail = paste(post, collapse = ",")
          )
          break
        }
      }
    }
    
    # --- Check 4: more than one absorbing event (2 or 3) ---
    if (sum(post %in% c(2, 3)) > 1) {
      issues[[length(issues) + 1]] <- data.frame(
        fish_id = id,
        row = i,
        type = "multiple_absorbing_events",
        detail = paste(post, collapse = ",")
      )
    }
  }
  
  if (length(issues) == 0) {
    message("No impossible detection histories found.")
    return(invisible(NULL))
  }
  
  bind_rows(issues)
}


## Generate temporally explicit detection history consisting of binary detection
# histories
det_hist_foo <- function(break_seq = c(0, 1, 5, 10, 15, 20, 25, Inf)) {
  # define detections
  det_dat2 <- det_dat1 %>%
    mutate(
      time_bin = cut(
        time_since_tag,
        breaks = break_seq,
        right = TRUE,
        labels = FALSE
      ),
      time_bin = ifelse(receiver == "release", 0, time_bin) + 1
    ) 
  
  # collapse to one observation per bin and individual
  det_dat3 <- det_dat2 %>%
    group_by(fish, time_bin) %>%
    summarize(
      y = case_when(
        any(terminal == "yes") ~ 2,
        any(terminal == "no") ~ 1,
        TRUE ~ 0
      ),
      harvested = any(marine_harvest == "yes"),
      .groups = "drop"
    ) %>%
    arrange(fish, time_bin)
  
  # identify the bin of harvest per fish (NA if not harvested)
  harvest_bins <- det_dat3 %>%
    filter(harvested) %>%
    group_by(fish) %>%
    summarize(harvest_bin = min(time_bin), .groups = "drop")
  
  
  det_dat_wide <- det_dat3 %>%
    select(-harvested) %>%
    pivot_wider(
      names_from = time_bin, values_from = y,
      values_fill = 0, names_sort = TRUE
    ) %>%
    arrange(fish) %>%
    left_join(harvest_bins, by = "fish")
  
  det_mat <- det_dat_wide %>% select(-fish, -harvest_bin)
  harvest_bin_vec <- det_dat_wide$harvest_bin  # NA if not harvested
  
  # Mask values after exit observed (i.e. first "2")
  for (i in 1:nrow(det_mat)) {
    
    # Set the harvest bin to 3 (confirmed mortality, absorbing state distinct
    # from 2 = live exit) before masking downstream occasions
    if (!is.na(harvest_bin_vec[i])) {
      det_mat[i, harvest_bin_vec[i]] <- 3
    }
    
    for (j in 2:ncol(det_mat)) {
      # Cascade -1 mask after any absorbing event (live exit=2, harvest=3) or
      # structural absence (-1)
      if (det_mat[i, j - 1] %in% c(2, 3, -1)) {
        det_mat[i, j] <- -1
      } #else if (i == which(det_dat_wide$fish == "msf_01")) {
      #   det_mat[i, j] <- -1
      # }
    }
  }
  
  new_col_names <- c(
    "release",
    paste("day", break_seq[2:(length(break_seq) - 1)], sep = ""),
    paste("past_day", break_seq[length(break_seq) - 1], sep = "")
  )
  colnames(det_mat) <- paste(
    "det_", 
    new_col_names,
    sep = ""
  )
  
  dum <- screen_det_histories(det_mat, fish_ids = det_dat_wide$fish)
  
  if (is.null(dum)) {
    cbind(
      fish = det_dat_wide$fish, det_mat
    ) %>% 
      left_join(
        ., 
        dat %>% 
          select(fish, vemco_code, project, yday, year, fl, stock_group, 
                 hook_gap, net_use, hook_inj, hndl_inj, hndl_inj2, hndl_inj3),
        by = "fish"
      ) 
  } else {
    dum
  }
}

det_mat_15 <- det_hist_foo(break_seq = c(0, 1, 2, 3, 5, 10, 15, Inf))
det_mat_25 <- det_hist_foo(break_seq = c(0, 1, 5, 10, 15, 20, 25, Inf))
det_mat_50 <- det_hist_foo(break_seq = c(0, 1, 5, 10, 20, 30, 40, 50, Inf))

det_mat_list <- list(det_mat_15, det_mat_25, det_mat_50)
names(det_mat_list) <- c("det_mat_15", "det_mat_25", "det_mat_50")


saveRDS(
  det_mat_list,
  here::here(
    "data", "detections_matrix_list.rds"
  )
)
