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
    # define new injury score (discuss with KZ and SJ)
    hook_inj = case_when(
      eye_wound == 3 | bleed == 3 ~ 3,
      # eye_wound > 1  ~ 3,
      bleed == 3 | eye_wound == 2 ~ 2,
      bleed == 2 | eye_wound == 1 ~ 1,
      TRUE ~ 0
    ),
    hndl_inj = case_when(
      fin_num > 5 | fin_sev == 3 ~ 3,
      scale_loss == 3 ~ 2,
      scale_loss == 2 | fin_sev == 2 | fin_num > 3 ~ 1,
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
  # remove 2025 releases for now (incomplete detections)
  filter(
    !year == "2025",
    !is.na(acoustic)
  )

dat %>% group_by(hook_inj) %>% tally()
dat %>% group_by(hndl_inj) %>% tally()


## DETECTIONS DATA -------------------------------------------------------------


# UBC recaptures (necessary to filter out duplicate detections)
ubc_recap <- readRDS(
  here::here(
    "data", "ubc", "clean_psl_tag_recaptures.RDS"
  )
)

ubc_rec1 <- readRDS(
  here::here(
    "data", "ubc", "novel_bute.RDS"
  )
)
ubc_rec2 <- readRDS(
  here::here(
    "data", "ubc", "novel_barkley.RDS"
  )
)

# detections from UBC projects in Port Renfrew, Bute Inlet, and Discovery Islands
dets_ubc1 <- readRDS(
  here::here(
    "data", "ubc", "psl_bute_dets.RDS"
  )
) %>% 
  rename(acoustic = tag_id) %>%
  # evidence of duplicate detections (same tag, receiver, location and timestamp);
  # id and remove
  group_by(acoustic, receiver_sn, date = datecollected, longitude, latitude) %>%
  mutate(new_id = row_number()) %>% 
  filter(new_id == 1,
         # remove here and add in subsequently 
         !receiver == "release") %>% 
  ungroup() %>% 
  left_join(
    ., 
    dat %>% select(fish, acoustic, release_date = date, project), 
    by = "acoustic",
    relationship = "many-to-many"
  ) %>%
  left_join(
    ., ubc_recap %>% select(fish, harvest_date), by = "fish"
  ) %>% 
  # some tags redeployed, filter and remove if deployment date after detection
  # date filter and remove
  mutate(
    drop = case_when(
      date < release_date ~ "yes",
      date > harvest_date ~ "yes",
      TRUE ~ "no"
      ),
    marine = case_when(
      latitude > 49 & longitude > -123.25 ~ "no", # fraser
      latitude > 48.7 & latitude < 48.8 & longitude > -123.7 & 
        longitude < -123.62 ~ "no", #cowichan
      latitude > 48.5 & latitude < 49 & longitude < -124 & 
        longitude > -124.4 ~ "no", #cowichan
      TRUE ~ "yes"
    )
  ) %>% 
  filter(
    drop == "no"
  )


# add release and recapture info to UBC detections
rel_dum <- dat %>% 
  filter(
    project %in% c("cr", "cr-bute", "cr-jdf")
  ) %>% 
  mutate(
    receiver_sn = "release",
    station_name = NA,
    marine = "yes"
  ) %>% 
  select(
    fish, acoustic, receiver_sn, date_time = release_time, latitude,
    longitude, station_name, marine
  )
recap_dum <- ubc_recap %>% 
  filter(fish %in% rel_dum$fish) %>% 
  mutate(
    receiver_sn = "caught",
    station_name = NA,
    marine = ifelse(in_river == "yes", "no", "yes"),
    latitude = NaN,
    longitude = NaN
  ) %>% 
  select(
    fish, acoustic, receiver_sn, date_time = harvest_date, latitude,
    longitude, station_name, marine
  )

dets_ubc <- list(
  dets_ubc1 %>% 
    mutate(receiver_sn = as.character(receiver_sn)) %>% 
    select(
      fish, acoustic, receiver_sn, date_time = date, latitude, longitude, 
      station_name = receiver_group, marine
    ),
  rel_dum,
  recap_dum
) %>% 
  bind_rows() %>% 
  arrange(fish, acoustic, date_time)



dets_dfo1 <- readRDS(here::here("data", "detections_all.RDS"))
dets_dfo <- dets_dfo1 %>% 
  left_join(
    ., 
    dat %>%
      mutate(vemco_code = paste(acoustic, year, sep = "_")) %>% 
      select(vemco_code, fish, acoustic),
    by = "vemco_code") %>% 
  filter(
    !is.na(fish),
    # remove detections of individual detected over multiple weeks on Beecher
    # array; TRUNCATED VERSION ADDED BACK IN BELOW 
    !(vemco_code == "62101_2024" & receiver != "release")
  ) %>% 
  select(
    fish, acoustic, receiver_sn, date_time, latitude, longitude, station_name, 
    marine
  ) 


# combine detections and add region classifiers to ID terminal locations
det_dat1 <- rbind(dets_dfo, dets_ubc) %>% 
  left_join(
    ., 
    dat %>% 
      select(fish, release_time, hndl_inj, hook_inj, stock, stock_group, fl, year, project), 
    by = "fish") %>% 
  mutate(
    det = 1,
     region = case_when(
      marine == "no" ~ "in_river",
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
      region == "puget" & latitude < 47.8 & stock_group == "S_Puget" ~ "yes",
      receiver_sn == "caught" ~ "yes",
      TRUE ~ "no"
    ),
    # duration in days
    time_since_tag = as.numeric((date_time - release_time) / (60 * 60 * 24)), 
    # 43 fish tagged in cr-jdf have detections preceding release time (<1 hr); 
    # assume these were from local receiver with incorrect time correction and
    # adjust to be shortly after release
    time_since_tag = ifelse(
      receiver_sn != "release" & time_since_tag <= 0, 0.01, time_since_tag
    )
  ) 


# check locations
w_can <- map_data("worldHires", region = c("usa", "canada")) %>%
  filter(long < -110) 
base_map <- ggplot() +
  geom_polygon(data = w_can, mapping = aes(x = long, y = lat, group = group), 
               color = "black", fill = "darkgrey") + 
  labs(x = "", y = "") +
  ggsidekick::theme_sleek() +
  theme(strip.background = element_rect(colour="white", fill="white"),
        legend.position = "top") +
  coord_fixed(xlim = c(-128.5, -122), ylim = c(48, 51), ratio = 1.3) 

dd_locs <- det_dat1 %>%
  mutate(
    rec = ifelse(receiver_sn == "caught", "capture", "acoustic")
  ) %>% 
  select(latitude, longitude, region, rec
         ) %>%
  distinct() %>%
  filter(!is.na(latitude))

base_map +
  geom_point(
    data = dd_locs,
    aes(x = longitude, y = latitude,
        color = region
        )
  ) +
  # coord_sf(xlim = c(-125.25, -124), ylim = c(50, 51)) +
  # coord_sf(xlim = c(-128.5, -122), ylim = c(46, 51)) +
  ggsidekick::theme_sleek()


# dets_bark <- readRDS(
#   here::here(
#     "data", "ubc", "psl_barkley_dets.RDS"
#   )
# )



## Generate spatially explicit detection history consisting of binary detection
# histories with each encounter representing a distinct array. Encounter order
# varies among stocks so that off route encounters occur before en route
det_hist_foo <- function(
    break_seq = c(0, 1, 5, 10, 15, 20, 25, Inf)
    ) {
  # define detections
  det_dat2 <- det_dat1 %>%
    mutate(
      time_bin = cut(
        time_since_tag,
        breaks = break_seq,
        right = TRUE,
        labels = FALSE
      ),
      time_bin = ifelse(receiver_sn == "release", 0, time_bin) + 1
    ) 
  
  # collapse to one observation per bin and individual
  det_dat3 <- det_dat2 %>%
    group_by(fish, time_bin) %>%
    summarize(
      y = case_when(
        any(terminal == "yes") ~ 2,    # Exit takes precedence
        any(terminal == "no") ~ 1,    # System detection
        TRUE ~ 0
      ),
      .groups = "drop"
    ) %>% 
    arrange(fish, time_bin)
  
  
  det_dat_wide <- det_dat3 %>%
    pivot_wider(names_from = time_bin, values_from = y, values_fill = 0,
                names_sort = TRUE # ensure ascending order
    ) %>%
    arrange(fish)
  
  det_mat <- det_dat_wide[ , -1]  # Remove ID
  
  # Mask values after exit observed (i.e. first "2")
  for (i in 1:nrow(det_mat)) {
    for (j in 2:ncol(det_mat)) {
      if (det_mat[i, j - 1] == 2 | det_mat[i, j - 1] == -1) {
        det_mat[i, j] <- -1
      }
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
  
  cbind(
    fish = det_dat_wide$fish, det_mat
  ) %>% 
    left_join(
      ., 
      dat %>% 
        select(fish, project, yday, year, fl, stock_group, 
               hook_inj, hndl_inj),
      by = "fish"
    ) %>% 
    # add single detection of individual detected over multiple weeks on Beecher array
    # (assumed tagging mortality)
    mutate(
      det_day1 = ifelse(fish == "msf_01", 1, det_day1)
    )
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


