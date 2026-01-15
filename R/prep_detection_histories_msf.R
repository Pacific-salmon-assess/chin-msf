### Generate individual detection histories for MSF data
## Construct binary detection histories for each tagged individual accounting
## for exit status
## July 28, 2025

library(tidyverse)


# Import all fish tagdata
# chin <- readRDS(here::here("data", "cleanTagData_GSI.RDS")) %>%
#   rename(vemco_code = acoustic_year,
#          agg = agg_name) %>%
#   filter(!is.na(vemco_code),
#          charter == "msf") %>%
#   mutate(
#     # move Capilano fish to ECVI since not detected at Mission
#     agg = ifelse(grepl("CAPILANO", stock), "ECVI", agg),
#     stock_group = ifelse(grepl("Fraser", agg), "Fraser", agg)
#   )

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
    new_inj = case_when(
      eye_wound > 1 ~ 3,
      natural_wound == 3 | hook_wound == 3 | fin_sev == 3 | fin_num > 5 ~ 2,
      eye_wound == 1 | natural_wound == 2 | hook_wound == 2 | fin_sev == 2 ~ 1,
      TRUE ~ 0
    ),
    acoustic_year = paste(acoustic, year, sep = "_")
  ) %>%
  # remove 2025 releases for now (incomplete detections)
  filter(
    !year == "2025",
    !is.na(acoustic)
  )

dat %>% group_by(new_inj) %>% tally()




## DETECTIONS DATA -------------------------------------------------------------

dets_dfo <- readRDS(here::here("data", "detections_all.RDS"))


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
  filter(new_id == 1) %>% 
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
      latitude < 47 & longitude > -123.95 ~ "no", # columbia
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
    marine = "yes"
  ) %>% 
  select(
    fish, acoustic, receiver_sn, date_time = release_time, latitude,
    longitude, marine
  )
recap_dum <- ubc_recap %>% 
  filter(fish %in% rel_dum$fish) %>% 
  mutate(
    receiver_sn = "caught",
    marine = ifelse(in_river == "yes", "no", "yes"),
    latitude = NaN,
    longitude = NaN
  ) %>% 
  select(
    fish, acoustic, receiver_sn, date_time = harvest_date, latitude,
    longitude, marine
  )

dets_ubc <- list(
  dets_ubc1 %>% 
    mutate(receiver_sn = as.character(receiver_sn)) %>% 
    select(
      fish, acoustic, receiver_sn, date_time = date, latitude, longitude, 
      marine
    ),
  rel_dum,
  recap_dum
) %>% 
  bind_rows() %>% 
  arrange(fish, acoustic, date_time)




# check locations
ubc_locs <- dets_ubc1 %>% 
  select(latitude, longitude, marine) %>% 
  distinct()

base_map <- readRDS(here::here("data", "base_map.RDS"))
base_map +
  geom_point(
    data = ubc_locs,
    aes(x = longitude, y = latitude,
        color = marine)
  ) +
  # coord_sf(xlim = c(-124.5, -123.5), ylim = c(48, 49)) +
  coord_sf(xlim = c(-129, -121), ylim = c(46, 51)) +
  ggsidekick::theme_sleek()



dets_bark <- readRDS(
  here::here(
    "data", "ubc", "psl_barkley_dets.RDS"
  )
)











## Generate spatially explicit detection history consisting of binary detection
# histories with each encounter representing a distinct array. Encounter order
# varies among stocks so that off route encounters occur before en route

full_dets <- dets_in %>% 
  filter(vemco_code %in% chin$vemco_code) %>% 
  left_join(., 
            chin %>% 
              dplyr::select(vemco_code, stock_group, agg, stock, 
                            deployment_time), 
            by = "vemco_code") %>% 
  mutate(
    week = lubridate::week(date_time),
    det = 1
  ) %>% 
  mutate(
    region = case_when(
      receiver == "release" ~ "deploy",
      grepl("BO", station_name) ~ "bonn",
      # divide upstream and downstream fraser
      (region == "fraser" | (region == "river" & latitude > 49)) &
        longitude > -122.5 ~ "fraser_2",
      (region == "fraser" | (region == "river" & latitude > 49)) &
        (longitude < -122.5 & longitude > -123) ~ "fraser_1",
      (longitude > -124.15 & longitude < -123.65 &
           latitude < 46.3 & latitude > 45) ~ "swwa_or",
      region %in% c("river", "columbia", "swwa_or") &
        (longitude > -124.15 & longitude < -121.94 &
           latitude < 46.3 & latitude > 45) ~ "lower_col",
      station_name == "UVic" & latitude < 50 ~ "sog",
      region == "puget" & latitude < 47.3 ~ "in_river",
      region == "wa_rivers" ~ "in_river",
      region == "river" ~ "in_river", #fish caught in terminal locations
      marine == "no" ~ "in_river",
      grepl("pit", receiver) ~ "in_river",
      region == "willapa" ~ "nwwa",
      region == "wcvi" & latitude < 48.405 & longitude > -125.5 ~ "nwwa",
      region == "fraser" ~ "in_river",
      region == "bark_snd" & latitude > 49.1 ~ "in_river",
      region == "bark_snd" & latitude < 49.1 ~ "wcvi",
      region == "disc_isl" & latitude > 49.25 ~ "nevi",
      TRUE ~ region
    )
  ) %>%
  dplyr::select(-stock) %>% 
  # remove detections of individual detected over multiple weeks on Beecher array
  # (assumed tagging mortality)
  filter(
    !(vemco_code == "62101_2024" & receiver != "release")
  )


# check new assignments
full_dets_locs <- full_dets %>%
  filter(!region == "deploy") %>%
  select(latitude, longitude, region, marine) %>%
  distinct()
base_map <- readRDS(here::here("data", "base_map.RDS"))
base_map +
  coord_fixed(xlim = c(-127.5, -122), ylim = c(47, 51)) +
  geom_point(data = full_dets_locs,
             aes(x = longitude, y = latitude,
                 fill = region),
             inherit.aes = FALSE, alpha = 0.6, shape = 21)


array_key <- read.csv(
  here::here("data", "surv_segment_key_2023.csv")
  ) %>% 
  # remove consideration that Puget Sound is terminal for south sound
  mutate(
    terminal = ifelse(
      stock_group == "South Puget" & region == "puget", "no", terminal
      )
  )


det_dat1 <- full_dets %>% 
  mutate(
    # rename in-river obs
    region = ifelse(
      stock_group == "Fraser" & region == "in_river", "fraser_2", region
      )
  ) %>% 
  left_join(., array_key, by = c("stock_group", "region")) %>%
  # define detections
  mutate(
    # duration in days
    time_since_tag = as.numeric((date_time - deployment_time) / (60 * 60 * 24)), 
    time_bin = cut(
      time_since_tag,
      breaks = c(0, 1, 5, 10, 15, 30, Inf),
      right = TRUE,
      labels = FALSE
    ),
    time_bin = ifelse(receiver == "release", 0, time_bin) + 1,
    terminal = ifelse(station_name == "caught", "yes", terminal)
  ) 

# collapse to one observation per bin and individual
det_dat2 <- det_dat1 %>%
  group_by(vemco_code, time_bin) %>%
  summarize(
    y = case_when(
      any(terminal == "yes") ~ 2,    # Exit takes precedence
      any(terminal == "no") ~ 1,    # System detection
      TRUE ~ 0
    ),
    .groups = "drop"
  ) %>% 
  arrange(vemco_code, time_bin)

det_dat_wide <- det_dat2 %>%
  pivot_wider(names_from = time_bin, values_from = y, values_fill = 0,
              names_sort = TRUE # ensure ascending order
              ) %>%
  arrange(vemco_code)

det_mat <- det_dat_wide[ , -1]  # Remove ID

# Mask values after first 2
for (i in 1:nrow(det_mat)) {
  for (j in 2:ncol(det_mat)) {
    if (det_mat[i, j - 1] == 2 | det_mat[i, j - 1] == -1) {
      det_mat[i, j] <- -1
    }
  }
}
colnames(det_mat) <- paste(
  "det_", c("release", "0-1", "1-5", "5-10", "10-15", "15-30", ">30"), sep = ""
  )

det_dat_out <- cbind(
  vemco_code = det_dat_wide$vemco_code, det_mat
  ) %>% 
  left_join(
    ., 
    chin %>% 
      select(vemco_code, yday, year, fl, clip, stock_group, hook_loc, injury, 
             scale_loss, fin_dam),
    by = "vemco_code"
  ) %>% 
  # add single detection of individual detected over multiple weeks on Beecher array
  # (assumed tagging mortality)
  mutate(
    `det_0-1` = ifelse(vemco_code == "62101_2024", 1, `det_0-1`)
  )

saveRDS(
  det_dat_out,
  here::here(
    "data", "detections_matrix.rds"
  )
)


