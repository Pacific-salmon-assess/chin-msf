#MSF/PSL manuscript - Receiver Locations Map
#August 2026 - JF

# ============================================================================
# 1. SPATIAL BASE LAYERS
# ============================================================================

# load shape files
bccoast <- st_read(
  here::here("data", "shapefiles", "medium_res_coastline", "BC-PacNW_BCAlbers.shp")
) %>%
  st_transform(crs = 4326)  # reproject to WGS84 (lat/long)

# Higher-resolution coastline for zoomed-in tagging-location panels
bccoast_hi <- st_read(
  here::here("data", "shapefiles", "high_res_coastline",
             "lpr_000b16a_e_dissolve_NAD83BCAlbers.shp")
) %>%
  st_transform("+proj=longlat +datum=WGS84")

# ============================================================================
# 2. STUDY-AREA OVERVIEW PANEL
# ============================================================================

# ---- Label positions -------------------------------------------------------
label_coords <- data.frame(
  name = c(
    "Strait of\n    Georgia",
    "Juan de Fuca Strait"
  ),
  label_x = c(-123.77, -125.20), #-124.39/ -123.50 /85
  label_y = c(49.305, 48.5) #49.0/ 49.25,/33
)

# ---- Location labels ---------------------------------------------
#hg_label      <- data.frame(label = "Haida Gwaii",      x = -132.5, y = 52.28)
pacific_label <- data.frame(label = "Pacific Ocean",    x = -127.5, y = 47.36)
bc_label      <- data.frame(label = "British Columbia", x = -122.8, y = 50.37)
vi_label      <- data.frame(label = "Vancouver\nIsland",x = -125.7, y = 49.74) #-125.92, y = 49.85
wa_label      <- data.frame(label = "Washington", x = -122.8, y = 46.89)

# ---- Build the study-area panel --------------------------------------------
study_area <- ggplot() +
  geom_sf(data = bccoast, colour = "grey60", fill = "grey85") +
  geom_text(data = pacific_label, aes(x, y, label = label), fontface = "italic",colour = "grey25",size = 5) +
  geom_text(data = vi_label,      aes(x, y, label = label), fontface = "plain", colour = "grey25",size = 5) +
  geom_text(data = bc_label,      aes(x, y, label = label), fontface = "plain", colour = "grey25",size = 5) +
  geom_text(data = wa_label,      aes(x, y, label = label), fontface = "plain", colour = "grey25",size = 5) +
  
  theme_void() +
  theme(
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    panel.background = element_rect(fill = "#F4F7F9"),
    plot.background  = element_rect(fill = "#F4F7F9"),
    plot.margin      = margin(0, 0, 0, 0)
  ) +
  coord_sf(
    xlim = c(-128.8, -120.0), ylim = c(45.45, 51.1),  
    expand = FALSE
  )

windows(width = 8.5, height = 8.19)
study_area

#----------------------------------------------------------------------------------
#____________________________Recs all years________________________________________

# load receivers - remove 2019 deployments
#clean


rec <- readRDS(here::here(
  "data", "psl_ase_master_rec_list.RDS"
))$rec_all

rec <- rec %>%
  filter(!recover_year %in% c(2019)) 

#------rec summary stats
library(dplyr)

rec <- rec %>%
  mutate(
    deploy_duration_days = as.numeric(
      difftime(recoverydatetime_timestamp, deploymentdatetime_timestamp, units = "days")
    )
  )

# Basic summary stats
rec %>%
  summarise(
    n_records   = n(),
    mean_days   = mean(deploy_duration_days, na.rm = TRUE),
    median_days = median(deploy_duration_days, na.rm = TRUE),
    sd_days     = sd(deploy_duration_days, na.rm = TRUE),
    min_days    = min(deploy_duration_days, na.rm = TRUE),
    max_days    = max(deploy_duration_days, na.rm = TRUE),
    q25         = quantile(deploy_duration_days, 0.25, na.rm = TRUE),
    q75         = quantile(deploy_duration_days, 0.75, na.rm = TRUE)
  )

rec %>%
  group_by(region) %>%
  summarise(
    n = n(),
    mean_days = mean(deploy_duration_days, na.rm = TRUE),
    median_days = median(deploy_duration_days, na.rm = TRUE),
    .groups = "drop"
  )

baddies <- rec %>% filter(deploy_duration_days <= 0 | deploy_duration_days > 3000)

#edit obvious errors, drop ambigous recs

rec <- rec %>%
  filter(!receiver_name %in% c("VR4-250675_4", "VR2W-128571_4")) %>%
  mutate(
    deploymentdatetime_timestamp = if_else(
      receiver_name == "VR2Tx-490932_2",
      deploymentdatetime_timestamp - years(1000),  # 3023 -> 2023
      deploymentdatetime_timestamp
    ))

library(dplyr)
library(lubridate)

bad_receivers <- c("VR2Tx-490932_2", "VR2W-139331_2")

rec <- rec %>%
  mutate(
    tmp_deploy  = deploymentdatetime_timestamp,
    tmp_recover = recoverydatetime_timestamp,
    
    deploymentdatetime_timestamp = if_else(
      receiver_name %in% bad_receivers, tmp_recover, deploymentdatetime_timestamp
    ),
    recoverydatetime_timestamp = if_else(
      receiver_name %in% bad_receivers, tmp_deploy, recoverydatetime_timestamp
    )
  ) %>%
  select(-tmp_deploy, -tmp_recover)

rec <- rec %>%
  mutate(
    deploy_month  = month(deploymentdatetime_timestamp),
    deploy_year   = year(deploymentdatetime_timestamp),
    recover_month = month(recoverydatetime_timestamp),
    recover_year  = year(recoverydatetime_timestamp),
    deploy_duration_days = as.numeric(
      difftime(recoverydatetime_timestamp, deploymentdatetime_timestamp, units = "days")
    )
  )

rec %>%
  filter(receiver_name %in% bad_receivers) %>%
  select(receiver_name, deploymentdatetime_timestamp, recoverydatetime_timestamp,
         deploy_year, recover_year, deploy_duration_days)


#___________________________build master Rec Plot - allyrs-----------------------


recs_pnw <- ggplot() +
  geom_sf(data = bccoast, colour = "grey60", fill = "grey85") +
  
  geom_point(
    data = rec,
    aes(x = station_longitude, y = station_latitude),
    fill = "red", shape = 21, color = "black", size = 1.6, stroke = 0.4, alpha = 0.4
  ) +
  
  geom_text(data = pacific_label, aes(x, y, label = label), fontface = "italic", colour = "grey25", size = 7) +
  geom_text(data = vi_label,      aes(x, y, label = label), fontface = "plain",  colour = "grey25", size = 5) +
  geom_text(data = bc_label,      aes(x, y, label = label), fontface = "plain", colour = "grey25",size = 5) +
  geom_text(data = wa_label,      aes(x, y, label = label), fontface = "plain", colour = "grey25",size = 5) +
  theme_void() +
  theme(
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    panel.background = element_rect(fill = "#F4F7F9"),
    plot.background  = element_rect(fill = "#F4F7F9"),
    plot.margin      = margin(0, 0, 0, 0),
    legend.position  = "right"
  ) +
  annotation_north_arrow(
    location = "tr", which_north = "true",
    pad_x = unit(0.0, "cm"), pad_y = unit(0.34, "cm"),
    height = unit(1.1, "cm"), width = unit(1.4, "cm"),
    style = north_arrow_minimal
  ) +
  annotation_scale(location = "bl", width_hint = 0.45, height = unit(0.35, "cm")) +
  coord_sf(
    xlim = c(-128.8, -121.25), ylim = c(45.45, 51.1), 
    expand = FALSE
  )

windows(width = 8.5, height = 8.19)
recs_pnw

ggsave(
  here::here("figs", "maps", "recs_pnw_allyears.png"),  
  plot   = recs_pnw,
  width  = 8.5,
  height = 8.19,
  units  = "in",
  dpi    = 300
)


#----------------------------------------------------------------------------------

#make long format df to break out rec by year for plotting 
library(tidyr)
library(dplyr)

rec_expanded <- rec %>%
  rowwise() %>%
  mutate(active_year = list(seq(deploy_year, recover_year))) %>%
  ungroup() %>%
  unnest(active_year)

rec_2020 <- rec_expanded %>% filter(active_year == 2020)
rec_2021 <- rec_expanded %>% filter(active_year == 2021)
rec_2022 <- rec_expanded %>% filter(active_year == 2022)
rec_2023 <- rec_expanded %>% filter(active_year == 2023)
rec_2024 <- rec_expanded %>% filter(active_year == 2024)
rec_2025 <- rec_expanded %>% filter(active_year == 2025)
rec_2026 <- rec_expanded %>% filter(active_year == 2026)



# #---------------------receivers----------------------------

library(purrr)

make_year_map <- function(yr) {
  dat <- rec_expanded %>% filter(active_year == yr)
  
  ggplot() +
    geom_sf(data = bccoast, colour = "grey60", fill = "grey85") +
    
    geom_point(
      data = dat,
      aes(x = station_longitude, y = station_latitude),
      fill = "red", shape = 21, color = "black", size = 1.6, stroke = 0.4, alpha = 0.4
    ) +
    
    geom_text(data = pacific_label, aes(x, y, label = label), fontface = "italic", colour = "grey25", size = 7) +
    geom_text(data = vi_label,      aes(x, y, label = label), fontface = "plain",  colour = "grey25", size = 5) +
    geom_text(data = bc_label,      aes(x, y, label = label), fontface = "plain",  colour = "grey25", size = 5) +
    geom_text(data = wa_label,      aes(x, y, label = label), fontface = "plain",  colour = "grey25", size = 5) +
    
    labs(title = as.character(yr)) +
    
    theme_void() +
    theme(
      panel.border     = element_rect(colour = "black", fill = NA, linewidth = 1.5),
      panel.background = element_rect(fill = "#F4F7F9"),
      plot.background  = element_rect(fill = "#F4F7F9"),
      plot.margin       = margin(0, 0, 0, 0),
      plot.title        = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position  = "right"
    ) +
    annotation_north_arrow(
      location = "tr", which_north = "true",
      pad_x = unit(0.0, "cm"), pad_y = unit(0.34, "cm"),
      height = unit(1.1, "cm"), width = unit(1.4, "cm"),
      style = north_arrow_minimal
    ) +
    annotation_scale(location = "bl", width_hint = 0.45, height = unit(0.35, "cm")) +
    coord_sf(
      xlim = c(-128.8, -121.25), ylim = c(45.45, 51.1),
      expand = FALSE
    )
}

years <- 2020:2026  # adjust to your actual range

year_maps <- purrr::map(years, make_year_map) %>% purrr::set_names(years)

windows(width = 8.5, height = 6.394)
year_maps[["2026"]]

walk2(
  year_maps, names(year_maps),
  ~ ggsave(
    filename = here::here("figs", "maps", paste0("receiver_coverage_", .y, ".png")),
    plot = .x,
    width = 8.5, height = 6.394, dpi = 300, bg = "white"
  )
)


#-------------------------------------------
#facet map
library(ggplot2)

# ---- Shared aspect calc (from earlier) --------------------------------
x_range  <- -121.25 - (-128.8)
y_range  <- 51.1 - 45.45
mean_lat <- (45.45 + 51.1) / 2
lon_correction <- cos(mean_lat * pi / 180)
panel_aspect <- y_range / (x_range * lon_correction)   # height/width per single panel

# ---- Version 1: 2 columns x 3 rows (tall/narrow panels) ---------------
coverage_facets_2x3 <- ggplot() +
  geom_sf(data = bccoast, colour = "grey60", fill = "grey85") +
  geom_point(
    data = rec_2020_2025,
    aes(x = station_longitude, y = station_latitude),
    fill = "red", shape = 21, color = "black", size = 0.8, stroke = 0.2, alpha = 0.5
  ) +
  facet_wrap(~ active_year, ncol = 2, nrow = 3) +
  coord_sf(xlim = c(-128.8, -121.25), ylim = c(45.45, 51.1), expand = FALSE) +
  theme_void() +
  theme(
    strip.text        = element_text(face = "bold", size = 12),
    panel.border      = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.background  = element_rect(fill = "#F4F7F9"),
    plot.background   = element_rect(fill = "#F4F7F9"),
    panel.spacing     = unit(0.3, "cm")
  )

PANEL_HEIGHT_2x3 <- 8.5 / 3
PANEL_WIDTH_2x3  <- PANEL_HEIGHT_2x3 / panel_aspect
FIG_WIDTH_2x3    <- PANEL_WIDTH_2x3 * 2
FIG_HEIGHT_2x3   <- PANEL_HEIGHT_2x3 * 3

graphics.off()
windows(width = FIG_WIDTH_2x3, height = FIG_HEIGHT_2x3)
coverage_facets_2x3

ggsave(
  here::here("figs", "maps", "recs_20_25_2x3.png"),
  coverage_facets_2x3,
  width = FIG_WIDTH_2x3, height = FIG_HEIGHT_2x3, dpi = 300, bg = "white"
)

# ---- Version 2: 3 columns x 2 rows (wide/short panels) ----------------
coverage_facets_3x2 <- coverage_facets_2x3 +
  facet_wrap(~ active_year, ncol = 3, nrow = 2)

PANEL_HEIGHT_3x2 <- 8.5 / 2
PANEL_WIDTH_3x2  <- PANEL_HEIGHT_3x2 / panel_aspect
FIG_WIDTH_3x2    <- PANEL_WIDTH_3x2 * 3
FIG_HEIGHT_3x2   <- PANEL_HEIGHT_3x2 * 2

graphics.off()
windows(width = FIG_WIDTH_3x2, height = FIG_HEIGHT_3x2)
coverage_facets_3x2

ggsave(
  here::here("figs", "maps", "recs_20_25_3x2.png"),
  coverage_facets_3x2,
  width = FIG_WIDTH_3x2, height = FIG_HEIGHT_3x2, dpi = 300, bg = "white"
)






