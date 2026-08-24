# Tagging locations with study area inset
# 3-panel map (2 zoomed tagging-location panels + 1 study-area/inset panel)
# July 2026 - JF


library(tidyverse)
library(rmapshaper)
library(mapdata)
library(marmap)
library(sf)
library(here)
library(sp)
library(cowplot)
library(ggspatial)   # north arrows and scale bars
library(ggrepel)     # flexible label placement (not currently used below — drop if unneeded)
library(ggtext)      # for markdown/rich text labels (not currently used below — drop if unneeded)
library(dplyr)
library(patchwork)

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
    "Strait of\nGeorgia",
    "Juan de Fuca Strait"
  ),
  label_x = c(-124.39, -126.5), 
  label_y = c(49.0, 48.46) 
)

# ---- Leader-line anchor points ---------------------------------------------
anchor_points <- data.frame(
  name    = label_coords$name,
  x_start = c(-123.5, -124.4),
  y_start = c(49.2, 48.46) 
)

# Compute shortened leader-line segments so lines don't touch the label text
shorten_prop <- c(0.65, 0.65)

label_segments <- label_coords %>%
  left_join(anchor_points, by = "name") %>%
  mutate(
    dx = label_x - x_start,
    dy = label_y - y_start,
    seg_length = sqrt(dx^2 + dy^2),
    ux = dx / seg_length,
    uy = dy / seg_length,
    x_end = label_x - ux * seg_length * shorten_prop,
    y_end = label_y - uy * seg_length * shorten_prop
  )

# ---- Location labels ---------------------------------------------
#hg_label      <- data.frame(label = "Haida Gwaii",      x = -132.5, y = 52.28)
pacific_label <- data.frame(label = "Pacific Ocean",    x = -127.5, y = 48.9)
bc_label      <- data.frame(label = "British Columbia", x = -124.4, y = 52.2)
vi_label      <- data.frame(label = "Vancouver\nIsland",x = -125.7, y = 49.74) #-125.92, y = 49.85

# ---- Build the study-area panel --------------------------------------------
study_area <- ggplot() +
  geom_sf(data = bccoast, colour = "grey60", fill = "grey85") +
  
  # leader lines for labels
  geom_segment(
    data = label_segments,
    aes(x = x_start, y = y_start, xend = x_end, yend = y_end),
    colour = "#B22222", linewidth = 0.8
  ) +
  
  # Panel A box (Bute)
  geom_rect(
    aes(xmin = -125.26, xmax = -124.66, ymin = 50.1, ymax = 50.9),
    color = "#B22222", fill = NA, linewidth = 1.8
  ) +
  geom_text(
    aes(x = -124.87, y = 50.47, label = "A"),
    color = "#B22222", fontface = "bold", size = 7, hjust = 0.5, vjust = 0.5
  ) +
  
  # Panel B box (Barkley/WCVI)
  geom_rect(
    aes(xmin = -125.58, xmax = -124.95, ymin = 48.72, ymax = 49.13),
    color = "#B22222", fill = NA, linewidth = 1.8
  ) +
  geom_text(
    aes(x = -125.46, y = 48.83, label = "B"),
    color = "#B22222", fontface = "bold", size = 7, hjust = 0.5, vjust = 0.5
  ) +
  
  # Panel C box (JDF)
  geom_rect(
    aes(xmin = -123.91, xmax = -123.19, ymin = 48.24, ymax = 48.46),
    color = "#B22222", fill = NA, linewidth = 1.8
  ) +
  geom_text(
    aes(x = -123.56, y = 48.35, label = "C"),
    color = "#B22222", fontface = "bold", size = 7, hjust = 0.5, vjust = 0.5
  ) +
  
  # place-name labels (with leader lines above)
  geom_text(
    data = label_segments,
    aes(x = label_x, y = label_y, label = name),
    fontface = "bold", size = 6
  ) +
  
  # standalone context labels
  #geom_text(data = hg_label,      aes(x, y, label = label), fontface = "bold",  colour = "black", size = 6) +
  geom_text(data = pacific_label, aes(x, y, label = label), fontface = "italic",colour = "grey25",size = 8) +
  geom_text(data = bc_label,      aes(x, y, label = label), fontface = "plain", colour = "grey25",size = 8) +
  geom_text(data = vi_label,      aes(x, y, label = label), fontface = "plain", colour = "grey25",size = 6) +
  #geom_text(data = fraser_label,  aes(x, y, label = label), fontface = "bold",  size = 6) +
  
  theme_void() +
  theme(
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    panel.background = element_rect(fill = "#F4F7F9"),
    plot.background  = element_rect(fill = "#F4F7F9"),
    plot.margin      = margin(0, 0, 0, 0)
  ) +
  coord_sf(
    xlim = c(-128.8, -122.25), ylim = c(47.9, 51.1),  
    expand = FALSE
  )

study_area

# ============================================================================
# 3. NORTH AMERICA INSET 
# ============================================================================

north_am <- st_read(
  here::here("data", "shapefiles", "North America", "ne_110m_coastline.shp")
) %>%
  st_transform(crs = 4326)

countries <- st_read(
  here::here("data", "shapefiles", "North America", "ne_110m_admin_0_countries.shp")
) %>%
  st_transform(4326)

north_am_inset <- ggplot() +
  geom_sf(data = countries, fill = "grey85", colour = "grey50", linewidth = 0.2) +
  geom_sf(data = north_am, color = "grey30", fill = "grey85") +
  geom_rect(
    aes(xmin = -138, xmax = -120, ymin = 45, ymax = 58),  # UPDATE FOR NEW PROJECT: study-area bounding box
    color = "#B22222", fill = NA, linewidth = 1.0
  ) +
  
  theme_void() +
  theme(
    plot.margin      = margin(0, 0, 0, 0),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 1.5),
    panel.background = element_rect(fill = "#F4F7F9"),
    plot.background  = element_rect(fill = "#F4F7F9", color = NA)
  ) +
  annotation_north_arrow(
    location = "bl", which_north = "true",
    pad_x = unit(0.0, "cm"), pad_y = unit(0.34, "cm"),
    height = unit(1.1, "cm"), width = unit(1.4, "cm"),
    style = north_arrow_minimal
  ) +
  coord_sf(xlim = c(-165.0, -54.0), ylim = c(5, 74), expand = FALSE)

# ============================================================================
# 4. COMPOSITE STUDY-AREA PANEL 
# ============================================================================

study_area_complete <- ggdraw(clip = "on") +
  draw_plot(study_area) +
  draw_plot(north_am_inset, x = 0.755, y = 0.745, width = 0.24, height = 0.24) +
  theme(
    plot.margin     = margin(0, 0, 0, 0),
    plot.background = element_rect(fill = "#F4F7F9", color = NA)
  )

# ---- Figure sizing: preserve true lat/long aspect ratio --------------------
# Longitude degrees compress at higher latitudes; this correction keeps 
# saved figure from looking stretched. Recompute if coord_sf() limits above change.
x_range <- 122.25 - 128.8    # note: use absolute degree span, sign doesn't matter here
y_range <- 51.1 - 47.9
mean_lat <- (51.1 + 47.9) / 2
lon_correction <- cos(mean_lat * pi / 180)
aspect <- y_range / (x_range * lon_correction)
MAP_WIDTH  <- 8.5
MAP_HEIGHT <- MAP_WIDTH * aspect
# Preview 

windows(width = 8.5, height = 6.394)
study_area_complete

ggsave(
  here::here("figs", "maps", "tagging_locs_study_area.png"),  
  plot   = study_area_complete,
  width  = 8.5,
  height = 6.394,
  units  = "in",
  dpi    = 300
)


# ============================================================================
# 5. TAGGING-LOCATION PANELS 
# ============================================================================

tag_dat <- readRDS(here::here("data", "msf_psl_clean.RDS"))
rec_dat <- readRDS(here::here("data", "psl_ase_master_rec_list.RDS"))
det_dat <- readRDS(here::here("data", "detections_all.RDS"))
msf <- readRDS(here::here("data", "cleanTagData_GSI.RDS"))

#filter out cr-jdf tags
tag_dat <- tag_dat %>%
  filter(!project == "cr-jdf")


# Filter for unique deployment lat lons and get rid of untagged fish
tag_dat <- tag_dat %>%
  distinct(latitude, longitude, .keep_all = TRUE) %>%
  filter(!(is.na(acoustic))
  )

# library(viridisLite)
# years <- as.character(c(2020:2022, 2024:2025))
# year_colours <- setNames(viridis(length(years)), years)  

library(scales)
year_colours <- setNames(
  alpha(c("purple", "steelblue", "seagreen", "lightgreen", "gold"), 0.6),  # adjust base colors/alpha to match yours
  c("2020", "2021", "2022", "2024", "2025")
)

# ---- Panel A: Bute ------------------------------
tag_loc_a <- ggplot() +
  geom_sf(data = bccoast_hi, color = "grey30", fill = "grey85") +
  geom_point(
    data = tag_dat,
    aes(x = longitude, y = latitude, fill = factor(year)), 
    shape = 22, color = "black", alpha = 0.8,
     size = 2, stroke = 1.0 
  ) +
  # geom_text(aes(x = -133.0, y = 53.495, label = "A)"), size = 9, fontface = "bold", hjust = 0, vjust = 1) +
  # geom_text(aes(x = -132.75, y = 53.41, label = "Rennell Sound"), size = 7, fontface = "italic", hjust = 0, vjust = 1) +
  # geom_text(aes(x = -132.57, y = 53.47, label = "Graham Island,\nHaida Gwaii"), size = 7, hjust = 0, vjust = 1) +
  scale_fill_manual(
    name = "Year",
    values = year_colours,
    limits = names(year_colours),   # <- forces identical levels across all panels
    guide = guide_legend(override.aes = list(size = 7, stroke = 1.8))
  ) +
  coord_sf(xlim = c(-125.26, -124.66), ylim = c(50.1, 50.9)) +   #xmin = -125.26, xmax = -124.66, ymin = 50.9, ymax = 50.1),
  annotation_scale(location = "bl", width_hint = 0.45, height = unit(0.35, "cm")) +
  labs(tag = "A") +
  theme_void() +
  theme(
    panel.border    = element_rect(color = "black", fill = NA, linewidth = 1.2),
    legend.position = "right",
    legend.title    = element_text(size = 15, face = "bold"),
    legend.text     = element_text(size = 14),
    plot.tag          = element_text(size = 16, face = "bold"),
    plot.tag.position = c(0.08, 0.95),
    plot.margin       = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt")  # increase l for more left whitespace
  )

tag_loc_a

#Strip legend from plot and save separately to re-constitute as facet in ppt
library(cowplot)  
legend_only <- get_legend(tag_loc_a)
#Save the legend as its own standalone png
ggsave("year_legend.png", ggdraw(legend_only), width = 2, height = 3, dpi = 300, bg = "white")

ggsave(
  here::here("figs", "maps", "year_legend.png"), 
  ggdraw(legend_only),
  width  = 2,
  height = 3,
  units  = "in",
  dpi    = 300,
  bg = "white"
)


# ---- Panel A aspect ratio (Bute) --------------------------------------
x_range  <- -124.66 - (-125.26)   # 0.60
y_range  <- 50.9 - 50.1            # 0.80
mean_lat <- (50.9 + 50.1) / 2      # 50.5
lon_correction <- cos(mean_lat * pi / 180)
aspect <- y_range / (x_range * lon_correction)
PANEL_WIDTH  <- 5
PANEL_HEIGHT <- PANEL_WIDTH * aspect

windows(width = 5, height = 10.5)
tag_loc_a

#strip legend
tag_loc_a <- tag_loc_a + theme(legend.position = "none")

ggsave(
  here::here("figs", "maps", "bute_di_tagging.png"),  
  plot   = tag_loc_a,
  width  = 5,
  height = 10.5,
  units  = "in",
  dpi    = 300,
  bg = "white"
)

# ---- Panel B: Barkley and WCVI -----------------------------------
tag_loc_b <- ggplot() +
  geom_sf(data = bccoast_hi, color = "grey30", fill = "grey85") +
  # geom_text(aes(x = -128.16, y = 51.095, label = "B)"), size = 9, fontface = "bold", hjust = 0, vjust = 1) +
  # geom_text(aes(x = -127.9, y = 51.0, label = "Queen Charlotte Strait"), size = 7, fontface = "italic", hjust = 0, vjust = 1) +
  # geom_text(aes(x = -128.0, y = 50.83, label = "Vancouver Island"), size = 7, hjust = 0, vjust = 1) +
  geom_jitter(
    data = tag_dat,
    aes(x = longitude, y = latitude, fill = factor(year)),
    shape = 22, color = "black", alpha = 0.8,
    width = 0.002, height = 0.002, size = 2, stroke = 1.0
  ) +
  scale_fill_manual(
    name = "Year",
    values = year_colours,
    limits = names(year_colours),   # <- forces identical levels across all panels
    guide = guide_legend(override.aes = list(size = 7, stroke = 1.8))
  ) +
  coord_sf(xlim = c(-125.58, -124.95), ylim = c(48.72, 49.13)) + #(xmin = -125.58, xmax = -124.95, ymin = 48.72, ymax = 49.13),
  annotation_scale(location = "bl", width_hint = 0.45, height = unit(0.35, "cm")) +
  labs(tag = "B") +
  theme_void() +
  theme(
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 1.2),
    panel.background  = element_rect(fill = "#F4F7F9", color = NA),
    legend.position   = "right",
    legend.title      = element_text(size = 15, face = "bold"),
    legend.text       = element_text(size = 14),
    plot.tag          = element_text(size = 16, face = "bold"),
    plot.tag.position = c(0.08, 0.95),
    plot.margin       = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt")
  )

tag_loc_b

# ---- Panel B aspect ratio ------------------------------------------------
x_range  <- -124.95 - (-125.58)   # 0.63
y_range  <- 49.13 - 48.72          # 0.41
mean_lat <- (48.72 + 49.13) / 2    # 48.925
lon_correction <- cos(mean_lat * pi / 180)
aspect <- y_range / (x_range * lon_correction)
PANEL_WIDTH  <- 5
PANEL_HEIGHT <- PANEL_WIDTH * aspect

windows(width = 5, height = 4.952)
tag_loc_b

#strip legend
tag_loc_b <- tag_loc_b + theme(legend.position = "none")

ggsave(
  here::here("figs", "maps", "bark_tagging.png"),  
  plot   = tag_loc_b,
  width  = 5,
  height = 5,
  units  = "in",
  dpi    = 300,
  bg = "white"
)



#--------------------------------------------------------------

# ---- Panel C: jdf -----------------------------------
tag_loc_c <- ggplot() +
  geom_sf(data = bccoast_hi, color = "grey30", fill = "grey85") +
  # geom_text(aes(x = -128.16, y = 51.095, label = "B)"), size = 9, fontface = "bold", hjust = 0, vjust = 1) +
  # geom_text(aes(x = -127.9, y = 51.0, label = "Queen Charlotte Strait"), size = 7, fontface = "italic", hjust = 0, vjust = 1) +
  # geom_text(aes(x = -128.0, y = 50.83, label = "Vancouver Island"), size = 7, hjust = 0, vjust = 1) +
  geom_jitter(
    data = tag_dat,
    aes(x = longitude, y = latitude, fill = factor(year)),
    shape = 22, color = "black", alpha = 0.8,
    width = 0.002, height = 0.002, size = 2, stroke = 1.0
  ) +
  scale_fill_manual(
    name = "Year",
    values = year_colours,
    limits = names(year_colours),   # <- forces identical levels across all panels
    guide = guide_legend(override.aes = list(size = 7, stroke = 1.8))
  ) +
  coord_sf(xlim = c(-123.91, -123.19), ylim = c(48.24, 48.46)) + # -123.91, xmax = -123.19, ymin = 48.24, ymax = 48.46),
  annotation_scale(location = "bl", width_hint = 0.45, height = unit(0.35, "cm")) +
  theme_void() +
  labs(tag = "C") +
  theme(
    panel.border      = element_rect(color = "black", fill = NA, linewidth = 1.2),
    panel.background  = element_rect(fill = "#F4F7F9", color = NA),
    legend.position   = "right",
    legend.title      = element_text(size = 15, face = "bold"),
    legend.text       = element_text(size = 14),
    plot.tag          = element_text(size = 16, face = "bold"),
    plot.tag.position = c(0.04, 0.90),
    plot.margin       = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt")
  )



tag_loc_c

# ---- Panel C aspect ratio (JDF) --------------------------------------
x_range  <- -123.19 - (-123.91)   # 0.72
y_range  <- 48.46 - 48.24          # 0.22
mean_lat <- (48.24 + 48.46) / 2    # 48.35
lon_correction <- cos(mean_lat * pi / 180)
aspect <- y_range / (x_range * lon_correction)
PANEL_WIDTH  <- 5
PANEL_HEIGHT <- PANEL_WIDTH * aspect

windows(width = 5, height = 2.3)
tag_loc_c

#strip legend
tag_loc_c <- tag_loc_c + theme(legend.position = "none")

ggsave(
  here::here("figs", "maps", "jdf_tagging.png"),  
  plot   = tag_loc_c,
  width  = 5,
  height = 2.3,
  units  = "in",
  dpi    = 300,
  bg = "white"
)




# ============================================================================
# 6. FINAL 3-PANEL COMPOSITE
# ============================================================================

bute    <- tag_loc + theme(plot.margin = margin(t = 2, r = 2, b = 2, l = 2))
bark    <- tag_loc_b + theme(plot.margin = margin(t = 2, r = 2, b = 2, l = 2))
jdf    <- tag_loc_c + theme(plot.margin = margin(t = 2, r = 2, b = 2, l = 2))
inset_main <- study_area_complete + theme(plot.margin = margin(t = 2, r = 2, b = 2, l = 2))

design <- "
DA
BC
"

full_map <- (bute + bark + jdf + inset_main) +
  plot_layout(design = design, widths = c(10.28, 8.0), guides = "collect") &
  theme(
    legend.position       = "bottom",
    legend.justification  = "left",
    legend.box.margin     = margin(l = 40, unit = "pt"),
    legend.direction       = "horizontal",
    legend.title          = element_text(face = "bold", size = 20),
    legend.text           = element_text(size = 18),
    legend.key.size       = unit(1, "cm"),
    legend.box.spacing    = unit(0.2, "cm"),
    plot.background       = element_rect(fill = "white", color = NA),
    panel.background      = element_rect(fill = "#F4F7F9", color = NA),
    legend.key            = element_rect(fill = "white", color = NA)
  )

# Preview (interactive session only)
windows(height = 9.5, width = 18.3)
full_map

# ---- Save --------------------------------------------------------------
ggsave(
  here::here("Figures", "Maps", "tagging_locations_study_inset2.png"),  # UPDATE FOR NEW PROJECT: output path
  plot   = full_map,
  width  = 18.3,
  height = 9.5,
  units  = "in",
  dpi    = 300
)
