#MSF/PSL GSI Plotting
#Fork length, injury scores (condensed), tagging date by project.

library(dplyr)
library(tidyverse)
library(tidyr)
library(readxl)
library(sf)
library(janitor)
library(ggplot2)
install.packages("wesanderson")
library(wesanderson)
library(RColorBrewer)
install.packages("viridis")  # For full viridis package with ggplot integrations
library(viridis)
library(scales)
library(forcats)
library(sidekick)
install.packages("lares")
library(lares)

#-------------------------------
chin <- readRDS(here::here("data", "msf_psl_clean.RDS"))

#check out na's
sum(is.na(chin$cu_prob))
View(chin[is.na(chin$cu_prob), ])

chin_clean <- chin%>%
  filter(project != "cr-jdf") %>%
  mutate(project = recode(project,
                          "cr-bute" = "Bute Inlet",
                          "cr-bam"  = "Barkley Sound",
                          "msf"     = "Central JDF",
                          "cr"      = "Discovery Islands",
                          "cr-psc"  = "Eastern JDF"
  ))

nrow(chin)
nrow(chin_clean)

#---------------------------------------------------------------------------------------
#---------------------------------------------------------------------------------------
#loop for individial project----------

library(dplyr)
library(forcats)
library(ggplot2)
library(patchwork)


# Step 1: compute proportions within each project
cu_contributions_chin <- chin_clean %>%
  filter(!is.na(cu_name), !is.na(cu_prob), !is.na(project)) %>%
  mutate(cu_prob = cu_prob / 100) %>%
  group_by(project, cu_name, agg_name) %>%
  summarise(total_prob = sum(cu_prob, na.rm = TRUE), .groups = "drop") %>%
  group_by(project) %>%                                   # <- normalize within project
  mutate(proportion = total_prob / sum(total_prob)) %>%
  ungroup()

# Step 2: lump small contributions into "Other", per project
cu_contributions_chin2 <- cu_contributions_chin %>%
  mutate(cu_name = if_else(proportion < 0.02, "Other", cu_name)) %>%
  group_by(project, cu_name, agg_name) %>%
  summarise(proportion = sum(proportion), .groups = "drop")

# Step 3: build one plot per project in a loop
projects <- unique(cu_contributions_chin2$project)

plot_list <- lapply(projects, function(p) {
  df <- cu_contributions_chin2 %>%
    filter(project == p) %>%
    mutate(cu_name = reorder(cu_name, proportion))
  
  n_bars <- n_distinct(df$cu_name)
  bar_width <- if (n_bars == 1) 0.3 else 0.9   # narrower bar only when there's just one CU
  
  ggplot(df, aes(x = fct_rev(cu_name), y = proportion, fill = agg_name)) +
    geom_bar(stat = "identity", width = bar_width) +
    scale_fill_viridis_d(option = "D", name = "Stock Aggregate",
                         labels = function(x) stringr::str_wrap(x, width = 20)) +
    scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 18)) +
    labs(title = p, x = "Conservation Unit (CU)", y = "Proportion of Contribution") +
    theme_minimal(base_size = 14) +
    theme(
      axis.title.x     = element_text(margin = margin(t = 15)),
      axis.text.x      = element_text(angle = 45, hjust = 1, size = 11),
      panel.grid       = element_blank(),
      axis.line        = element_line(color = "black"),
      plot.background  = element_rect(fill = "white", color = NA),
      plot.margin      = margin(t = 10, r = 20, b = 20, l = 60),
      axis.ticks       = element_line(color = "black"),
      axis.ticks.length = unit(3, "pt"),
      legend.position   = c(0.82, 0.65),
      legend.background = element_rect(fill = "white", color = "grey70"),
      legend.key        = element_rect(fill = "white")
    ) +
    scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0))
})

names(plot_list) <- projects

windows(width = 10, height = 7)
plot_list[["Central JDF"]]        
plot_list[["Discovery Islands"]]  
plot_list[["Bute Inlet"]]         
plot_list[["Barkley Sound"]]      

# Step 4: combine into one composite figure with a single shared legend
combined_plot <- wrap_plots(plot_list, ncol = 2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")


combined_plot


purrr::iwalk(plot_list, ~ggsave(
  filename = here::here("figs", paste0("cu_bar_", .y, ".png")),
  plot = .x,
  dpi = 300,
  width = 10,
  height = 7,
  units = "in",
  bg = "white"
))

#ADJUST to Agg level -----------------------------------------------------------------

library(dplyr)
library(ggplot2)
library(viridis)
library(patchwork)

table(chin_clean$agg_name, useNA = "always")
chin_clean <- chin_clean %>% 
  filter(!is.na(agg))

View(chin_clean %>% 
  filter(is.na(agg_name)))

View(chin_clean)

# ---- Step 1: compute proportions within each project, at the aggregate level ----
agg_contributions_chin <- chin_clean %>%
  filter(!is.na(agg_name), !is.na(agg_prob), !is.na(project)) %>%
  mutate(agg_prob = agg_prob / 100) %>%
  group_by(project, agg_name) %>%
  summarise(total_prob = sum(agg_prob, na.rm = TRUE), .groups = "drop") %>%
  group_by(project) %>%
  mutate(proportion = total_prob / sum(total_prob)) %>%
  ungroup()

# # ---- Step 2: lump small contributions into "Other", per project ----
# agg_contributions_chin2 <- agg_contributions_chin %>%
#   mutate(agg_name = if_else(proportion < 0.00, "Other", agg_name)) %>%
#   group_by(project, agg_name) %>%
#   summarise(proportion = sum(proportion), .groups = "drop")

# ---- Step 3: single source of truth for renaming -- CONFIRM before running ----
agg_name_lookup <- c(
  "Col"                                      = "Columbia",                                # confirm
  "ECVI"                                     = "East Coast\nVancouver Island",
  "Fraser"                                   = "Fraser River",
  "Other"                                    = "Other",
  "PugetSo"                                  = "Puget Sound",
  "SOMN"                                     = "Southern Mainland",                        # confirm
  "Southern Mainland-Southern Fjords_FA_0.x" = "Southern Mainland\nSouthern Fjords",
  "WCVI"                                     = "West Coast Vancouver Island"
)

# apply the SAME lookup to both the data and the color names -- guarantees they match
agg_contributions_chin2 <- agg_contributions_chin2 %>%
  mutate(agg_name_full = unname(agg_name_lookup[agg_name]))

all_aggs   <- sort(unique(agg_contributions_chin2$agg_name_full))
agg_colors <- setNames(viridis(length(all_aggs), option = "D"), all_aggs)

# safety check -- should return character(0) if everything matches
setdiff(unique(agg_contributions_chin2$agg_name_full), names(agg_colors))

# ---- Step 4: build one plot per project ----
projects <- unique(agg_contributions_chin2$project)

plot_list_agg <- lapply(projects, function(p) {
  df <- agg_contributions_chin2 %>%
    filter(project == p) %>%
    mutate(
      x_order  = reorder(agg_name_full, proportion),           # bars: only present categories, ordered by size
      fill_var = factor(agg_name_full, levels = all_aggs)       # legend: ALL categories always defined
    )
  
  n_bars <- n_distinct(df$agg_name_full)
  bar_width <- if (n_bars == 1) 0.3 else 0.9
  
  ggplot(df, aes(x = fct_rev(x_order), y = proportion, fill = fill_var)) +
    geom_bar(stat = "identity", width = bar_width) +
    scale_fill_manual(
      name = "Stock Aggregate",
      values = agg_colors,
      breaks = all_aggs,
      drop = FALSE
    ) +
    scale_x_discrete(labels = function(x) stringr::str_wrap(x, width = 18)) +
    labs(title = p, x = "Stock Aggregate", y = "Proportion of Contribution") +
    theme_minimal(base_size = 14) +
    theme(
      axis.title.x      = element_text(margin = margin(t = 15)),
      axis.text.x       = element_text(angle = 45, hjust = 1, size = 11),
      panel.grid        = element_blank(),
      axis.line         = element_line(color = "black"),
      plot.background   = element_rect(fill = "white", color = NA),
      plot.margin       = margin(t = 10, r = 20, b = 20, l = 60),
      axis.ticks        = element_line(color = "black"),
      axis.ticks.length = unit(3, "pt"),
      legend.position    = "right"
    ) +
    scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0))
})

names(plot_list_agg) <- projects

windows(width = 10, height = 7)
plot_list_agg[["Central JDF"]]
plot_list_agg[["Discovery Islands"]]
plot_list_agg[["Bute Inlet"]]
plot_list_agg[["Barkley Sound"]]

# ---- Step 5: combined figure with shared legend ----
combined_plot_agg <- wrap_plots(plot_list_agg, ncol = 2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")
combined_plot_agg

# ---- Step 6: save individual project plots ----
purrr::iwalk(plot_list_agg, ~ggsave(
  filename = here::here("figs", paste0("agg_bar_", gsub("[^A-Za-z0-9_-]", "_", .y), ".png")),
  plot = .x,
  dpi = 300,
  width = 10,
  height = 7,
  units = "in",
  bg = "white"
))


#_----------------------------------------------------------------------------------------
#Fork length
chin <- readRDS(here::here("data", "msf_psl_clean.RDS"))

chin <- chin %>%
  filter(project != "cr-jdf",
         !is.na(acoustic)) %>%
  mutate(project = recode(project,
                          "cr-bute" = "Bute Inlet",
                          "cr-bam"  = "Barkley Sound",
                          "msf"     = "Eastern JDF (DFO)",
                          "cr"      = "Discovery Islands",
                          "cr-psc"  = "Central JDF (UBC)"
  )) %>%
  mutate(project = factor(project, levels = c(
    "Discovery Islands",
    "Bute Inlet",
    "Barkley Sound",
    "Eastern JDF (DFO)",
    "Central JDF (UBC)"
  )))


#nice theme
plt_theme <- theme_bw() + theme(
  plot.background = element_blank(),#element_rect(),    # Background of the entire plot
  
  panel.background = element_rect(),   # Background of plotting area
  panel.border = element_rect(),       # Border around plotting area.
  # fill argument should be NA
  
  panel.grid = element_blank(),         # All grid lines
  panel.grid.major = element_blank(),   # Major grid lines
  panel.grid.minor = element_blank(),   # Minor grid lines
  
  panel.grid.major.x = element_blank(), # Vertical major grid lines
  panel.grid.major.y = element_blank(), # Horizontal major grid lines
  panel.grid.minor.x = element_blank(), # Vertical minor grid lines
  panel.grid.minor.y = element_blank(),  # Vertical major grid lines
  
  strip.background = element_rect(colour=NA, fill=NA),
  strip.text.x = element_text(size = 12),
  strip.text.y = element_text(size = 12),
  axis.title=element_text(size = 12),
  plot.title = element_text(hjust = 0.5),
  legend.background = element_rect(fill= NA))


theme_set(plt_theme) #after to set the theme for all your plots. 

fl_histo_facet <- ggplot(data = chin, aes(x = fl)) + 
  geom_histogram(
    breaks = seq(50, 120, by = 2), 
    col = "gray30", 
    fill = "gray70", 
    alpha = .8
  ) + 
  facet_wrap(~ project, nrow = 3, ncol = 2) +
  labs(x = "Fork Length (cm)", y = "Chinook Count") +
  theme_classic(base_size = 20) +
  theme(
    panel.border = element_rect(color = "black", fill = NA)
  )

windows(height = 12, width = 9)
fl_histo_facet


ggsave(
  filename = here::here("figs", "summary_figs", "chin_fl_facet.png"),
  plot = fl_histo_facet,
  dpi = 300,
  width = 9,
  height = 12,
  units = "in"
)

#----------------------------------------------------------------------
#______________________Tagging Date_________________________________

chin <- chin %>%
  mutate(julian_date = as.numeric(format(date, "%j")))
  

tagging_date_facet <- ggplot(data = chin, aes(x = julian_date)) + 
  geom_histogram(
    breaks = seq(90, 250, by = 4), 
    col = "gray30", 
    fill = "gray70", 
    alpha = .8
  ) + 
  facet_wrap(~ project, scales = "free_y", nrow = 3, ncol = 2) +
  #facet_wrap(~ project, nrow = 3, ncol = 2) +
  labs(x = "Tagging Date (Julian Date)", y = "Chinook Count") +
  theme_classic(base_size = 20) +
  theme(
    panel.border = element_rect(color = "black", fill = NA)
  )

windows(height = 12, width = 9)
tagging_date_facet

# ---- Version 2: month labels on x-axis instead of raw Julian day --------
month_breaks <- c(91, 121, 152, 182, 213, 244)   # Apr 1, May 1, Jun 1, Jul 1, Aug 1, Sep 1
month_labels <- c("Apr", "May", "Jun", "Jul", "Aug", "Sep")

histo_facet_months <- ggplot(data = chin, aes(x = julian_date)) + 
  geom_histogram(
    breaks = seq(50, 260, by = 5), 
    col = "gray30", 
    fill = "gray70", 
    alpha = .8
  ) + 
  facet_wrap(~ project, scales = "free_y", nrow = 3, ncol = 2) +
  scale_x_continuous(breaks = month_breaks, labels = month_labels) +
  labs(x = "Tagging Date", y = "Chinook Count") +
  theme_classic(base_size = 20) +
  theme(
    panel.border = element_rect(color = "black", fill = NA),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold")
  )

windows(height = 12, width = 12)
histo_facet_months

ggsave(
  filename = here::here("figs", "summary_figs", "chin_tagging_date.png"),
  plot = histo_facet_months,
  dpi = 300,
  width = 12,
  height = 12,
  units = "in"
)

#_____________________________________________________________________________________________
#-----------------------------------Injury Scores --------------------------------------------

#create handling injury vars from cams injury code:

chin <- chin %>%
  mutate(
    hook_inj = case_when(
      eye_wound > 1 | bleed == 3 | hook_wound == 3 ~ 2,
      bleed == 2 | hook_wound == 2 | eye_wound == 1 ~ 1,
      TRUE ~ 0
    ),
    hndl_inj = case_when(
      scale_loss == 3 | fin_num > 5 | fin_sev == 3 ~ 2,
      scale_loss == 2 | fin_sev == 2 | fin_num > 3 ~ 1,
      TRUE ~ 0
    )
  )

chin <- chin %>%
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
    ))


injury_summary <- chin %>%
  filter(!is.na(project)) %>%
  select(project, hook_inj, hndl_inj) %>%
  pivot_longer(cols = c(hook_inj, hndl_inj), names_to = "injury_type", values_to = "score") %>%
  filter(!is.na(score)) %>%
  mutate(
    score = factor(score, levels = c(0, 1, 2), labels = c("Negligible", "Moderate", "Severe")),
    injury_type = recode(injury_type, hook_inj = "Hooking Injury", hndl_inj = "Handling Injury")
  ) %>%
  group_by(project, injury_type, score) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(project, injury_type) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

View(injury_summary)

injury_plot <- ggplot(injury_summary, aes(x = project, y = proportion, fill = score)) +
  geom_col(position = "stack") +
  facet_wrap(~ injury_type) +
  scale_fill_manual(
    name = "Injury Score",
    values = c("Negligible" = "grey80", "Moderate" = "#FDB863", "Severe" = "#B2182B")
  ) +
  labs(x = "Project", y = "Proportion of Fish") +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.border = element_rect(color = "black", fill = NA),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold")
  ) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0))

windows(width = 10, height = 6)
injury_plot

ggsave(
  filename = here::here("figs", "summary_figs", "injury_plot.png"),
  plot = injury_plot,
  dpi = 300,
  width = 10,
  height = 6,
  units = "in"
)

injury_plot_by_project <- ggplot(injury_summary, aes(x = injury_type, y = proportion, fill = score)) +
  geom_col(position = "stack") +
  facet_wrap(~ project, nrow = 1) +
  scale_fill_manual(
    name = "Injury Score",
    values = c("Negligible" = "grey80", "Moderate" = "#FDB863", "Severe" = "#B2182B")  # relabel to match your final terminology
  ) +
  labs(x = NULL, y = "Proportion of Fish") +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.border = element_rect(color = "black", fill = NA),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold")
  ) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0))

windows(width = 12, height = 6)
injury_plot_by_project

ggsave(
  filename = here::here("figs", "summary_figs", "injury_project.png"),
  plot = injury_plot_by_project,
  dpi = 300,
  width = 12,
  height = 6,
  units = "in"
)

#--------------------------------------------------------
#---------------------------Hook Gap-------------------
hook_gap_facet <- ggplot(data = chin %>% filter(!is.na(hook_gap)), aes(x = hook_gap)) + 
  geom_histogram(
    col = "gray30", 
    fill = "gray70", 
    alpha = .8,
    bins = 20   # adjust once you see the actual range/spread
  ) + 
  facet_wrap(~ project, nrow = 2, ncol = 3, scales = "free_y") +
  labs(x = "Hook Gap (mm)", y = "Chinook Count") +   # confirm units
  theme_classic(base_size = 20) +
  theme(
    panel.border = element_rect(color = "black", fill = NA),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold")
  )

windows(height = 8, width = 12)
hook_gap_facet


ggsave(
  filename = here::here("figs", "summary_figs", "hook_gap.png"),
  plot = hook_gap_facet,
  dpi = 300,
  width = 12,
  height = 8,
  units = "in"
)

#___________________________________________________________________________
#______________________net use_________________________________

net_use_summary <- chin %>%
  filter(!is.na(net_use), !is.na(project)) %>%
  count(project, net_use) %>%
  group_by(project) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

net_use_summary <- net_use_summary %>%
  mutate(project = factor(project, levels = c(
    "Discovery Islands",
    "Bute Inlet",
    "Barkley Sound", 
    "Eastern JDF (DFO)",
    "Central JDF (UBC)"      
  )))

net_use_plot <- ggplot(net_use_summary, aes(x = project, y = proportion, fill = net_use)) +
  geom_col(position = "dodge") +
  scale_fill_manual(name = "Net Use", values = c("yes" = "#B2182B", "no" = "grey70")) +
  labs(x = "Project", y = "Proportion of Fish") +
  theme_classic(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.border = element_rect(color = "black", fill = NA)
  ) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0))

windows(width = 8, height = 6)
net_use_plot

net_use_stacked <- ggplot(net_use_summary, aes(x = project, y = proportion, fill = net_use)) +
  geom_col(position = "stack") +
  scale_fill_manual(name = "Net Use", values = c("yes" = "#B2182B", "no" = "grey70")) +
  labs(x = "Project", y = "Proportion of Fish") +
  theme_classic(base_size = 16) +
  theme(
    axis.line = element_blank(),   # <- turn this off since panel.border replaces it
    panel.border = element_rect(color = "black", fill = NA),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0))

windows(width = 8, height = 6)
net_use_stacked

ggsave(
  filename = here::here("figs", "summary_figs", "net_use.png"),
  plot = net_use_stacked,
  dpi = 300,
  width = 8,
  height = 6,
  units = "in"
)

chin %>%
  count(project)

#__________________________________________________________________________________________________
#summary Stats for GSI by cohort using CF code

det_mat_list <- readRDS(
  here::here(
    "data", "detections_matrix_list.rds"
  )
)


## import biological data
det_dat_list <- purrr::map(det_mat_list,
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

chin_bio <- det_dat_list[["det_mat_15"]]

chin_bio <- chin_bio %>%
  mutate(project = case_when(
    project == "cr-bam"  ~ "Barkley Sound",
    project == "cr-bute" ~ "Bute Inlet",
    project == "cr-di"   ~ "Discovery Islands",
    project == "cr-psc"  ~ "Central JDF (UBC)",
    project == "msf"     ~ "Eastern JDF (DFO)",
    TRUE ~ project   # keeps anything unmatched as-is, rather than turning it into NA
  ))

#check chin_bio and join psl gsi results
View(chin_bio %>%
       filter(project == "Central JDF (UBC)"))

tag_dat <- readRDS(here::here("data", "msf_psl_clean.RDS"))

tag_dat <- tag_dat %>%
  filter(project == "cr-psc") %>%
  rename(stock_group = agg_name) %>%
  mutate(
    stock_group = case_when(
      stock_group == "PugetSo" & cu_name == "North Puget Sound" ~ "N_Puget",
      stock_group == "PugetSo" & cu_name == "South Puget Sound" ~ "S_Puget",
      TRUE ~ stock_group  # leave everything else unchanged
    )
  )


chin_bio <- chin_bio %>%
  left_join(tag_dat %>% select(fish, stock_group_new = stock_group), by = "fish") %>%
  mutate(stock_group = coalesce(stock_group_new, stock_group)) %>%
  select(-stock_group_new)

stock_by_project2 <- chin_bio %>%
  filter(!is.na(project)) %>%
  count(project, stock_group) %>%
  pivot_wider(names_from = project, values_from = n, values_fill = 0)

stock_by_project2

tag_dat %>%
  distinct(project, year) %>%
  arrange(project, year)

#-------------------summary stats---------------------

library(dplyr)

summary_table <- chin %>%
  group_by(project) %>%
  summarise(
    n = n(),
    
    # tagging date -- converted to Month-Day format for readability, SD stays in days
    date_min  = format(as.Date(min(julian_date, na.rm = TRUE), origin = "2023-12-31"), "%b %d"),
    date_max  = format(as.Date(max(julian_date, na.rm = TRUE), origin = "2023-12-31"), "%b %d"),
    date_mean = format(as.Date(mean(julian_date, na.rm = TRUE), origin = "2023-12-31"), "%b %d"),
    date_sd_days = round(sd(julian_date, na.rm = TRUE), 1),
    
    # fork length
    fl_min  = round(min(fl, na.rm = TRUE), 1),
    fl_max  = round(max(fl, na.rm = TRUE), 1),
    fl_mean = round(mean(fl, na.rm = TRUE), 1),
    fl_sd   = round(sd(fl, na.rm = TRUE), 1),
    
    # hook gap
    hookgap_n    = sum(!is.na(hook_gap)),
    hookgap_min  = round(min(hook_gap, na.rm = TRUE), 1),
    hookgap_max  = round(max(hook_gap, na.rm = TRUE), 1),
    hookgap_mean = round(mean(hook_gap, na.rm = TRUE), 1),
    hookgap_sd   = round(sd(hook_gap, na.rm = TRUE), 1),
    
    # net use
    net_use_n       = sum(!is.na(net_use)),
    net_use_pct_yes = round(100 * mean(net_use == "yes", na.rm = TRUE), 1),
    
    .groups = "drop"
  )

View(summary_table)




library(stringr)

projects <- chin_bio %>% filter(!is.na(project)) %>% distinct(project) %>% pull(project)

col_order <- c("stock_group", unlist(lapply(projects, function(p) c(paste0("n_", p), paste0("prop_", p)))))

stock_by_project3 <- stock_by_project3 %>%
  select(all_of(col_order))

View(stock_by_project3)


#landing morts

chin <- readRDS(here::here("data", "msf_psl_clean.RDS"))

landing_morts <- chin %>%
  filter(acoustic %in% c("46183", "47272", "1256", "1257", "11111", "22222", "33333"))

View(landing_morts)
