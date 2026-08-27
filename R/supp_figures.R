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

#handfull present accross projects, notably, still waiting on psc gsi
#clean df of na's, agg <80 and cu <70. arbitrary, confirm thresholds w/cam

chin_clean <- chin %>%
  filter(!is.na(agg_prob))

View(chin_clean[chin_clean$agg_prob < 75, c("agg_name", "agg_prob")]) 
# n=10 fish with agg_probs sub 75

chin_clean <- chin_clean %>%
  filter(agg_prob >= 80)

View(chin_clean[chin_clean$cu_prob < 70, c("cu_name", "cu_prob")]) 

chin_clean <- chin_clean %>%
  filter(cu_prob >= 70)

#screen out cr-jdf

chin_clean <- chin_clean %>%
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

#ADJUST to Agg level

#_----------------------------------------------------------------------------------------
#Fork length
chin <- readRDS(here::here("data", "summary_figs", "msf_psl_clean.RDS"))

chin <- chin %>%
  filter(project != "cr-jdf",
         !is.na(acoustic)) %>%
  mutate(project = recode(project,
                          "cr-bute" = "Bute Inlet",
                          "cr-bam"  = "Barkley Sound",
                          "msf"     = "Central JDF",
                          "cr"      = "Discovery Islands",
                          "cr-psc"  = "Eastern JDF"
  ))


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

# #all years fl histogram
# sox_fl_histo  <- ggplot(data=chin_clean, aes(x=fl)) + 
#   geom_histogram(
#     breaks=seq(50, 120, by = 2), 
#     col="gray30", 
#     fill="gray70", 
#     alpha = .8
#   ) + 
#   labs(x="Fork Length (cm)", y="Chinook Count") +
#   theme_classic(base_size = 20) +   # <--- key change
#   theme(
#     panel.border = element_rect(color = "black", fill = NA)
#   )
# 
# windows(height = 6, width = 10)
# chin_fl_histo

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
fl_histo_facet_months

ggsave(
  filename = here::here("figs", "summary_figs", "chin_tagging_date.png"),
  plot = fl_histo_facet_months,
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
