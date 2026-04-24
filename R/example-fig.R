## Illustrative figures representing CJS example
# Mar 23, 2026

library(ggplot2)
library(dplyr)
library(patchwork)


bottleneck <- tibble(
  interval = factor(1:3),
  phi      = c(0.92, 0.55, 0.90),
  lower    = c(0.87, 0.45, 0.84),
  upper    = c(0.96, 0.65, 0.95),
  data = "bottleneck"
)

stable <- tibble(
  interval = factor(1:3),
  phi      = c(0.89, 0.91, 0.90),
  lower    = c(0.83, 0.85, 0.84),
  upper    = c(0.94, 0.96, 0.95),
  data = "stable"
)

full_dat <- rbind(bottleneck, stable)

p1 <- ggplot(full_dat, aes(x = interval, y = phi)) +
  geom_pointrange(
    aes(ymin = lower, ymax = upper, colour = data),
    size     = 0.7,
    linewidth = 1.1,
  ) +
  scale_y_continuous(limits = c(0.3, 1.0), breaks = seq(0.3, 1.0, 0.1),
                     labels = scales::label_number(accuracy = 0.1)) +
  labs(
    x = "Detection Interval",
    y = expression(paste("Survival Probability (", phi, ")"))
  ) +
  facet_wrap(~data) +
  ggsidekick::theme_sleek() +
  theme(
    legend.position = "none"
  )
  

ggsave(here::here("figs", "ex_cjs_survival_plots.png"), p1,
       width = 7, height = 4, dpi = 300, bg = "white")
