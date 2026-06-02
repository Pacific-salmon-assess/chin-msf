library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

# ── Settings ──────────────────────────────────────────────────────────────────
set.seed(42)
n_sim<- 500          # prior draws
n_ind<- 200          # synthetic individuals per draw
n_injury <- 4            # number of ordinal categories (adjust to match data)
fl_seq<- seq(-2.5, 2.5, length.out = 50)   # range of standardised FL

# ── Helper: ordered logistic probabilities ────────────────────────────────────
# Returns an n_cat-length vector of P(Y = k) given latent mu and cutpoints c
ord_logistic_probs <- function(mu, cuts) {
  K     <- length(cuts) + 1
  cum_p <- c(plogis(cuts - mu), 1)
  p     <- diff(c(0, cum_p))
  p
}

# ── 1. Sample from priors ─────────────────────────────────────────────────────
# Cutpoints: normal(0, 2), forced ordered via sorting
# Alt cutpoints: normal([-0.85, 0.40, 1.39], 1.0); to produce 30, 30, 20, 20 dist
# beta_fl:   normal(-0.25, 0.5)  [directional prior reflecting larger fish → less injury]

sim_draws <- tibble(draw = seq_len(n_sim)) |>
  rowwise() |>
  mutate(
    # Draw raw cutpoints then sort to enforce ordering
    cuts_raw = list(
      sort(rnorm(n_injury - 1, mean = c(-0.85, 0.4, 1.39), sd = 1))
      ),
    beta_fl  = rnorm(1, mean = -0.25, sd = 0.5)
  ) |>
  ungroup()

# ── 2. Implied category probabilities across FL range ─────────────────────────
# For each draw × FL value, compute P(injury = k)

prob_curves <- sim_draws |>
  slice_sample(n = 100) |>          # subset for plotting clarity
  crossing(fl_z = fl_seq) |>
  rowwise() |>
  mutate(
    mu= beta_fl * fl_z,
    probs = list(ord_logistic_probs(mu, cuts_raw))
  ) |>
  ungroup() |>
  mutate(category = list(seq_len(n_injury))) |>
  unnest(c(probs, category))

# ── 3. Simulate individual injury scores at fl_z = 0 (mean fish) ─────────────
# Shows the implied baseline category distribution

baseline_cats <- sim_draws |>
  rowwise() |>
  mutate(
    probs = list(ord_logistic_probs(0, cuts_raw)),
    cat   = sample(seq_len(n_injury), size = 1, prob = probs)
  ) |>
  ungroup()

# ── 4. Prior predictive: simulate full individual-level data ──────────────────
# Draw fl_z values for n_ind fish, then simulate injury category under each prior draw

ind_preds <- sim_draws |>
  slice_sample(n = 50) |>
  rowwise() |>
  mutate(
    fl_vals = list(rnorm(n_ind, 0, 1)),
    cats    = list({
      sapply(fl_vals, function(fl) {
        mu <- beta_fl * fl
        p  <- ord_logistic_probs(mu, cuts_raw)
        sample(seq_len(n_injury), size = 1, prob = p)
      })
    })
  ) |>
  ungroup() |>
  select(draw, fl_vals, cats) |>
  unnest(c(fl_vals, cats))

# ── Plots ─────────────────────────────────────────────────────────────────────
cat_labels <- paste0("Category ", seq_len(n_injury))
cat_cols   <- c("#2166AC", "#74ADD1", "#F46D43", "#A50026")   # cool→warm palette

# Panel A: P(injury = k) vs fl_z for a random subset of prior draws
p_curves <- ggplot(prob_curves,
                   aes(x = fl_z, y = probs,
                       group = interaction(draw, category),
                       colour = factor(category))) +
  geom_line(alpha = 0.12, linewidth = 0.4) +
  stat_summary(
    aes(group = factor(category)),
    fun = mean, geom = "line", linewidth = 1.1, alpha = 0.9
  ) +
  scale_colour_manual(values = cat_cols, labels = cat_labels,
                      name = "Injury category") +
  scale_x_continuous(breaks = -2:2) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(1)) +
  labs(
    title    = "A  Prior predictive: P(injury = k) vs standardised fork length",
    subtitle = "Thin lines = individual prior draws; thick lines = prior mean",
    x        = "Fork length (standardised)",
    y        = "Probability"
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "bottom")

# Panel B: Marginal distribution of beta_fl
p_beta <- ggplot(sim_draws, aes(x = beta_fl)) +
  geom_histogram(bins = 40, fill = "#2166AC", colour = "white", alpha = 0.85) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = mean(sim_draws$beta_fl),
             colour = "#A50026", linewidth = 0.9) +
  annotate("text", x = mean(sim_draws$beta_fl) + 0.07,
           y = Inf, vjust = 1.5, hjust = 0,
           label = sprintf("mean = %.2f", mean(sim_draws$beta_fl)),
           size = 3.2, colour = "#A50026") +
  labs(
    title    = "B  Prior distribution of β_fl",
    subtitle = "normal(−0.25, 0.5); dashed line at zero",
    x        = expression(beta[fl]),
    y        = "Count"
  ) +
  ggsidekick::theme_sleek()

# Panel C: Implied baseline category distribution (fl_z = 0)
p_baseline <- baseline_cats |>
  count(cat) |>
  mutate(prop = n / sum(n)) |>
  ggplot(aes(x = factor(cat), y = prop, fill = factor(cat))) +
  geom_col(colour = "white", width = 0.65) +
  scale_fill_manual(values = cat_cols, guide = "none") +
  scale_x_discrete(labels = cat_labels) +
  scale_y_continuous(labels = scales::percent_format(1)) +
  labs(
    title    = "C  Baseline injury distribution at mean FL (fl_z = 0)",
    subtitle = "Marginalised over cutpoint prior; one draw per simulation",
    x        = "Injury category",
    y        = "Proportion of prior draws"
  ) +
  ggsidekick::theme_sleek()

# Panel D: Scatter of simulated individuals — injury category vs fl_z
p_scatter <- ind_preds |>
  count(fl_bin = cut(fl_vals, breaks = 10), cats) |>
  group_by(fl_bin) |>
  mutate(prop = n / sum(n),
         fl_mid = as.numeric(sub("\\((.+),.*", "\\1", fl_bin)) +
           diff(range(ind_preds$fl_vals)) / 20) |>
  ungroup() |>
  ggplot(aes(x = fl_mid, y = prop, fill = factor(cats))) +
  geom_col(position = "stack", width = diff(range(ind_preds$fl_vals)) / 11) +
  scale_fill_manual(values = cat_cols, labels = cat_labels,
                    name = "Injury category") +
  scale_y_continuous(labels = scales::percent_format(1)) +
  labs(
    title    = "D  Stacked category proportions by FL bin",
    subtitle = "Aggregated over 50 prior draws × 200 individuals",
    x        = "Fork length (standardised)",
    y        = "Proportion"
  ) +
  ggsidekick::theme_sleek() +
  theme(legend.position = "bottom")