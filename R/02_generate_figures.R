# ==============================================================================
# 02_generate_figures.R
# 300-dpi figures for the case series.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
dir.create(file.path("output", "figures"), recursive = TRUE, showWarnings = FALSE)

dat <- read.csv(file.path("data", "synthetic_case_series_n31.csv"))
dat$aesthetic_outcome <- factor(dat$aesthetic_outcome, levels = c("Excellent", "Satisfying", "Not effective"))
okabe <- c("#009E73", "#E69F00", "#D55E00", "#0072B2", "#CC79A7", "#56B4E9")
theme_set(theme_classic(base_size = 12))
save_fig <- function(p, name, w = 7, h = 5) ggsave(file.path("output", "figures", name), p, width = w, height = h, dpi = 300)

# Figure 1: interval between the two stages
f1 <- ggplot(dat, aes(interval_days)) +
  geom_histogram(binwidth = 10, boundary = 0, fill = "#56B4E9", colour = "black", linewidth = 0.3) +
  geom_vline(xintercept = median(dat$interval_days), linetype = "dashed") +
  labs(x = "Interval between stages (days)", y = "Patients")
save_fig(f1, "Figure1_stage_interval_distribution.png")

# Figure 2: graft survival distribution
f2 <- ggplot(dat, aes(graft_survival_pct)) +
  geom_histogram(binwidth = 5, boundary = 37.5, fill = "#009E73", colour = "black", linewidth = 0.3) +
  geom_vline(xintercept = median(dat$graft_survival_pct), linetype = "dashed") +
  labs(x = "Graft survival (%)", y = "Patients")
save_fig(f2, "Figure2_graft_survival_distribution.png")

# Figure 3: graft survival by aesthetic outcome
f3 <- ggplot(dat, aes(aesthetic_outcome, graft_survival_pct, fill = aesthetic_outcome)) +
  geom_boxplot(width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.12, height = 0.6, size = 1.8, alpha = 0.7) +
  scale_fill_manual(values = okabe[1:3], guide = "none") +
  labs(x = "Aesthetic outcome", y = "Graft survival (%)")
save_fig(f3, "Figure3_graft_survival_by_aesthetic_outcome.png", 6, 5)

# Figure 4: age and graft survival
rho <- suppressWarnings(cor(dat$age_years, dat$graft_survival_pct, method = "spearman"))
f4 <- ggplot(dat, aes(age_years, graft_survival_pct)) +
  geom_jitter(width = 0.2, height = 0.6, size = 2, colour = "#0072B2") +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", se = TRUE) +
  annotate("text", x = -Inf, y = -Inf, hjust = -0.1, vjust = -0.6, label = sprintf("Spearman rho = %.2f", rho)) +
  labs(x = "Age (years)", y = "Graft survival (%)")
save_fig(f4, "Figure4_age_vs_graft_survival.png", 6, 5)

# Figure 5: overall outcome panel
outcome_bar <- function(v, lab) {
  d <- dat %>% count(.data[[v]]) %>% mutate(p = n / sum(n))
  ggplot(d, aes(reorder(.data[[v]], -n), p)) +
    geom_col(fill = "#E69F00", colour = "black", linewidth = 0.3) +
    geom_text(aes(label = n), vjust = -0.4) +
    scale_y_continuous(labels = percent, expand = expansion(mult = c(0, 0.12))) +
    labs(x = lab, y = "Patients (%)") +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
}
f5 <- (f2 + outcome_bar("aesthetic_outcome", "Aesthetic outcome")) / outcome_bar("complications", "Complication") +
  plot_annotation(tag_levels = "A")
save_fig(f5, "Figure5_overall_outcomes_panel.png", 10, 9)

message("Figures written to output/figures")
