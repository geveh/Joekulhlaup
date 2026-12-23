## =============================================================================
## Extended Data Figure 2: migration rate of the ice front vs. migration rate of
## the upstream lake end, per trend segment, by trend in lake area.
## Reads results/ice_front/disp_stats.RDS (07a); no model is fitted here.
## Replaces the figure front_vs_back.pdf, which 07a no longer writes.
## Positive rates = downstream migration (towards the trunk glacier).
## Output: figures/ed_front_vs_back.pdf/.svg (89 x 210 mm, three rows), and a csv with the
## counts quoted in the text (results/ice_front/front_vs_back_counts.csv).
## =============================================================================
if (!exists("ED_TEST")) source("00_config.R")
library(patchwork)

d <- readRDS(file.path(DIRS$front, "disp_stats.RDS"))

fb <- d %>%
  select(glacier_and_lake, segment, trend_lake_area, series,
         rate = rate_m_per_yr, lo = rate_lower_m_per_yr, hi = rate_upper_m_per_yr) %>%
  pivot_wider(names_from = series, values_from = c(rate, lo, hi)) %>%
  filter(!is.na(rate_front), !is.na(rate_back)) %>%
  mutate(trend_lake_area = factor(trend_lake_area, levels = TREND_LEVELS),
         both_down    = rate_front > 0 & rate_back > 0,
         both_down_cr = lo_front > 0 & lo_back > 0)          # 95% intervals above zero

counts <- fb %>% group_by(trend_lake_area) %>%
  summarise(n = n(), both_down = sum(both_down), both_down_credible = sum(both_down_cr),
            front_median = median(rate_front), back_median = median(rate_back), .groups = "drop") %>%
  bind_rows(fb %>% summarise(trend_lake_area = "all", n = n(), both_down = sum(both_down),
                             both_down_credible = sum(both_down_cr),
                             front_median = median(rate_front), back_median = median(rate_back)))
write_csv(counts, file.path(DIRS$front, "front_vs_back_counts.csv"))
print(counts)

lims <- range(c(fb$lo_front, fb$hi_front, fb$lo_back, fb$hi_back))
ED2_W <- 89; ED2_H <- 210     # one journal column, three rows
TITLES <- c(decrease = "Decreasing lake area", unchanged = "No trend in lake area",
            increase = "Increasing lake area")
# Symmetric log scale (linear within +-10 m/yr), so that the many small rates
# near zero and the few fast ones are both readable.
sc <- scales::pseudo_log_trans(sigma = 10, base = 10)
BRK   <- c(-300, -100, -30, -10, 0, 10, 30, 100, 300)
BRK_X <- c(-300, -100, -30, 0, 30, 100, 300)            # fewer ticks on x (no overlap)
lab_minus <- function(x) sub("^-", "\u2212", format(x, trim = TRUE))
# One row per trend class: scatter with marginal boxplots of the ice-front rate
# (top) and of the upstream-end rate (right), same symmetric log scale.
panel <- function(tr) {
  dd <- filter(fb, trend_lake_area == tr)
  cc <- filter(counts, trend_lake_area == tr)
  col <- TREND_COLS[[tr]]
  lab <- sprintf("n = %d segments\nBoth (front and upstream end)\nmigrate downstream: %d\n(credibly: %d)",
                 cc$n, cc$both_down, cc$both_down_credible)
  main <- ggplot(dd, aes(rate_front, rate_back)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_abline(colour = "grey30", linewidth = 0.3, linetype = "dashed") +
    geom_errorbar(aes(ymin = lo_back, ymax = hi_back), colour = col, alpha = 0.35,
                  linewidth = 0.25, width = 0) +
    geom_errorbar(aes(xmin = lo_front, xmax = hi_front), orientation = "y", colour = col, alpha = 0.35,
                  linewidth = 0.25, width = 0) +
    geom_point(colour = col, size = 0.9, shape = 16) +
    annotate("text", x = lims[2], y = lims[1], label = lab, hjust = 1, vjust = 0,
             family = FIG_FONT, size = FIG_PT / .pt, lineheight = 0.95) +
    scale_x_continuous(trans = sc, breaks = BRK_X, labels = lab_minus, limits = lims, expand = expansion(0.02)) +
    scale_y_continuous(trans = sc, breaks = BRK, labels = lab_minus, limits = lims, expand = expansion(0.02)) +
    labs(x = "Ice-front migration rate [m yr<sup>\u22121</sup>]",
         y = "Migration rate of the upstream<br>lake end [m yr<sup>\u22121</sup>]") +
    theme_paper() + md_axes()
  box_x <- ggplot(dd, aes(x = rate_front, y = 0)) +
    geom_boxplot(fill = col, colour = "black", alpha = 0.5, linewidth = 0.25, width = 0.7,
                 outlier.size = 0.5, outlier.shape = 16, outlier.colour = col) +
    scale_x_continuous(trans = sc, limits = lims, expand = expansion(0.02)) +
    labs(title = TITLES[tr]) + theme_void(base_family = FIG_FONT) +
    theme(plot.title = element_text(family = FIG_FONT, size = FIG_PT, hjust = 0,
                                    margin = margin(b = 2)))
  box_y <- ggplot(dd, aes(x = 0, y = rate_back)) +
    geom_boxplot(fill = col, colour = "black", alpha = 0.5, linewidth = 0.25, width = 0.7,
                 outlier.size = 0.5, outlier.shape = 16, outlier.colour = col) +
    scale_y_continuous(trans = sc, limits = lims, expand = expansion(0.02)) +
    theme_void()
  box_x + plot_spacer() + main + box_y +
    plot_layout(ncol = 2, widths = c(1, 0.07), heights = c(0.07, 1))
}
p <- wrap_elements(full = panel("decrease")) / wrap_elements(full = panel("unchanged")) /
  wrap_elements(full = panel("increase")) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"))
save_fig(p, "ed_front_vs_back", width = ED2_W, height = ED2_H)
