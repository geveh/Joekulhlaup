## =============================================================================
## Extended Data Figure 4: change in pre-jokulhlaup lake area vs migration of the
## ice front (a) and of the upstream lake end (b) per trend segment, and the
## effects of the migration regressions m1-m3 (c).
## Reads results/migration_segments.RDS and results/migration_regression.csv (07c);
## no model is fitted here. 07c no longer draws this figure.
## Output: figures/ed_migration_regression.pdf/.svg (180 x 150 mm)
## =============================================================================
if (!exists("ED_TEST")) source("00_config.R")
library(patchwork)

seg  <- readRDS(file.path(DIRS$results, "migration_segments.RDS")) %>%
  mutate(trend = factor(trend, levels = TREND_LEVELS))
coef_tab <- read_csv(file.path(DIRS$results, "migration_regression.csv"), show_col_types = FALSE)

# Same pseudo-logarithmic axis as Extended Data Fig. 2
sc <- scales::pseudo_log_trans(sigma = 10, base = 10)
BRK_X <- c(-300, -100, -30, 0, 30, 100, 300)
lab_minus <- function(x) sub("^-", "\u2212", format(x, trim = TRUE))
y_rng <- range(seg$area_rate); y_rng <- y_rng + c(-1, 1) * 0.08 * diff(y_rng)
x_rng <- range(c(seg$front_rate_lo, seg$front_rate_hi, seg$back_rate_lo, seg$back_rate_hi))

scatter <- function(x, xlab, legend = FALSE) {
  d <- seg %>% mutate(x = .data[[x]], x_lo = .data[[paste0(x, "_lo")]], x_hi = .data[[paste0(x, "_hi")]])
  ggplot(d, aes(x, area_rate)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_linerange(aes(ymin = area_rate_lo, ymax = area_rate_hi, colour = trend), linewidth = 0.2,
                   alpha = 0.35, show.legend = FALSE) +
    geom_linerange(aes(xmin = x_lo, xmax = x_hi, colour = trend), linewidth = 0.2, alpha = 0.35,
                   show.legend = FALSE) +
    geom_point(aes(fill = trend), shape = 21, colour = "grey20", stroke = 0.2, size = 1.3,
               show.legend = legend) +
    scale_colour_manual(values = TREND_COLS, guide = "none") +
    scale_fill_trend(guide = guide_legend(override.aes = list(size = 2))) +
    scale_x_continuous(trans = sc, breaks = BRK_X, labels = lab_minus) +
    scale_y_continuous(labels = lab_minus) +
    coord_cartesian(xlim = x_rng, ylim = y_rng) +
    labs(x = xlab, y = "Change in pre-j\u00f6kulhlaup lake area [% yr<sup>\u22121</sup>]") +
    theme_paper() + md_axes() +
    theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
          legend.background = element_blank(), legend.key.size = grid::unit(3, "mm"))
}
pa <- scatter("front_rate", "Ice-front migration rate [m yr<sup>\u22121</sup>]", legend = TRUE)
pb <- scatter("back_rate", "Migration rate of the upstream lake end [m yr<sup>\u22121</sup>]") +
  theme(axis.title.y = element_blank())

# c: effects (median, 95% CI) of the models; plain-language labels
TERM_LABS <- c("Ice-front retreat" = "Ice-front migration",
               "Inlet migration (lake-level lowering)" = "Migration of the upstream lake end",
               "Ice velocity (log)" = "Ice velocity (log-transformed)",
               "Mass balance" = "Glacier mass balance")
pc_dat <- coef_tab %>% filter(model != "m0") %>%
  mutate(label = case_when(
    model == "m1" & sample == "all" ~ sprintf("Ice front + upstream end; all segments (n = %d)", n_segments),
    model == "m1" ~ sprintf("Ice front + upstream end (n = %d)", n_segments),
    model == "m2" ~ sprintf("Ice front + upstream end + ice velocity (n = %d)", n_segments),
    model == "m3" ~ sprintf("Ice front + upstream end + ice velocity + mass balance (n = %d)", n_segments)),
    label = factor(label, levels = unique(label)),
    term = factor(TERM_LABS[term], levels = rev(TERM_LABS)))
model_cols <- c("grey10", "grey60", "#3182bd", "#e6550d")
pc <- ggplot(pc_dat, aes(median, term, colour = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 0.5, position = position_dodge(width = 0.7)) +
  geom_point(size = 1.3, position = position_dodge(width = 0.7)) +
  scale_colour_manual(values = setNames(model_cols[seq_along(levels(pc_dat$label))], levels(pc_dat$label)),
                      name = "Predictors in the model", guide = guide_legend(reverse = TRUE, ncol = 1)) +
  scale_x_continuous(labels = lab_minus) +
  labs(x = "Effect on the change in lake area per standard deviation of the predictor [% yr<sup>\u22121</sup>]",
       y = NULL) +
  theme_paper() + md_axes() +
  theme(legend.position = "right", legend.key.size = grid::unit(3, "mm"),
        legend.title = element_text(family = FIG_FONT, size = FIG_PT))

tag <- function(p, l) p + labs(tag = l) +
  theme(plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"))
# rows wrapped separately, so that the long term labels of c do not narrow a and b
p <- wrap_elements(full = tag(pa, "a") + tag(pb, "b")) / wrap_elements(full = tag(pc, "c")) +
  plot_layout(heights = c(1.15, 1))
save_fig(p, "ed_migration_regression", width = 180, height = 150)
