################################################################################
## 07e_gain_loss.R -- lake-area gain by ice-front erosion vs loss by lake-level
## lowering, and the summary figure "mass balance - erosion - velocity - gain/loss"
## Last part of the former displacment.R.
##
## Inputs : lake_intersections/*.gpkg classified by hand (07d; column loss = g / l),
##          results/ice_front/erosion_draws.RDS (07a), velocities_obs.RDS and
##          mwe_segments.RDS (07b), results/base/area_stats.RDS (04)
## Outputs: results/ice_front/gain_loss.csv            area gained / lost per segment
##          results/ice_front/gain_loss_ratios.csv     median ratios per trend class
##          results/ice_front/erosion_by_trend.csv     median erosion rates per trend class
##          results/ice_front/unclassified_intersections.csv
##          figures/mwe_erosion_velocity.pdf/.svg
##          results/ice_front/velocity_by_trend.csv (median and IQR of the ice velocity per lake)
## The trend class of each segment is taken from the current model selection, not
## from the file, so the classification by hand stays valid when only the class
## changes.
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))
library(patchwork)
sf_use_s2(FALSE)

seg_all <- trend_segments(readRDS(file.path(DIRS$results, "base", "area_stats.RDS")))

# ---- 1. Gain and loss per segment -------------------------------------------------
files <- list.files(DIRS$intersect, pattern = "\\.gpkg$", full.names = TRUE)
gl <- lapply(files, function(f) {
  g <- st_read(f, quiet = TRUE)
  loss <- tolower(trimws(as.character(g$loss)))
  tibble(file = basename(f), glacier_and_lake = g$glacier_and_lake[1], segment = g$segment[1],
         n_pieces = nrow(g), n_unclassified = sum(is.na(loss) | loss == ""),
         n_other = sum(!is.na(loss) & !loss %in% c("g", "l", "")),
         ice_erosion = sum(as.numeric(st_area(g))[loss %in% "g"]),
         lake_level  = sum(as.numeric(st_area(g))[loss %in% "l"]))
}) %>% bind_rows()

unclassified <- gl %>% filter(n_unclassified > 0 | n_other > 0)
write_csv(unclassified, file.path(DIRS$front, "unclassified_intersections.csv"))
if (nrow(unclassified)) message(nrow(unclassified), " files with pieces not classified as g or l ",
                                "(results/ice_front/unclassified_intersections.csv); they are left out.")

gl <- gl %>% filter(n_unclassified == 0, n_other == 0) %>%
  left_join(select(seg_all, glacier_and_lake, segment, trend), by = c("glacier_and_lake", "segment")) %>%
  filter(!is.na(trend)) %>%
  mutate(trend = factor(trend, levels = TREND_LEVELS))
write_csv(gl, file.path(DIRS$front, "gain_loss.csv"))

ratios <- gl %>%
  filter(ice_erosion > 0, lake_level > 0) %>%
  group_by(trend) %>%
  summarise(n = n(),
            erosion_over_level_median = median(ice_erosion / lake_level),
            erosion_over_level_q25 = quantile(ice_erosion / lake_level, 0.25),
            erosion_over_level_q75 = quantile(ice_erosion / lake_level, 0.75), .groups = "drop")
write_csv(ratios, file.path(DIRS$front, "gain_loss_ratios.csv"))
print(ratios)

# ---- 2. Panels ----------------------------------------------------------------------
# Sample sizes go into the axis labels ("Decreasing (n = 42)"), so that they never
# cover data points
n_labels <- function(d) {
  n <- table(factor(d$trend, levels = TREND_LEVELS))
  setNames(paste0(TREND_LABS[TREND_LEVELS], "<br>(n = ", n, ")"), TREND_LEVELS)
}
box_panel <- function(d, ylab) ggplot(d, aes(trend, y, colour = trend, fill = trend)) +
  geom_jitter(width = 0.15, height = 0, shape = 16, size = 1, alpha = 0.5) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.6, colour = "black", linewidth = 0.4) +
  scale_colour_trend(guide = "none") + scale_fill_trend(guide = "none") +
  scale_x_discrete(labels = n_labels(d)) +
  labs(x = "Trend in pre-j\u00f6kulhlaup lake area", y = ylab) +
  theme_paper() + md_axes() +
  theme(aspect.ratio = 1, axis.text.x = ggtext::element_markdown())

# Mass balance of the damming glacier per segment
mwe <- readRDS(file.path(DIRS$front, "mwe_segments.RDS")) %>% filter(n > 0) %>%
  transmute(trend = factor(trend, levels = TREND_LEVELS), y = mwe_mean)
p_mwe <- box_panel(mwe, "Mean mass balance of<br>the damming glacier [m w.e. yr<sup>\u22121</sup>]")

# Ice-dam erosion rate (median of the posterior rate per lake and trend class)
ero <- readRDS(file.path(DIRS$front, "erosion_draws.RDS")) %>%
  filter(startsWith(series, "front")) %>%
  mutate(rate = post_diff / obs_period) %>%
  group_by(glacier_and_lake, trend = trend_lake_area) %>%
  summarise(y = median(rate), lower = quantile(rate, 0.025), upper = quantile(rate, 0.975), .groups = "drop") %>%
  mutate(trend = factor(trend, levels = TREND_LEVELS))
write_csv(ero %>% group_by(trend) %>%
            summarise(n = n(), median = median(y), q25 = quantile(y, 0.25), q75 = quantile(y, 0.75)),
          file.path(DIRS$front, "erosion_by_trend.csv"))
p_ero <- box_panel(ero, "Ice-dam retreat rate [m yr<sup>\u22121</sup>]")

# Ice velocity at the dam: median of all points and years per lake and trend class
# (as for the erosion rate, so that n counts lakes in panels b and c)
vel <- readRDS(file.path(DIRS$front, "velocities_obs.RDS")) %>%
  filter(velocity <= VEL_MAX, velocity > 0, !is.na(col_class)) %>%
  group_by(glacier_and_lake, trend = col_class) %>%
  summarise(y = median(velocity), .groups = "drop") %>%
  mutate(trend = factor(trend, levels = TREND_LEVELS))
vel_summary <- vel %>% group_by(trend) %>%
  summarise(n = n(), median = median(y), q25 = quantile(y, 0.25), q75 = quantile(y, 0.75), .groups = "drop")
write_csv(vel_summary, file.path(DIRS$front, "velocity_by_trend.csv"))
print(vel_summary)   # numbers for the text (median and IQR per lake; same lakes as panel c)
p_vel <- box_panel(vel, "Mean annual ice velocity [m yr<sup>\u22121</sup>]") + scale_y_log10()

# Gain vs loss
g2 <- gl %>% filter(ice_erosion > 0, lake_level > 0)
lims <- range(c(g2$ice_erosion, g2$lake_level))
n_gl <- table(factor(g2$trend, levels = TREND_LEVELS))
strip_lab <- setNames(paste0(TREND_LABS[TREND_LEVELS], " (n = ", n_gl, ")"), TREND_LEVELS)
dec <- 10^(floor(log10(lims[1])):ceiling(log10(lims[2])))   # one tick per order of magnitude
p_gl <- ggplot(g2, aes(ice_erosion, lake_level, colour = trend)) +
  geom_abline(colour = "grey30") +
  geom_point(size = 1) +
  facet_wrap(~ trend, labeller = as_labeller(strip_lab)) +
  scale_x_log10(breaks = dec, labels = scales::label_log()) +
  scale_y_log10(breaks = dec, labels = scales::label_log()) +
  coord_equal(xlim = lims, ylim = lims) +
  scale_colour_trend(guide = "none") +
  labs(x = "Lake area gained by ice-dam retreat [m<sup>2</sup>]",
       y = "Lake area lost by lowering<br>of the lake level [m<sup>2</sup>]") +
  theme_paper() + md_axes() + theme(strip.background = element_blank())

p <- (p_mwe + p_ero + p_vel) / p_gl + plot_annotation(tag_levels = "a")
save_fig(p, "mwe_erosion_velocity", width = 180, height = 130)

# Panels for the assembled Figure 3 (16_figure3.R)
saveRDS(list(a = p_mwe, b = p_ero, c = p_vel, e = p_gl), file.path(DIRS$figures, "figure3_panels_abce.RDS"))
