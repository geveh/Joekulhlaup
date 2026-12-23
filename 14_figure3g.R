################################################################################
## 14_figure3g.R
##
## Figure 3g: migration of the ice front at Lake No Lake, with the turning point
## (TP) in pre-jokulhlaup lake area and the ice-front retreat rates before and
## after it written into the panel.
##
## Needs (no refitting):
##   results/ice_front/lakes/RGI60-01_01521__Lake_No_Lake.RDS   (cache from 07a)
##   results/base/area_stats.RDS                                 (TP and interval, 04)
## Output: figures/figure3g.pdf / .svg
## File is ASCII only (non-ASCII characters as \u escapes).
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))
library(dplyr)
library(ggplot2)
library(ggtext)

EXAMPLE_LAKE <- "RGI60-01.01521: Lake No Lake"
WIDTH_MM  <- 63    # next to panel f (113 mm) in the 180 mm wide Figure 3
HEIGHT_MM <- 40    # same height as panel f
COL_FRONT <- "#0072B2"   # same blue as the ice-front triangles in 07a

# ---- Data ---------------------------------------------------------------------
cache <- readRDS(file.path(DIRS$front, "lakes", paste0(lake_file_id(EXAMPLE_LAKE), ".RDS")))
pa    <- cache$plot
obs   <- pa$obs
stats <- pa$stats %>% filter(series == "front")
fits  <- pa$fits[startsWith(names(pa$fits), "front")]

tp <- readRDS(file.path(DIRS$results, "base", "area_stats.RDS")) %>%
  filter(glacier_and_lake == EXAMPLE_LAKE) %>%
  select(bp_loc_median, bp_loc_lower, bp_loc_upper)
stopifnot(nrow(tp) == 1, !is.na(tp$bp_loc_median))

# n per segment (outlines before / after the TP)
n_pre  <- sum(obs$t <  tp$bp_loc_median)
n_post <- sum(obs$t >= tp$bp_loc_median)

fmt_rate <- function(seg) {
  r <- stats %>% filter(segment == seg)
  sprintf("%.0f [%.0f, %.0f] m yr<sup>\u22121</sup>",
          r$rate_m_per_yr, r$rate_lower_m_per_yr, r$rate_upper_m_per_yr)
}
tp_lab <- sprintf("TP %.0f [%.0f, %.0f]", tp$bp_loc_median, tp$bp_loc_lower, tp$bp_loc_upper)

y_rng <- range(c(obs$rel_front, unlist(lapply(fits, function(f) f$plot_df$upper))), na.rm = TRUE)
# one label box in the empty lower right corner (as in the submitted figure)
fmt_short <- function(seg) {
  r <- stats %>% filter(segment == seg)
  sprintf("%.0f [%.0f, %.0f]", r$rate_m_per_yr, r$rate_lower_m_per_yr, r$rate_upper_m_per_yr)
}
y_top <- y_rng[2] + 0.30 * diff(y_rng)
labs_df <- tibble(
  x     = c(min(obs$t), max(obs$t)),
  y     = c(y_top, y_rng[1]),
  hjust = c(0, 1), vjust = c(1, 0),
  label = c(paste0("Before TP [m yr<sup>\u22121</sup>]:<br>", fmt_short("pre"),  "<br>n = ", n_pre),
            paste0("After TP [m yr<sup>\u22121</sup>]:<br>",  fmt_short("post"), "<br>n = ", n_post)))

# ---- Plot ---------------------------------------------------------------------
ribbon_layers <- lapply(fits, function(f) {
  if (is.null(f)) return(NULL)
  list(geom_ribbon(data = f$plot_df, aes(x = x, ymin = lower, ymax = upper),
                   fill = COL_FRONT, alpha = 0.2, inherit.aes = FALSE),
       geom_line(data = f$plot_df, aes(x = x, y = estimate),
                 colour = COL_FRONT, linewidth = 0.6, inherit.aes = FALSE))
})

p <- ggplot(obs, aes(t, rel_front)) +
  annotate("rect", xmin = tp$bp_loc_lower, xmax = tp$bp_loc_upper,
           ymin = -Inf, ymax = Inf, fill = "grey85") +
  geom_vline(xintercept = tp$bp_loc_median, linetype = "dashed", linewidth = 0.4) +
  annotate("text", x = max(obs$t), y = y_top, label = sub(" \\[", "\n[", tp_lab),
           hjust = 1, vjust = 1, size = FIG_PT / .pt, lineheight = 0.9) +
  ribbon_layers +
  geom_line(colour = COL_FRONT, linewidth = 0.3) +
  geom_point(aes(size = area_km2, fill = col_class), shape = 25, colour = COL_FRONT, stroke = 0.3) +
  ggtext::geom_richtext(data = labs_df, aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
                        inherit.aes = FALSE, label.padding = unit(0, "mm"), size = FIG_PT / .pt,
                        fill = NA, label.colour = NA, family = FIG_FONT) +
  scale_fill_manual(values = TREND_COLS, labels = TREND_LABS,
                    limits = TREND_LEVELS[TREND_LEVELS %in% as.character(obs$col_class)],
                    name = "Trend in lake area") +
  scale_size(range = c(0.4, 1.6), breaks = c(1, 2, 3),
             name = "Pre-j\u00f6kulhlaup lake area [km<sup>2</sup>]") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.02))) +
  labs(x = "Year", y = "Ice-front retreat<br>since first observation [m]") +
  guides(fill = guide_legend(override.aes = list(shape = 22, size = 3, colour = "grey30"), order = 1),
         size = guide_legend(override.aes = list(fill = "grey70", colour = "grey30"), order = 2)) +
  theme_paper(legend = "none") +
  theme(legend.title = ggtext::element_markdown(size = FIG_PT, family = FIG_FONT),
        legend.key.size = unit(3, "mm"),
        legend.box = "vertical", legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(-2, 0, 0, 0)) +
  md_axes()

save_fig(p, "figure3g", width = WIDTH_MM, height = HEIGHT_MM)
saveRDS(p, file.path(DIRS$figures, "figure3_panel_g.RDS"))   # for 16_figure3.R
message(tp_lab, " | before: ", fmt_rate("pre"), " | after: ", fmt_rate("post"))
