################################################################################
## 18_figure5.R
##
## Figure 5: lake-specific timing of peak hazard (main analysis, threshold A* =
## 90th percentile, hazard evaluated only within the observed record of each lake).
##   a  annual probability of at least one large jokulhlaup for every lake and year
##      of its record; lakes sorted within each region by the year of peak hazard;
##      triangles mark the peak, coloured by its position in the record (at the
##      start: true peak may predate the record; at the end: may come later)
##   b  number of lakes per region with peak hazard at the start, within, or at
##      the end of the record
##   c  annual probability of a large jokulhlaup at peak hazard, per region
##   d  pre-jokulhlaup lake area at peak hazard, by decade of the peak
## Triangle colours in a and point colours in c and d: position of the peak as in b.
## The previous panel b (median over all lakes) is dropped: it mainly showed the
## changing number of observed lakes (14 in 1984, about 100 in 2025).
##
## Inputs : results/base/hazard.RDS, results/base/peaks.RDS (04)
## Output : figures/figure5.pdf / .svg (180 x 130 mm)
## File is ASCII only (non-ASCII characters as \u escapes).
################################################################################

if (!exists("FIG5_TEST")) {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
}
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

FIG_W <- 180; FIG_H <- 130
JOK <- "j\u00f6kulhlaup"
REGION_ORDER <- c("Alaska", "Southern Andes", "Iceland", "Scandinavia", "Central Europe",
                  "Asia, Central", "Asia, South West")
REGION_LABS  <- c("Alaska" = "Alaska", "Southern Andes" = "Southern Andes", "Iceland" = "Iceland",
                  "Scandinavia" = "Scandinavia", "Central Europe" = "Central Europe",
                  "Asia, Central" = "Central Asia", "Asia, South West" = "South West Asia")
POS_LEVELS <- c("at or before record start", "within record", "at or after record end")
POS_LABS   <- c("At record start", "Within record", "At record end")
POS_COLS   <- viridisLite::viridis(3, end = 0.9)   # same three colours as Fig. 4a (viridis, end = 0.9)
names(POS_LABS) <- names(POS_COLS) <- POS_LEVELS
# hazard tiles in panel a: grey ramp, so the tiles do not compete with the
# position colours (viridis) used for triangles, bars and points
# warm reds (viridis "rocket"), light = low
if (!exists("HAZ_COLS")) HAZ_COLS <- rev(viridisLite::rocket(5, begin = 0.1, end = 0.95))

# ---- Data ---------------------------------------------------------------------
pk <- readRDS(file.path(DIRS$results, "base", "peaks.RDS")) %>%
  mutate(region = factor(Major_RGI_Region, levels = REGION_ORDER),
         pos = factor(peak_position, levels = POS_LEVELS),
         decade = factor(decade, levels = paste0(seq(1980, 2020, 10), "s"))) %>%
  group_by(region) %>%
  arrange(peak_year, first_obs, .by_group = TRUE) %>%
  mutate(row = row_number()) %>%
  ungroup()
stopifnot(!any(is.na(pk$region)), !any(is.na(pk$pos)))
hz <- readRDS(file.path(DIRS$results, "base", "hazard.RDS")) %>%
  inner_join(select(pk, glacier_and_lake, region, row), by = "glacier_and_lake")

theme_f5 <- theme_paper() + md_axes() +
  theme(strip.background = element_blank(), plot.margin = margin(1, 1, 1, 1, unit = "mm"),
        legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"))

tot <- pk %>% count(pos) %>%
  mutate(lab = sprintf("%s: %d (%.0f%%)", POS_LABS[as.character(pos)], n, 100 * n / sum(n)))

# ---- a: hazard time series per lake ------------------------------------------------
p_a <- ggplot(hz, aes(year, row)) +
  geom_point(data = pk, aes(peak_year, row, fill = pos), shape = 25,
             size = 1.1, stroke = 0.2, colour = "grey75") +
  scale_fill_manual(values = POS_COLS, labels = tot$lab, name = "Peak hazard (lakes)",
                    guide = guide_legend(title.position = "top", ncol = 1, order = 2,
                                         override.aes = list(size = 1.6))) +
  ggnewscale::new_scale_fill() +
  geom_tile(aes(fill = p_large_median), width = 1, height = 0.9) +
  scale_fill_gradientn(colours = HAZ_COLS, limits = c(0, NA), name = paste0("Annual probability of a large ", JOK),
                       guide = guide_colourbar(title.position = "top", order = 1, barwidth = unit(32, "mm"),
                                               barheight = unit(2.5, "mm"))) +
  facet_grid(region ~ ., scales = "free_y", space = "free_y", switch = "y",
             labeller = labeller(region = REGION_LABS)) +
  scale_x_continuous(limits = STUDY_PERIOD + c(-0.5, 0.5), expand = expansion(add = c(0, 1)),
                     breaks = seq(1985, 2025, 10)) +
  scale_y_continuous(expand = expansion(add = 0.6)) +
  labs(x = "Year", y = NULL, tag = "a") +
  theme_f5 +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text.y.left = element_text(angle = 0, hjust = 1, size = FIG_PT, family = FIG_FONT),
        strip.placement = "outside", panel.spacing.y = unit(0.8, "mm"),
        legend.position = "bottom", legend.justification = "right", legend.box = "horizontal", legend.box.just = "top",
        legend.spacing.y = unit(1, "mm"))
# draw tiles below the triangles (layers were added in the order points, tiles)
p_a$layers <- rev(p_a$layers)

# ---- b: position of the peak per region ------------------------------------------------
cnt <- pk %>% count(region, pos, .drop = FALSE) %>%
  mutate(region = factor(region, levels = rev(REGION_ORDER)))
p_b <- ggplot(cnt, aes(n, region, fill = pos)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = POS_COLS, guide = "none") +
  scale_y_discrete(labels = REGION_LABS) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Number of lakes", y = NULL, tag = "b") +
  theme_f5

# ---- c: probability at peak hazard per region --------------------------------------------
p_c <- ggplot(pk, aes(peak_prob, factor(region, levels = rev(REGION_ORDER)))) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3, fill = NA) +
  geom_point(aes(colour = pos), size = 0.7, alpha = 0.8, position = position_jitter(height = 0.15, seed = 1)) +
  scale_colour_manual(values = POS_COLS, guide = "none") +
  scale_y_discrete(labels = REGION_LABS) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = paste0("Annual probability of a large ", JOK, "<br>at peak hazard"), y = NULL, tag = "c") +
  theme_f5

# ---- d: lake area at peak hazard by decade -----------------------------------------------
p_d <- ggplot(pk, aes(decade, peak_area / 1e6)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3, fill = NA) +
  geom_point(aes(colour = pos), size = 0.7, alpha = 0.8, position = position_jitter(width = 0.15, seed = 1)) +
  scale_colour_manual(values = POS_COLS, guide = "none") +
  scale_x_discrete(labels = function(x) paste0(x, "\n(n = ", table(pk$decade)[x], ")")) +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  labs(x = "Decade of peak hazard", y = "Lake area at<br>peak hazard [km<sup>2</sup>]",
       tag = "d") +
  theme_f5

right <- p_b / p_c / p_d + plot_layout(heights = c(1, 1, 1))
fig <- (p_a | right) + plot_layout(widths = c(1.15, 1))
save_fig(fig, "figure5", width = FIG_W, height = FIG_H)

print(pk %>% count(pos) %>% mutate(pct = round(100 * n / sum(n))))
print(pk %>% group_by(region) %>% summarise(n = n(), p_med = median(peak_prob),
                                            q25 = quantile(peak_prob, 0.25), q75 = quantile(peak_prob, 0.75)))
print(pk %>% group_by(decade) %>% summarise(n = n(), area_km2 = median(peak_area) / 1e6,
                                            q25 = quantile(peak_area, 0.25) / 1e6, q75 = quantile(peak_area, 0.75) / 1e6))
