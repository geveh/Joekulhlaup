################################################################################
## 17_figure4.R
##
## Figure 4: no robust evidence for changes in jokulhlaup frequency (main
## analysis: years counted from the first mapped jokulhlaup of each lake).
##   a  reported jokulhlaups per lake and year, 1984-2025; grey background: years
##      in which the lakes of a region had a median of < 5 (darker) or 5-36 (light)
##      cloud-free images; 37 images is where the probability of reporting at least
##      one jokulhlaup per year exceeds 50% (logistic regression, Extended Data).
##      Needs the image file of the old analysis; without it no shading.
##   b  annual jokulhlaup rate lambda at the centre of the record (posterior median
##      and 95% credible interval); grey lines: regional median of the lake medians
##      (solid) and their interquartile range (dashed), as reported in the text
##   c  annual change in lambda [% per year] (posterior median and 95% CI); blue:
##      credibly increasing, red: credibly decreasing; numbers per region in the
##      upper left corner (only where at least one lake changes credibly)
## Axis titles avoid the Greek lambda (not in the Windows native encoding).
## Lakes are grouped by RGI region and ordered within each region by the lower
## bound of the change in c (as in the submitted figure).
##
## Inputs : results/base/count_stats.RDS (04), data/lakes_analysis.RDS (01),
##          BASE_DIR/available_satellite images.RDS (old analysis; optional)
## Output : figures/figure4.pdf / .svg (180 x 150 mm)
## File is ASCII only (non-ASCII characters as \u escapes).
################################################################################

if (!exists("FIG4_TEST")) {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
}
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

FIG_W <- 180; FIG_H <- 150
IMG_FILE <- file.path(BASE_DIR, "available_satellite images.RDS")
IMG_LOW  <- 5      # regional median of cloud-free (<10%) images per lake and year below IMG_LOW: darker grey
IMG_MID  <- 37     # below IMG_MID (50% reporting probability, logistic regression, ED 8): light grey
COL_LOW  <- "#E6D9C3"   # light sand: distinct from the grey bars in c
COL_MID  <- "#F5EFE5"
JOK      <- "j\u00f6kulhlaup"
REGION_ORDER <- c("Alaska", "Southern Andes", "Iceland", "Scandinavia", "Central Europe",
                  "Asia, Central", "Asia, South West")
REGION_LABS  <- c("Alaska" = "Alaska", "Southern Andes" = "Southern Andes", "Iceland" = "Iceland",
                  "Scandinavia" = "Scandinavia", "Central Europe" = "Central Europe",
                  "Asia, Central" = "Central Asia", "Asia, South West" = "South West Asia")
COL_INC <- unname(TREND_COLS["increase"]); COL_DEC <- unname(TREND_COLS["decrease"])

# ---- Data ---------------------------------------------------------------------
cs <- readRDS(file.path(DIRS$results, "base", "count_stats.RDS")) %>%
  mutate(region = factor(Major_RGI_Region, levels = REGION_ORDER),
         class = case_when(pct_change_lower > 0 ~ "increase",
                           pct_change_upper < 0 ~ "decrease", TRUE ~ "unchanged")) %>%
  group_by(region) %>%
  arrange(pct_change_lower, .by_group = TRUE) %>%
  mutate(row = row_number()) %>%
  ungroup()
stopifnot(!any(is.na(cs$region)))
key <- select(cs, glacier_and_lake, region, row)

ev <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS")) %>%
  mutate(year = floor(Image_date_before_dec)) %>%
  filter(year >= STUDY_PERIOD[1], year <= STUDY_PERIOD[2]) %>%
  count(glacier_and_lake, year, name = "n") %>%
  inner_join(key, by = "glacier_and_lake") %>%
  mutate(n_cls = factor(pmin(n, 3), levels = 1:3, labels = c("1", "2", "\u2265 3")))

# years with few cloud-free images per region (optional)
shade <- NULL
if (file.exists(IMG_FILE)) {
  shade <- readRDS(IMG_FILE) %>%
    filter(cc_flag == "<10%") %>%
    inner_join(key, by = "glacier_and_lake") %>%
    group_by(region, year) %>%
    summarise(med = median(n), .groups = "drop") %>%
    filter(med < IMG_MID, year >= STUDY_PERIOD[1], year <= STUDY_PERIOD[2]) %>%
    mutate(img = factor(ifelse(med < IMG_LOW, "low", "mid"), levels = c("low", "mid")))
} else message("Image file not found (", IMG_FILE, "): panel a without grey shading")

reg <- cs %>% group_by(region) %>%
  summarise(med = median(freq_at_xbar_median), q25 = quantile(freq_at_xbar_median, 0.25),
            q75 = quantile(freq_at_xbar_median, 0.75), n = n(),
            n_inc = sum(class == "increase"), n_dec = sum(class == "decrease"), .groups = "drop") %>%
  mutate(lab_inc = sprintf("%d (%.0f%%)", n_inc, 100 * n_inc / n),
         lab_dec = sprintf("%d (%.0f%%)", n_dec, 100 * n_dec / n))

# ---- Shared settings -------------------------------------------------------------
facet <- facet_grid(region ~ ., scales = "free_y", space = "free_y", switch = "y",
                    labeller = labeller(region = REGION_LABS))
y_rows <- scale_y_continuous(expand = expansion(add = 0.6))
base_theme <- theme_paper() + md_axes() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.background = element_blank(), panel.spacing.y = unit(0.8, "mm"),
        plot.margin = margin(1, 1, 1, 1, unit = "mm"))
no_strip <- theme(strip.text.y.left = element_blank())

# ---- a: reported jokulhlaups --------------------------------------------------------
img_labs <- c(low = paste0("< ", IMG_LOW), mid = paste0(IMG_LOW, "\u2013", IMG_MID - 1))
has_newscale <- requireNamespace("ggnewscale", quietly = TRUE)
if (!is.null(shade) && !has_newscale)
  message("Package ggnewscale missing: grey shading drawn without legend (install.packages(\"ggnewscale\"))")
shade_layers <- if (is.null(shade)) NULL else if (has_newscale) list(
  geom_rect(data = shade, aes(xmin = year - 0.5, xmax = year + 0.5, ymin = -Inf, ymax = Inf, fill = img),
            inherit.aes = FALSE),
  scale_fill_manual(values = c(low = COL_LOW, mid = COL_MID), labels = img_labs,
                    name = "Cloud-free images per lake and year",
                    guide = guide_legend(title.position = "left", nrow = 1, order = 2)),
  ggnewscale::new_scale_fill()
) else list(
  geom_rect(data = shade, aes(xmin = year - 0.5, xmax = year + 0.5, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = ifelse(shade$img == "low", COL_LOW, COL_MID)))

p_a <- ggplot(ev, aes(year, row)) +
  shade_layers +
  geom_tile(aes(fill = n_cls), width = 0.9, height = 0.8) +
  scale_fill_viridis_d(name = paste0("Reported ", JOK, "s per year"), option = "D", end = 0.9,
                       guide = guide_legend(title.position = "left", nrow = 1, order = 1)) +
  scale_x_continuous(limits = STUDY_PERIOD + c(-0.5, 0.5), expand = expansion(add = c(0, 1)), breaks = seq(1985, 2025, 10)) +
  facet + y_rows +
  labs(x = "Year", y = NULL, tag = "a") +
  base_theme +
  theme(strip.text.y.left = element_text(angle = 0, hjust = 1, size = FIG_PT, family = FIG_FONT),
        strip.placement = "outside", legend.position = "bottom",
        legend.key.size = unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(0, "mm"))

# ---- b: annual rate --------------------------------------------------------------------
p_b <- ggplot(cs, aes(y = row)) +
  geom_vline(data = reg, aes(xintercept = med), colour = "grey45", linewidth = 0.3) +
  geom_vline(data = reg, aes(xintercept = q25), colour = "grey45", linewidth = 0.3, linetype = "dashed") +
  geom_vline(data = reg, aes(xintercept = q75), colour = "grey45", linewidth = 0.3, linetype = "dashed") +
  geom_linerange(aes(xmin = freq_at_xbar_lower, xmax = freq_at_xbar_upper), colour = "#90C8F0", linewidth = 0.8) +
  geom_point(aes(x = freq_at_xbar_median), colour = "#0C447C", size = 0.5) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.03))) +
  facet + y_rows +
  labs(x = paste0("Annual ", JOK, " rate [yr<sup>\u22121</sup>]"), y = NULL, tag = "b") +
  base_theme + no_strip + theme(legend.position = "none")

# ---- c: annual change in the rate ------------------------------------------------------
x_rng <- range(c(cs$pct_change_lower, cs$pct_change_upper))
p_c <- ggplot(cs, aes(y = row)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_linerange(aes(xmin = pct_change_lower, xmax = pct_change_upper, colour = class), linewidth = 0.8) +
  geom_point(aes(x = pct_change_median), colour = "white", size = 0.35) +
  geom_text(data = filter(reg, n_inc > 0), aes(x = x_rng[1], y = Inf, label = lab_inc), colour = COL_INC,
            hjust = 0, vjust = 1.3, size = FIG_PT / .pt, family = FIG_FONT, inherit.aes = FALSE) +
  geom_text(data = filter(reg, n_dec > 0), aes(x = x_rng[1], y = Inf, label = lab_dec, vjust = ifelse(n_inc > 0, 2.6, 1.3)),
            colour = COL_DEC, hjust = 0, size = FIG_PT / .pt, family = FIG_FONT, inherit.aes = FALSE) +
  scale_colour_manual(values = c(increase = COL_INC, decrease = COL_DEC, unchanged = "grey65"), guide = "none") +
  facet + y_rows +
  labs(x = paste0("Change in ", JOK, " rate [% yr<sup>\u22121</sup>]"), y = NULL, tag = "c") +
  base_theme + no_strip + theme(legend.position = "none")

# The two legends of a go below panel a, one above the other (guide_area),
# so that it does not shift the x axes of b and c.
fig <- p_a + p_b + p_c + guide_area() +
  plot_layout(design = "ABC\nD##", widths = c(1.35, 0.8, 0.8), heights = c(1, 0.05), guides = "collect") &
  theme(legend.box.margin = margin(0, 0, 0, 0), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(0, "mm"), legend.box = "vertical",
        legend.spacing.y = unit(0.5, "mm"))
save_fig(fig, "figure4", width = FIG_W, height = FIG_H)
print(reg %>% select(region, n, med, q25, q75, n_inc, n_dec))
message("Credibly increasing: ", sum(cs$class == "increase"), " lakes (", round(100 * mean(cs$class == "increase")),
        "%); decreasing: ", sum(cs$class == "decrease"), " (", round(100 * mean(cs$class == "decrease")), "%)")
