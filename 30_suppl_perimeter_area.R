## =============================================================================
## Supplementary Figure 9: perimeter versus area of the mapped lake outlines
## (log-log regression used in 01_prepare_data.R to estimate the perimeter, and
## thus the mapping error, of lake areas without an own outline).
## Redraws the figure of 01 from data/lakes_analysis.RDS with the regions of all
## ED/SI figures and readable axes; the regression is refitted here and is the same
## as in 01 (only outlines with poly_status == "ok"; perim_before of these rows
## is the measured perimeter). 01 does not need to be rerun.
## Output: figures/supplementary_figure_9.pdf/.svg (89 x 100 mm)
## =============================================================================
if (!exists("SF_TEST")) source("00_config.R")

dat <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
pa_dat <- dat %>% filter(poly_status == "ok") %>%
  mutate(Continent = continent_of(Major_RGI_Region))
pa_fit <- lm(log(perim_before) ~ log(Lake_area_before), data = pa_dat)
pa_ci <- confint(pa_fit)
message("ln U = ", paste(round(coef(pa_fit), 3), collapse = " + ln A x "),
        "; slope 95% CI ", paste(round(pa_ci[2, ], 3), collapse = " to "),
        "; R2 = ", round(summary(pa_fit)$r.squared, 3), "; n = ", nrow(pa_dat))

pa_grid <- tibble(Lake_area_before = exp(seq(log(min(pa_dat$Lake_area_before)),
                                             log(max(pa_dat$Lake_area_before)), length.out = 100)))
pa_pred <- predict(pa_fit, newdata = pa_grid, interval = "prediction", level = 0.95)
pa_grid <- pa_grid %>% mutate(fit = exp(pa_pred[, "fit"]), lwr = exp(pa_pred[, "lwr"]), upr = exp(pa_pred[, "upr"]))

mns <- function(v, d = 2) sub("^-", "\u2212", sprintf(paste0("%.", d, "f"), v))
pa_lab <- sprintf("ln U = %s + %s ln A\nslope 95%% CI [%s, %s]\nR\u00b2 = %s, n = %s outlines",
                  mns(coef(pa_fit)[1]), mns(coef(pa_fit)[2]), mns(pa_ci[2, 1]), mns(pa_ci[2, 2]),
                  mns(summary(pa_fit)$r.squared), format(nrow(pa_dat), big.mark = ","))

# area in km2 on the axis (easier to read than m2); the fit is in m2 and m
p <- ggplot(pa_dat, aes(Lake_area_before / 1e6, perim_before / 1e3)) +
  geom_ribbon(data = pa_grid, aes(x = Lake_area_before / 1e6, ymin = lwr / 1e3, ymax = upr / 1e3),
              inherit.aes = FALSE, fill = "grey85") +
  geom_point(aes(fill = Continent), shape = 21, colour = "grey40", stroke = 0.15, size = 1, alpha = 0.8) +
  geom_line(data = pa_grid, aes(x = Lake_area_before / 1e6, y = fit / 1e3), inherit.aes = FALSE, linewidth = 0.5) +
  annotate("text", x = min(pa_dat$Lake_area_before) / 1e6, y = max(pa_dat$perim_before) / 1e3,
           hjust = 0, vjust = 1, size = FIG_PT / ggplot2::.pt, family = FIG_FONT, lineheight = 0.95, label = pa_lab) +
  scale_x_log10(breaks = 10^(-3:2), labels = c("0.001", "0.01", "0.1", "1", "10", "100")) +
  scale_y_log10(breaks = 10^(-1:2), labels = c("0.1", "1", "10", "100")) +
  annotation_logticks(sides = "bl", linewidth = 0.2, short = grid::unit(0.6, "mm"),
                      mid = grid::unit(1, "mm"), long = grid::unit(1.4, "mm")) +
  scale_fill_continent() +
  labs(x = "Pre-j\u00f6kulhlaup lake area [km<sup>2</sup>]", y = "Perimeter of lake outline [km]") +
  theme_paper() + md_axes() + theme(legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 3, byrow = TRUE, override.aes = list(size = 2, alpha = 1)))
save_fig(p, "supplementary_figure_9", width = 89, height = 100)
