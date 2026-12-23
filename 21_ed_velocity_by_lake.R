## =============================================================================
## Extended Data Figure 5: ITS_LIVE ice velocity at the dam during lake growth and
## lake shrinkage, for the lakes with both phases (credible turning point).
## Reads results/ice_front/velocities_obs.RDS (07b): velocity at four points
## downstream of the ice front in each year with a mapped jokulhlaup. Values above
## VEL_MAX (00_config.R) are excluded as outliers, as in 07c and 07e.
## 07b no longer draws this figure.
## Output: figures/ed_velocity_by_lake.pdf/.svg (89 x 95 mm) and
##         results/ice_front/velocity_by_lake.csv (medians per lake and phase).
## =============================================================================
if (!exists("ED_TEST")) source("00_config.R")

vel <- readRDS(file.path(DIRS$front, "velocities_obs.RDS"))
n_out <- sum(vel$velocity > VEL_MAX, na.rm = TRUE)

vl <- vel %>%
  filter(velocity <= VEL_MAX, velocity > 0, col_class %in% c("increase", "decrease")) %>%
  group_by(glacier_and_lake) %>% filter(n_distinct(col_class) == 2) %>% ungroup() %>%
  mutate(col_class = factor(col_class, levels = c("increase", "decrease")),
         lake = str_remove(glacier_and_lake, "^RGI60-\\d{2}\\.\\d{5}: "))

# medians per lake and phase; ratio shrinking / growing; lakes sorted by the ratio
med <- vl %>% group_by(glacier_and_lake, lake, col_class) %>%
  summarise(median = median(velocity), q25 = quantile(velocity, 0.25), q75 = quantile(velocity, 0.75),
            n_values = n(), n_years = n_distinct(year), .groups = "drop")
rt <- med %>% select(glacier_and_lake, lake, col_class, median) %>%
  pivot_wider(names_from = col_class, values_from = median) %>%
  mutate(ratio = decrease / increase) %>% arrange(ratio)
write_csv(left_join(med, select(rt, glacier_and_lake, ratio), by = "glacier_and_lake"),
          file.path(DIRS$front, "velocity_by_lake.csv"))
message(nrow(rt), " lakes with both phases; ", sum(rt$ratio > 1),
        " with faster ice during shrinkage; median ratio ", round(median(rt$ratio), 2),
        "; ", n_out, " values > ", VEL_MAX, " m/yr excluded")

vl  <- mutate(vl, lake = factor(lake, levels = rt$lake))
lab <- mutate(rt, lake = factor(lake, levels = rt$lake),
              label = paste0("\u00d7", formatC(ratio, format = "f", digits = 1)))
x_max <- max(vl$velocity)

p <- ggplot(vl, aes(velocity, lake, fill = col_class)) +
  geom_boxplot(position = position_dodge(width = 0.75), width = 0.65, linewidth = 0.25,
               outlier.size = 0.4, outlier.shape = 16, outlier.alpha = 0.5, alpha = 0.8) +
  geom_text(data = lab, aes(x = x_max * 2.2, y = lake, label = label), inherit.aes = FALSE,
            hjust = 1, family = FIG_FONT, size = FIG_PT / .pt) +
  annotate("text", x = x_max * 2.2, y = nrow(rt) + 0.5, label = "Shrinkage / growth", hjust = 1,
           vjust = 0, lineheight = 0.9, family = FIG_FONT, size = FIG_PT / .pt) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) +
  coord_cartesian(clip = "off") +
  scale_fill_manual(values = TREND_COLS[c("increase", "decrease")],
                    labels = c(increase = "Lake growth (increasing area)", decrease = "Lake shrinkage (decreasing area)"),
                    name = NULL) +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100, 300, 1000), labels = scales::label_comma(),
                limits = c(min(vl$velocity), x_max * 2.4)) +
  labs(x = "Mean annual ice velocity near the ice dam [m yr<sup>\u22121</sup>]", y = NULL) +
  theme_paper() + md_axes() +
  theme(legend.position = "top", legend.justification = "left", legend.direction = "vertical",
        legend.key.size = grid::unit(3, "mm"), legend.margin = margin(0, 0, 2, 0))
save_fig(p, "ed_velocity_by_lake", width = 89, height = 95)
