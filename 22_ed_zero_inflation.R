## =============================================================================
## Extended Data Figure 6: zero-inflation probability pi of the jokulhlaup count
## models (ZIP, main analysis), per lake (a) and per region (b).
## Reads results/base/count_stats.RDS (04). No model is fitted here.
## pi = probability that a year is a structural zero, i.e. a year without a
## reported jokulhlaup beyond those expected from the jokulhlaup rate.
## Output: figures/ed_zero_inflation.pdf/.svg (180 x 75 mm)
## =============================================================================
if (!exists("ED_TEST")) source("00_config.R")
library(patchwork)

cs <- readRDS(file.path(DIRS$results, "base", "count_stats.RDS")) %>%
  mutate(Continent = continent_of(Major_RGI_Region))
if (any(cs$has_zi_trend))
  message(sum(cs$has_zi_trend), " lakes have a trend in pi; the figure shows pi at the start of the record")

d <- cs %>% arrange(pi_start_median) %>% mutate(rank = row_number())
med <- median(d$pi_start_median); q <- quantile(d$pi_start_median, c(0.25, 0.75))
n_hi <- sum(d$pi_start_median > 0.25)
message(sprintf("pi: median %.2f (IQR %.2f-%.2f); > 0.25 at %d lakes (%.0f%%)",
                med, q[1], q[2], n_hi, 100 * n_hi / nrow(d)))

pa <- ggplot(d, aes(rank, pi_start_median)) +
  geom_hline(yintercept = 0.25, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_hline(yintercept = med, colour = "grey40", linewidth = 0.3) +
  geom_linerange(aes(ymin = pi_start_lower, ymax = pi_start_upper, colour = Continent),
                 linewidth = 0.3, alpha = 0.6, show.legend = FALSE) +
  geom_point(aes(fill = Continent), shape = 21, colour = "grey30", stroke = 0.2, size = 1.1) +
  annotate("text", x = 1, y = c(0.25, med), label = c("25%", sprintf("Median %.2f", med)),
           hjust = 0, vjust = -0.4, family = FIG_FONT, size = FIG_PT / .pt, colour = "grey30") +
  scale_fill_continent() + scale_colour_continent() +
  scale_x_continuous(expand = expansion(add = 1)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Lakes, ranked by the median of \u03c0", y = "Zero-inflation probability \u03c0") +
  theme_paper() + guide_continent() +
  theme(legend.position = "bottom", legend.key.size = grid::unit(3, "mm"))

set.seed(1)
pb <- ggplot(d, aes(pi_start_median, fct_rev(Continent))) +
  geom_vline(xintercept = 0.25, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.25, fill = NA) +
  geom_jitter(aes(fill = Continent), shape = 21, colour = "grey30", stroke = 0.2, size = 1.1,
              height = 0.15, width = 0, show.legend = FALSE) +
  geom_text(data = count(d, Continent), aes(x = Inf, y = fct_rev(Continent), label = paste0("n = ", n)),
            inherit.aes = FALSE, hjust = 1.1, family = FIG_FONT, size = FIG_PT / .pt) +
  scale_fill_continent() +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Zero-inflation probability \u03c0 (median)", y = NULL) +
  theme_paper()

tag <- function(p, l) p + labs(tag = l) + theme(plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"))
p <- tag(pa, "a") + tag(pb, "b") + plot_layout(widths = c(1.5, 1), guides = "collect") &
  theme(legend.position = "bottom")
save_fig(p, "ed_zero_inflation", width = 180, height = 80)
