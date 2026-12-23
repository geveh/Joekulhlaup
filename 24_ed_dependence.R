## =============================================================================
## Extended Data Figure 9: jokulhlaup size versus refilling interval within lakes.
## Reads results/dependence.RDS (05: event pairs, per-lake Spearman correlations,
## pooled Student-t regression). No model is fitted here; 05 no longer draws the
## figure.
##   a  residual pre-jokulhlaup lake area vs relative refilling interval (all
##      event pairs), regression with 95% credible band and 50 / 95% posterior
##      predictive intervals; marginal densities with central 50, 75, 95%
##   b  per-lake Spearman correlations (lakes with >= 5 pairs), stacked by region
## Output: figures/ed_dependence.pdf/.svg (180 x 110 mm)
## =============================================================================
if (!exists("ED_TEST")) source("00_config.R")
suppressPackageStartupMessages({ library(brms); library(patchwork) })

dep <- readRDS(file.path(DIRS$results, "dependence.RDS"))
d <- dep$pairs; per_lake <- dep$per_lake; m_pool <- dep$m_pool; slope <- dep$slope
if (!"lrel" %in% names(d)) d <- mutate(d, lrel = log(rel_dt))
r2 <- c(slope$r2, slope$r2_lo, slope$r2_hi)

d_plot <- d %>% mutate(Continent = continent_of(Major_RGI_Region))
pl_plot <- per_lake %>% filter(is.finite(rho)) %>% mutate(Continent = continent_of(Major_RGI_Region))

# Regression along the observed range: posterior mean line (median and 95% credible
# interval) and posterior predictive distribution (central 50 and 95% of new events).
grid <- tibble(lrel = seq(min(d$lrel), max(d$lrel), length.out = 100))
ep <- posterior_epred(m_pool, newdata = grid)
pp <- posterior_predict(m_pool, newdata = grid)
qs <- function(m, p) apply(m, 2, quantile, p)
pred <- grid %>% mutate(rel_dt = exp(lrel), fit = qs(ep, 0.5), fit_lo = qs(ep, 0.025), fit_hi = qs(ep, 0.975),
                        pp50_lo = qs(pp, 0.25), pp50_hi = qs(pp, 0.75), pp95_lo = qs(pp, 0.025), pp95_hi = qs(pp, 0.975))
rho_pooled <- cor(d$resid, d$rel_dt, method = "spearman")
sl <- slope

band_cols <- c("95%" = "grey85", "75%" = "grey65", "50%" = "grey40")
dens_bands <- function(v) {          # density of v with the central 50/75/95% marked
  dd <- density(v, n = 512, from = min(v), to = max(v))   # within the data range (= axis limits)
  q <- quantile(v, c(0.025, 0.125, 0.25, 0.5, 0.75, 0.875, 0.975))
  tibble(x = dd$x, y = dd$y) %>%
    mutate(band = case_when(x >= q[3] & x <= q[5] ~ "50%", x >= q[2] & x <= q[6] ~ "75%",
                            x >= q[1] & x <= q[7] ~ "95%", TRUE ~ NA_character_),
           band = factor(band, levels = names(band_cols))) %>%
    structure(median = unname(q[4]), q = q)
}
marg_theme <- theme_void(base_size = FIG_PT, base_family = FIG_FONT) + theme(legend.position = "none")

lx <- log10(d_plot$rel_dt)
dx <- dens_bands(lx); dy <- dens_bands(d_plot$resid)
x_lim <- range(lx); y_lim <- range(d_plot$resid)

p_top <- ggplot(dx, aes(10^x, y)) +
  geom_area(data = filter(dx, !is.na(band)), aes(fill = band, group = band), position = "identity") +
  geom_line(linewidth = 0.3) +
  geom_vline(xintercept = 10^attr(dx, "median"), linewidth = 0.4) +
  scale_x_log10(limits = 10^x_lim, expand = expansion(mult = 0.02)) +
  scale_fill_manual(values = band_cols, guide = "none") +
  labs(tag = "a",
       subtitle = sprintf(paste0("%d pairs of consecutive j\u00f6kulhlaups from %d lakes\n",
                                 "Slope %.2f [%.2f, %.2f] standard deviations per log unit\n",
                                 "Bayes R\u00b2 %.0f%% [%.0f, %.0f]; Spearman \u03c1 (all pairs) %.2f"),
                          nrow(d), n_distinct(d$glacier_and_lake), sl$slope, sl$lower, sl$upper,
                          100 * r2[1], 100 * r2[2], 100 * r2[3], rho_pooled)) +
  marg_theme + theme(plot.subtitle = element_text(size = FIG_PT, hjust = 0, lineheight = 1.1),
                     plot.tag = element_text(size = FIG_PT, face = "bold"))

p_right <- ggplot(dy, aes(x, y)) +
  geom_area(data = filter(dy, !is.na(band)), aes(fill = band, group = band), position = "identity") +
  geom_line(linewidth = 0.3) +
  geom_vline(xintercept = attr(dy, "median"), linewidth = 0.4) +
  scale_x_continuous(limits = y_lim, expand = expansion(mult = 0.02)) +
  scale_fill_manual(values = band_cols, guide = "none") +
  coord_flip() + marg_theme

p_a <- ggplot(d_plot, aes(rel_dt, resid)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3, linetype = "dashed") +
  geom_point_continent() +
  geom_ribbon(data = pred, aes(rel_dt, ymin = pp95_lo, ymax = pp95_hi), inherit.aes = FALSE,
              fill = NA, colour = "black", linetype = "dotted", linewidth = 0.3) +
  geom_ribbon(data = pred, aes(rel_dt, ymin = pp50_lo, ymax = pp50_hi), inherit.aes = FALSE,
              fill = NA, colour = "black", linetype = "dashed", linewidth = 0.3) +
  geom_ribbon(data = pred, aes(rel_dt, ymin = fit_lo, ymax = fit_hi), inherit.aes = FALSE, fill = "grey40", alpha = 0.4) +
  geom_line(data = pred, aes(rel_dt, fit), inherit.aes = FALSE, linewidth = 0.5) +
  scale_x_log10(limits = 10^x_lim, expand = expansion(mult = 0.02)) +
  scale_y_continuous(limits = y_lim, expand = expansion(mult = 0.02)) +
  scale_fill_continent() +
  labs(x = "Relative refilling interval (observed / expected)",
       y = "Residual pre-j\u00f6kulhlaup lake area (standardised)") +
  theme_paper() + guide_continent()

q_rho <- quantile(pl_plot$rho, c(0.025, 0.25, 0.5, 0.75, 0.975))
p_b <- ggplot(pl_plot, aes(rho, fill = Continent)) +
  geom_histogram(binwidth = 0.1, boundary = 0, colour = "white", linewidth = 0.2, position = "stack") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = q_rho[3], linewidth = 0.4) +
  scale_fill_continent(guide = "none") +      # same colours as in a (legend of a)
  scale_x_continuous(limits = c(-1, 1)) +
  scale_y_continuous(breaks = scales::breaks_pretty(), labels = scales::label_number(accuracy = 1)) +
  labs(x = "Spearman \u03c1 between lake size and refilling interval\n(per lake, lakes with \u2265 5 event pairs)",
       y = "Number of lakes", tag = "b",
       subtitle = sprintf("%d lakes; median \u03c1 %.2f (solid line)\n\u03c1 > 0 in %d lakes, \u03c1 > 0.5 in %d",
                          nrow(pl_plot), q_rho[3], sum(pl_plot$rho > 0), sum(pl_plot$rho > 0.5))) +
  theme_paper() + theme(plot.subtitle = element_text(size = FIG_PT, hjust = 0, lineheight = 1.1))

p <- p_top + plot_spacer() + p_b + p_a + p_right +
  plot_layout(design = "ABC\nDEC", widths = c(1, 0.22, 0.9), heights = c(0.22, 1), guides = "collect") &
  theme(legend.position = "bottom")
# design: A top density, B empty corner, C panel b (spans both rows),
#         D scatter, E right density
save_fig(p, "ed_dependence", width = 180, height = 110)
