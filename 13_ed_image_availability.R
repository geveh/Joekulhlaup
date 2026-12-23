################################################################################
## 13_ed_image_availability.R
##
## Merged Extended Data figure (replaces former Extended Data Figures 6 and 8):
##   a  satellite image availability per lake and year (median and IQR,
##      <10% and 50-100% cloud cover; decadal medians; satellite launches)
##   b  mean annual jokulhlaup rate per lake
##   c  probability of reporting at least one jokulhlaup per year versus image
##      availability (hierarchical logistic regression, population level),
##      with densities of image availability for years with and without
##      reported jokulhlaups on top
##
## Uses the same data and model as R_code/image_frequency_and_mass_loss.R, so
## all numbers (e.g. the 50% threshold) stay unchanged. Input files are read
## from the input folder BASE_DIR:
##   - available_satellite images.RDS   (written by that script)
##   - filtered_data_SF.RDS
## The fitted model is stored in results/brm_mod_rs.RDS (fitted once if missing).
##
## Output: figures/ed_image_availability.pdf / .svg (180 x 120 mm, Arial 7 pt),
## i.e. in the same folder as all other figures of the revision.
## File is ASCII only (non-ASCII characters as \u escapes).
################################################################################

source("00_config.R")
library(dplyr)
library(tidyr)
library(sf)
library(ggplot2)
library(patchwork)
library(brms)
library(tidybayes)

MODEL_FILE <- file.path(DIRS$results, "brm_mod_rs.RDS")

PLOT_FONT <- FIG_FONT
COL_LT10  <- "darkorange"   # <10% cloud cover (as in the former figure)
COL_ALL   <- "navy"         # 50-100% cloud cover
COL_NO    <- "grey60"       # years without reported jokulhlaup
COL_YES   <- "#08306B"      # years with at least one reported jokulhlaup
JOK       <- "j\u00f6kulhlaup"

theme_ed <- theme_bw(base_size = 7, base_family = PLOT_FONT) +
  theme(text             = element_text(size = 7, family = PLOT_FONT),
        axis.text        = element_text(size = 7, colour = "black"),
        panel.grid       = element_blank(),
        panel.background = element_blank(),
        legend.key.size  = unit(3, "mm"),
        legend.background = element_blank(),
        plot.tag         = element_text(size = 8, face = "bold"))

# ---- Data (identical to image_frequency_and_mass_loss.R) ----------------------
data.filt.sf <- readRDS(file.path(BASE_DIR, "filtered_data_SF.RDS")) %>%
  st_drop_geometry() %>%
  filter(Lake != "n622",
         glacier_and_lake != "RGI60-17.15898: NA")

images.bind <- readRDS(file.path(BASE_DIR, "available_satellite images.RDS"))

glof.count <- data.filt.sf %>%
  mutate(year = floor(Image_date_before_dec)) %>%
  group_by(glacier_and_lake) %>%
  count(year, name = "nglofs")

glof.images <- images.bind %>%
  left_join(glof.count, by = c("glacier_and_lake", "year")) %>%
  mutate(nglofs = tidyr::replace_na(nglofs, 0L))

glof.dat <- glof.images %>%
  filter(cc_flag == "<10%") %>%
  mutate(nglofs_bin = if_else(nglofs > 1, 1L, nglofs),
         log_n      = log10(n + 1)) %>%
  filter(Continent != "High Mountain Asia" | (year >= 1990 & year <= 2024))

# ---- Model (re-used if already saved) ----------------------------------------
if (file.exists(MODEL_FILE)) {
  brm.mod_rs <- readRDS(MODEL_FILE)
} else {
  brm.mod_rs <- brm(
    nglofs_bin ~ log_n + (log_n | glacier_and_lake),
    family  = bernoulli(link = "logit"),
    data    = glof.dat,
    prior   = prior(student_t(3, 0, 2.5), class = "b"),
    chains  = 4, cores = 4, iter = 10000, warmup = 2000,
    control = list(adapt_delta = 0.95))
  saveRDS(brm.mod_rs, MODEL_FILE)
}

# ---- a: image availability ------------------------------------------------------
annual.images <- images.bind %>%
  filter(Continent != "High Mountain Asia" | (year >= 1990 & year <= 2024)) %>%
  group_by(year, cc_flag) %>%
  summarise(med_count = median(n),
            q25 = quantile(n, 0.25),
            q75 = quantile(n, 0.75), .groups = "drop") %>%
  mutate(across(c(med_count, q25, q75), ~ pmax(.x, 1))) %>%
  filter(cc_flag != "10-50%", year >= 1984, year <= 2025) %>%
  mutate(cc_flag = factor(cc_flag, levels = c("<10%", "50-100%")))

decadal.medians <- annual.images %>%
  mutate(decade = floor(year / 10) * 10) %>%
  group_by(decade, cc_flag) %>%
  summarise(dec_median = median(med_count),
            xstart = min(year), xend = max(year), .groups = "drop")

launch <- tibble(year  = c(1999, 2013, 2016),
                 label = c("Landsat-7", "Landsat-8", "PlanetScope & Sentinel-2"))
y_top <- max(annual.images$q75, na.rm = TRUE)

p_a <- ggplot(annual.images, aes(year, med_count, colour = cc_flag, fill = cc_flag)) +
  geom_vline(xintercept = launch$year, linetype = "dashed",
             linewidth = 0.3, colour = "grey40") +
  annotate("text", x = launch$year - 0.6, y = y_top, label = launch$label,
           angle = 90, hjust = 1, vjust = 0, size = 7 / .pt,
           colour = "grey30", family = PLOT_FONT) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 0.6) +
  geom_segment(data = decadal.medians,
               aes(x = xstart, xend = xend, y = dec_median, yend = dec_median),
               inherit.aes = FALSE, linewidth = 0.8, alpha = 0.6,
               colour = ifelse(decadal.medians$cc_flag == "<10%", COL_LT10, COL_ALL)) +
  scale_colour_manual(values = c("<10%" = COL_LT10, "50-100%" = COL_ALL),
                      labels = c("<10%", "50\u2013100%"), name = "Cloud cover") +
  scale_fill_manual(values = c("<10%" = COL_LT10, "50-100%" = COL_ALL),
                    labels = c("<10%", "50\u2013100%"), name = "Cloud cover") +
  scale_y_log10() +
  scale_x_continuous(limits = c(1984, 2025), expand = expansion(mult = 0.01)) +
  labs(x = NULL, y = "Satellite images\nper lake and year") +
  theme_ed +
  theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        axis.text.x = element_blank())

# ---- b: reporting rate ------------------------------------------------------------
rate.year <- glof.dat %>%
  group_by(year) %>%
  summarise(rate = sum(nglofs) / n(), .groups = "drop")

p_b <- ggplot(rate.year, aes(year, rate)) +
  geom_vline(xintercept = launch$year, linetype = "dashed",
             linewidth = 0.3, colour = "grey40") +
  geom_line(linewidth = 0.5) +
  geom_point(size = 0.6) +
  scale_y_log10() +
  scale_x_continuous(limits = c(1984, 2025), expand = expansion(mult = 0.01)) +
  labs(x = "Year", y = paste0("Reported ", JOK, "s\nper lake and year")) +
  theme_ed

# ---- c: probability of reporting a jokulhlaup ------------------------------------
newdat <- tibble(log_n = seq(min(glof.dat$log_n), max(glof.dat$log_n),
                             length.out = 200))
pred <- brm.mod_rs %>%
  epred_draws(newdata = newdat, re_formula = NA) %>%
  group_by(log_n) %>%
  median_hdci(.epred, .width = 0.95)

fx  <- fixef(brm.mod_rs)
n50 <- 10^(-fx["Intercept", "Estimate"] / fx["log_n", "Estimate"]) - 1

glof.dat <- glof.dat %>%
  mutate(reported = factor(nglofs_bin, levels = c(0, 1),
                           labels = c("No", "Yes")))
x_lim <- range(glof.dat$log_n)
IMG_BRK <- c(0, 1, 3, 10, 30, 100, 300, 1000)

p_c <- ggplot() +
  geom_jitter(data = glof.dat, aes(log_n, nglofs_bin, colour = reported),
              height = 0.04, width = 0, alpha = 0.15, size = 0.4,
              show.legend = FALSE) +
  geom_ribbon(data = pred, aes(log_n, ymin = .lower, ymax = .upper),
              fill = "grey50", alpha = 0.3) +
  geom_line(data = pred, aes(log_n, .epred), linewidth = 0.6) +
  geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = log10(n50 + 1), linetype = "dashed", linewidth = 0.3) +
  annotate("text", x = log10(n50 + 1), y = 0.55,
           label = paste0("50% at ", round(n50), " images"),
           angle = 90, hjust = 0, vjust = -0.4, size = 7 / .pt,
           family = PLOT_FONT) +
  scale_colour_manual(values = c(No = COL_NO, Yes = COL_YES)) +
  # x is log10(n + 1); ticks labelled with the number of images n
  scale_x_continuous(limits = x_lim, breaks = log10(IMG_BRK + 1), labels = IMG_BRK) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Satellite images with <10% cloud cover\nper lake and year (log scale)",
       y = paste0("Probability of reporting\nat least one ", JOK)) +
  theme_ed

p_dens <- ggplot(glof.dat, aes(log_n, fill = reported, colour = reported)) +
  geom_density(alpha = 0.3, linewidth = 0.3) +
  scale_fill_manual(values = c(No = COL_NO, Yes = COL_YES),
                    name = paste0("Reported ", JOK)) +
  scale_colour_manual(values = c(No = COL_NO, Yes = COL_YES),
                      name = paste0("Reported ", JOK)) +
  scale_x_continuous(limits = x_lim) +
  labs(x = NULL, y = "Density") +
  theme_ed +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
        legend.direction = "horizontal")

# ---- Assemble ---------------------------------------------------------------------
left  <- (p_a + labs(tag = "a")) / (p_b + labs(tag = "b")) +
  plot_layout(heights = c(1, 1))
right <- (p_dens + labs(tag = "c")) / p_c +
  plot_layout(heights = c(1, 3))

fig <- (left | right) + plot_layout(widths = c(1.1, 1))

save_fig(fig, "ed_image_availability", width = 180, height = 120)

message("50% threshold (population level): ", round(n50, 1), " images per year")
