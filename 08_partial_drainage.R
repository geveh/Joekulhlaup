################################################################################
## 08_partial_drainage.R
## How much lake area remains after a jokulhlaup? Uses the analysed events from
## 01_prepare_data.R (lake areas before and after drainage in UTM; an empty
## post-drainage polygon = completely drained, area 0).
##  a) distribution of the remaining area fraction A_after / A_before
##  b) share of complete and partial drainages per region
##  c) remaining fraction through time, coloured by the pixel size of the image
##     after drainage (are small residual ponds missed in coarse early imagery?)
## Outputs: figures/partial_drainage.pdf, results/partial_drainage_summary.csv,
##          results/partial_drainage_suspicious.csv (lake larger after than before)
################################################################################

if (!exists("SF_TEST")) source("00_config.R")
library(patchwork)

COMPLETE_FRAC <- 0.05   # remaining fraction <= 5% counts as (nearly) complete drainage

ev <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS")) %>%
  mutate(remaining = Lake_area_after / Lake_area_before,
         year = floor(Image_date_before_dec),
         drainage = case_when(
           Lake_area_after == 0       ~ "complete (no water left)",
           remaining <= COMPLETE_FRAC ~ paste0("nearly complete (<= ", 100 * COMPLETE_FRAC, "% left)"),
           remaining <= 1             ~ "partial",
           TRUE                       ~ "lake larger after drainage (check)"),
         drainage = factor(drainage, levels = c("complete (no water left)",
                                                paste0("nearly complete (<= ", 100 * COMPLETE_FRAC, "% left)"),
                                                "partial", "lake larger after drainage (check)")),
         sensor_after = if ("pixel_after" %in% names(.))
           factor(paste0(pixel_after, " m"), levels = paste0(sort(unique(pixel_after)), " m")) else factor("unknown"))

# ---- Numbers --------------------------------------------------------------------

summary_tab <- bind_rows(
  ev %>% count(drainage) %>% mutate(group = "all"),
  ev %>% count(Major_RGI_Region, drainage) %>% rename(group = Major_RGI_Region)) %>%
  group_by(group) %>% mutate(share = round(100 * n / sum(n), 1)) %>% ungroup() %>%
  select(group, drainage, n, share)
write_csv(summary_tab, file.path(DIRS$results, "partial_drainage_summary.csv"))
print(summary_tab %>% filter(group == "all"))
message("Median remaining fraction of partial drainages: ",
        round(median(ev$remaining[ev$drainage == "partial"], na.rm = TRUE), 2))

suspicious <- ev %>% filter(remaining > 1) %>%
  select(any_of(c("glacier_and_lake", "Image_date_before", "Image_date_after",
                  "Lake_area_before", "Lake_area_after", "remaining")))
write_csv(suspicious, file.path(DIRS$results, "partial_drainage_suspicious.csv"))
if (nrow(suspicious)) message(nrow(suspicious), " events with a larger lake after than before drainage, ",
                              "see results/partial_drainage_suspicious.csv")

# ---- Figure (Supplementary Fig. 7) -------------------------------------------------
# Plain category names for the figure (the numbers above keep the old labels);
# regions as in all ED/SI figures; <= as a proper sign
lv_fig <- c("Complete (no water left)", "Nearly complete (\u2264 5% left)", "Partial",
            "Lake larger after drainage")
ev <- ev %>% mutate(drainage_fig = factor(lv_fig[as.integer(drainage)], levels = lv_fig),
                    region = continent_of(Major_RGI_Region))
n_reg <- ev %>% count(region)
ev <- ev %>% mutate(region_lab = factor(paste0(region, " (n = ", n_reg$n[match(region, n_reg$region)], ")"),
                                        levels = paste0(n_reg$region, " (n = ", n_reg$n, ")")))

cols <- setNames(c("#08306b", "#4292c6", "#c6dbef", "#d94801"), lv_fig)
pix_cols <- c("3 m" = "#CC79A7", "6.5 m" = "#009E73", "10 m" = "#0072B2", "30 m" = "#E69F00")

pa <- ggplot(ev %>% filter(remaining <= 1), aes(remaining)) +
  geom_histogram(binwidth = 0.025, boundary = 0, fill = "grey55", colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = COMPLETE_FRAC, linetype = "dashed", colour = "grey30") +
  scale_x_continuous(labels = scales::label_percent()) +
  labs(x = "Remaining lake area (after / before drainage)", y = "Number of j\u00f6kulhlaups") +
  theme_paper()

pb <- ggplot(ev, aes(y = fct_rev(region_lab), fill = drainage_fig)) +
  geom_bar(position = "fill", width = 0.7) +
  scale_x_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = cols, drop = FALSE, name = NULL) +
  labs(x = "Share of j\u00f6kulhlaups", y = NULL) +
  theme_paper() +
  theme(legend.position = "bottom", legend.key.size = grid::unit(3, "mm")) +
  guides(fill = guide_legend(ncol = 2))

pc <- ggplot(ev %>% filter(remaining <= 1), aes(Image_date_before_dec, remaining, colour = sensor_after)) +
  geom_point(size = 0.9, alpha = 0.6, stroke = 0) +
  scale_y_continuous(labels = scales::label_percent()) +
  scale_colour_manual(values = pix_cols, name = "Pixel size of\npost-drainage image",
                      guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = "Year", y = "Remaining lake area") +
  theme_paper(legend = "right")

save_fig((pa + pb) / pc + plot_annotation(tag_levels = "a"), "partial_drainage", width = 180, height = 150)
