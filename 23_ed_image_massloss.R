## =============================================================================
## Extended Data Figure 7: lake-specific effects of
##   a  annual satellite image availability on the probability of reporting at
##      least one jokulhlaup in a year (hierarchical logistic regression of
##      13_ed_image_availability.R, results/brm_mod_rs.RDS), 1984-2025;
##   b  cumulative glacier mass loss since 2013 on the annual jokulhlaup count
##      (hierarchical Poisson regression, as in the former script
##      R_code/image_frequency_and_mass_loss.R), 2013-2024.
## Same data and models as the former Extended Data Fig. 9; only the figure is new.
## Inputs (old working folder BASE_DIR, as in 13):
##   filtered_data_SF.RDS, available_satellite images.RDS;
##   WGMS annual mass change (WGMS_DIR, *_mwe.csv)
## Models: results/brm_mod_rs.RDS (fitted by 13; run 13 first),
##         results/brm_mod_mb.RDS (fitted here once if missing).
## Output: figures/ed_image_massloss.pdf/.svg (180 x 90 mm),
##         results/ed7_lake_effects.csv (per-lake slopes) and the numbers for the
##         text printed at the end.
## =============================================================================
if (!exists("ED_TEST")) source("00_config.R")
library(patchwork)

MODEL_RS <- file.path(DIRS$results, "brm_mod_rs.RDS")
MODEL_MB <- file.path(DIRS$results, "brm_mod_mb.RDS")

# Region from the RGI region number in the lake ID (works for all lakes of the
# old data set, also those not in count_stats)
region_of_id <- function(id) {
  r <- str_match(id, "^RGI60-(\\d{2})")[, 2]
  continent_of(recode(r, "01" = "Alaska", "06" = "Iceland", "08" = "Scandinavia",
                      "11" = "Central Europe", "13" = "Asia, Central", "14" = "Asia, South West",
                      "17" = "Southern Andes", .default = "other"))
}

if (!exists("ED7_SUMMARIES")) {
  suppressPackageStartupMessages({ library(sf); library(brms); library(tidybayes) })
  # ---- Data (identical to 13 and to image_frequency_and_mass_loss.R) ----------
  data.filt.sf <- readRDS(file.path(BASE_DIR, "filtered_data_SF.RDS")) %>%
    st_drop_geometry() %>%
    filter(Lake != "n622", glacier_and_lake != "RGI60-17.15898: NA")
  images.bind <- readRDS(file.path(BASE_DIR, "available_satellite images.RDS"))
  glof.count <- data.filt.sf %>%
    mutate(year = floor(Image_date_before_dec)) %>%
    group_by(glacier_and_lake) %>% count(year, name = "nglofs")
  glof.dat <- images.bind %>%
    left_join(glof.count, by = c("glacier_and_lake", "year")) %>%
    mutate(nglofs = tidyr::replace_na(nglofs, 0L)) %>%
    filter(cc_flag == "<10%") %>%
    mutate(nglofs_bin = if_else(nglofs > 1, 1L, nglofs), log_n = log10(n + 1)) %>%
    filter(Continent != "High Mountain Asia" | (year >= 1990 & year <= 2024))

  # ---- a: image availability (model of 13) ------------------------------------
  if (!file.exists(MODEL_RS)) stop("Run 13_ed_image_availability.R first (it fits ", MODEL_RS, ")")
  mod_rs <- readRDS(MODEL_RS)
  sum_a <- mod_rs %>%
    spread_draws(b_log_n, r_glacier_and_lake[glacier_and_lake, term]) %>%
    filter(term == "log_n") %>% mutate(slope = b_log_n + r_glacier_and_lake) %>%
    group_by(glacier_and_lake) %>%
    summarise(median = median(slope), lower = quantile(slope, 0.025), upper = quantile(slope, 0.975),
              hdi_lower = ggdist::hdci(slope)[1, 1], hdi_upper = ggdist::hdci(slope)[1, 2], .groups = "drop")

  # ---- b: cumulative mass loss since 2013 -------------------------------------
  mwe_files <- list.files(WGMS_DIR, pattern = "_mwe\\.csv$", full.names = TRUE)
  rgi_ids <- unique(data.filt.sf$RGI_Glacier_Id)
  mwe.all <- lapply(mwe_files, function(f) read_csv(f, show_col_types = FALSE) %>%
                      pivot_longer(-outline_id, names_to = "year", values_to = "mean") %>%
                      rename(RGI_Glacier_Id = outline_id) %>% filter(RGI_Glacier_Id %in% rgi_ids)) %>%
    bind_rows() %>% mutate(year = as.integer(year))
  freq.mb <- glof.dat %>%
    mutate(RGI_Glacier_Id = str_sub(glacier_and_lake, 1, 14)) %>%
    left_join(mwe.all, by = c("RGI_Glacier_Id", "year"), relationship = "many-to-many") %>%
    group_by(glacier_and_lake) %>% arrange(year) %>%
    filter(year >= 2013) %>%
    mutate(csum_mb = -cumsum(mean)) %>%                       # cumulative mass LOSS (m w.e.)
    select(year, glacier_and_lake, csum_mb, nglofs) %>%
    filter(n_distinct(nglofs) > 1) %>% ungroup() %>%
    filter(is.finite(csum_mb))
  mb_sd <- sd(freq.mb$csum_mb)
  freq.mb <- mutate(freq.mb, mb_std = (csum_mb - mean(csum_mb)) / mb_sd)
  if (file.exists(MODEL_MB)) {
    mod_mb <- readRDS(MODEL_MB)
  } else {
    mod_mb <- brm(nglofs ~ mb_std + (mb_std | glacier_and_lake), data = freq.mb, family = poisson(),
                  prior = c(prior(normal(0, 0.8), class = "Intercept"), prior(normal(0, 0.3), class = "b")),
                  chains = 4, cores = 4, iter = 10000, warmup = 2000, seed = 2026,
                  control = list(adapt_delta = 0.95))
    saveRDS(mod_mb, MODEL_MB)
  }
  sum_b <- mod_mb %>%
    spread_draws(b_mb_std, r_glacier_and_lake[glacier_and_lake, term]) %>%
    filter(term == "mb_std") %>%
    mutate(slope = (b_mb_std + r_glacier_and_lake) / mb_sd) %>%     # per m w.e.
    group_by(glacier_and_lake) %>%
    summarise(median = median(slope), lower = quantile(slope, 0.025), upper = quantile(slope, 0.975),
              hdi_lower = ggdist::hdci(slope)[1, 1], hdi_upper = ggdist::hdci(slope)[1, 2], .groups = "drop")
  pop_b <- fixef(mod_mb)["mb_std", ] / mb_sd
  ED7_SUMMARIES <- list(a = sum_a, b = sum_b, pop_a = fixef(mod_rs)["log_n", ], pop_b = pop_b,
                        n_years_b = range(freq.mb$year))
}

# region from the RGI number at the start of the ID (brms may change spaces in the names)
prep <- function(s) s %>%
  mutate(region = region_of_id(glacier_and_lake)) %>%
  arrange(median) %>% mutate(rank = row_number(),
                             cred = case_when(lower > 0 ~ "positive", upper < 0 ~ "negative", TRUE ~ "none"))
A <- prep(ED7_SUMMARIES$a); B <- prep(ED7_SUMMARIES$b)
write_csv(bind_rows(mutate(A, panel = "a_images"), mutate(B, panel = "b_mass_loss")),
          file.path(DIRS$results, "ed7_lake_effects.csv"))

caterpillar <- function(d, pop, ylab, txt) {
  ggplot(d, aes(rank, median)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = pop[["Q2.5"]], ymax = pop[["Q97.5"]],
             fill = "grey85", alpha = 0.6) +
    geom_hline(yintercept = pop[["Estimate"]], colour = "grey30", linewidth = 0.3) +
    geom_linerange(aes(ymin = lower, ymax = upper, colour = region), linewidth = 0.3, alpha = 0.6,
                   show.legend = FALSE) +
    geom_point(aes(fill = region), shape = 21, colour = "grey30", stroke = 0.2, size = 1.1) +
    annotate("text", x = 1, y = Inf, label = txt, hjust = 0, vjust = 1.3, lineheight = 0.95,
             family = FIG_FONT, size = FIG_PT / .pt) +
    scale_fill_continent() + scale_colour_continent() +
    scale_x_continuous(expand = expansion(add = 1)) +
    scale_y_continuous(labels = function(x) sub("^-", "\u2212", format(x, trim = TRUE))) +
    labs(x = "Lakes, ranked by the posterior median", y = ylab) +
    theme_paper() + guide_continent()
}
n_pos_a <- sum(A$cred == "positive"); n_pos_b <- sum(B$cred == "positive"); n_neg_b <- sum(B$cred == "negative")
pa <- caterpillar(A, ED7_SUMMARIES$pop_a,
                  "Change in log-odds of a reported j\u00f6kulhlaup<br>per tenfold increase in images",
                  sprintf("%d lakes, 1984\u20132025\ncredibly positive: %d (%.0f%%)", nrow(A), n_pos_a, 100 * n_pos_a / nrow(A))) +
  md_axes()
pb <- caterpillar(B, ED7_SUMMARIES$pop_b,
                  "Change in log j\u00f6kulhlaup rate per m w.e.<br>of cumulative mass loss",
                  sprintf("%d lakes, %d\u2013%d\ncredibly positive: %d, negative: %d", nrow(B),
                          ED7_SUMMARIES$n_years_b[1], ED7_SUMMARIES$n_years_b[2], n_pos_b, n_neg_b)) +
  md_axes()
tag <- function(p, l) p + labs(tag = l) + theme(plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"))
p <- tag(pa, "a") + tag(pb, "b") + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(p, "ed_image_massloss", width = 180, height = 90)

# numbers for the text
pc <- function(x) sprintf("%.0f%%", 100 * mean(x))
message("a: ", nrow(A), " lakes; credibly positive (95% equal-tailed): ", n_pos_a, " (", pc(A$lower > 0),
        "); with 95% HDI: ", pc(A$hdi_lower > 0))
message("b: ", nrow(B), " lakes; credibly positive: ", n_pos_b, ", negative: ", n_neg_b,
        "; population slope per m w.e.: ", paste(round(ED7_SUMMARIES$pop_b[c("Estimate", "Q2.5", "Q97.5")], 3), collapse = " "))
