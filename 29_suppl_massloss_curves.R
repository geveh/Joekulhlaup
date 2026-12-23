## =============================================================================
## Supplementary Figure 5: annual number of reported jokulhlaups versus cumulative
## glacier mass loss since 2013, for every lake (hierarchical Poisson regression of
## 23_ed_image_massloss.R, results/brm_mod_mb.RDS; same data as Extended Data Fig. 7b).
## One panel per lake (5 x 8 panels per A4 page), ordered by region and RGI ID:
##   points  observed years, coloured by year
##   line    lake-level expected number of jokulhlaups per year (posterior median),
##           band 95% credible interval, over the lake's observed range of mass loss
##   strip   lake name and the lake-specific slope (posterior median [95% CI],
##           change in log jokulhlaup rate per m w.e.; from 23)
## The data preparation is copied from 23 (needed to convert the standardised
## predictor back to m w.e.). Inputs as in 23 (BASE_DIR, WGMS_DIR).
## Needs results/brm_mod_mb.RDS and results/ed7_lake_effects.csv (23).
## Output: figures/supplementary_figure_5.pdf. Test: SF_N <- 12 (first lakes only).
## =============================================================================
if (!exists("SF_TEST")) source("00_config.R")
suppressPackageStartupMessages({ library(patchwork) })

N_DRAWS <- 1000
NCOL <- 5; NROW <- 8
JOK <- "j\u00f6kulhlaup"
MODEL_MB <- file.path(DIRS$results, "brm_mod_mb.RDS")
EFF_FILE <- file.path(DIRS$results, "ed7_lake_effects.csv")

if (!exists("SF_TEST")) {
  suppressPackageStartupMessages({ library(sf); library(brms) })
  if (!file.exists(MODEL_MB)) stop("Run 23_ed_image_massloss.R first")
  # ---- data, identical to 23 ----------------------------------------------------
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
  mod <- readRDS(MODEL_MB)
  epred_lake <- function(nd) posterior_epred(mod, newdata = nd, re_formula = NULL, ndraws = N_DRAWS)
}
mb_mean <- mean(freq.mb$csum_mb); mb_sd <- sd(freq.mb$csum_mb)
if (!file.exists(EFF_FILE)) stop("Run 23_ed_image_massloss.R first (writes ", EFF_FILE, ")")
eff <- read_csv(EFF_FILE, show_col_types = FALSE) %>% filter(panel == "b_mass_loss")
# brms writes lake names with spaces etc. changed (e.g. "." for " "), so match on
# letters and digits only
name_key <- function(x) gsub("[^[:alnum:]]", "", x)
eff <- eff %>% mutate(key = name_key(glacier_and_lake)) %>% select(-glacier_and_lake)

region_of_id <- function(id) {
  r <- str_match(id, "^RGI60-(\\d{2})")[, 2]
  continent_of(recode(r, "01" = "Alaska", "06" = "Iceland", "08" = "Scandinavia",
                      "11" = "Central Europe", "13" = "Asia, Central", "14" = "Asia, South West",
                      "17" = "Southern Andes", .default = "other"))
}
mns <- function(v) sub("^-", "\u2212", sprintf("%.3f", round(v, 3) + 0))
lake_name <- function(g) {
  nm <- str_trim(str_replace(g, "^[^:]*:\\s*", ""))
  id <- str_extract(g, "^RGI60-[0-9.]+")
  ifelse(is.na(nm) | nm %in% c("", "NA", "Unknown"), id, nm)
}

lakes <- tibble(glacier_and_lake = unique(as.character(freq.mb$glacier_and_lake))) %>%
  mutate(region = region_of_id(glacier_and_lake)) %>%
  mutate(key = name_key(glacier_and_lake)) %>%
  left_join(eff %>% select(key, median, lower, upper), by = "key") %>%
  arrange(region, glacier_and_lake) %>%
  mutate(lab = paste0(lake_name(glacier_and_lake), "\n\u03b2 = ", mns(median), " [", mns(lower), ", ", mns(upper), "]"),
         lab = make.unique(lab, sep = " "),
         lab = factor(lab, levels = lab))
if (any(is.na(lakes$median))) warning(sum(is.na(lakes$median)), " lakes without slope from ", EFF_FILE)
if (exists("SF_N")) lakes <- head(lakes, SF_N)   # test: first SF_N lakes only

nd <- freq.mb %>% filter(glacier_and_lake %in% lakes$glacier_and_lake) %>%
  group_by(glacier_and_lake) %>%
  summarise(lo = min(csum_mb), hi = max(csum_mb), .groups = "drop") %>%
  rowwise() %>% reframe(glacier_and_lake, csum_mb = seq(lo, hi, length.out = 40)) %>%
  mutate(mb_std = (csum_mb - mb_mean) / mb_sd)
ep <- epred_lake(nd)
cur <- nd %>% mutate(med = apply(ep, 2, median), q_lo = apply(ep, 2, quantile, 0.025),
                     q_hi = apply(ep, 2, quantile, 0.975)) %>%
  left_join(select(lakes, glacier_and_lake, region, lab), by = "glacier_and_lake")
obs <- freq.mb %>% filter(glacier_and_lake %in% lakes$glacier_and_lake) %>%
  left_join(select(lakes, glacier_and_lake, lab), by = "glacier_and_lake")
yr_rng <- range(freq.mb$year)

page_plot <- function(labs_page) {
  cp <- filter(cur, lab %in% labs_page); op <- filter(obs, lab %in% labs_page)
  ggplot() +
    geom_ribbon(data = cp, aes(csum_mb, ymin = q_lo, ymax = q_hi), fill = "grey80") +
    geom_line(data = cp, aes(csum_mb, med), colour = "black", linewidth = 0.5) +
    geom_point(data = op, aes(csum_mb, nglofs, fill = year), shape = 21, colour = "grey30",
               stroke = 0.15, size = 1.1) +
    facet_wrap(~ lab, ncol = NCOL, scales = "free", drop = TRUE) +
    scale_fill_viridis_c(name = "Year", limits = yr_rng, breaks = seq(2014, 2024, 2),
                         guide = guide_colourbar(barwidth = grid::unit(50, "mm"), barheight = grid::unit(2.5, "mm"))) +
    scale_y_continuous(breaks = function(l) unique(floor(pretty(l, 3))), limits = c(0, NA),
                       expand = expansion(mult = c(0.02, 0.08))) +
    scale_x_continuous(breaks = scales::breaks_extended(3)) +
    labs(x = "Cumulative glacier mass loss since 2013 [m w.e.]",
         y = paste0("Reported ", JOK, "s per year")) +
    theme_paper() +
    theme(strip.background = element_blank(), strip.text = element_text(size = FIG_PT, hjust = 0, lineheight = 0.95),
          panel.spacing.x = grid::unit(2, "mm"), panel.spacing.y = grid::unit(1.5, "mm"),
          legend.position = "bottom")
}

pages <- split(levels(droplevels(lakes$lab)), ceiling(seq_along(levels(droplevels(lakes$lab))) / (NCOL * NROW)))
out <- file.path(DIRS$figures, "supplementary_figure_5.pdf")
cairo_pdf(out, width = 210 / 25.4, height = 297 / 25.4, onefile = TRUE, family = FIG_FONT)
for (pg in pages) {
  nr <- ceiling(length(pg) / NCOL)
  p <- page_plot(pg)
  print(if (nr < NROW) p / plot_spacer() + plot_layout(heights = c(nr + 0.8, NROW - nr)) else p)
}
invisible(dev.off())
message("Written: ", out, " (", nrow(lakes), " lakes, ", length(pages), " pages)")
