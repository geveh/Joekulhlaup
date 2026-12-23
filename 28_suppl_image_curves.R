## =============================================================================
## Supplementary Figure 4: probability of reporting at least one jokulhlaup per
## year versus satellite image availability, for every lake (hierarchical
## logistic regression of 13_ed_image_availability.R, results/brm_mod_rs.RDS).
## One panel per lake (6 x 8 panels per A4 page), ordered by region and RGI ID:
##   points  observed years (0 = no reported jokulhlaup, 1 = at least one),
##           slightly jittered vertically
##   line    lake-level posterior median, band 95% credible interval, from 0 images
##           to the largest image count of all lakes, coloured by region
##   grey    population-level curve (as in Extended Data Fig. 8c), dashed
##   strip   lake name and the lake-specific slope (posterior median [95% CI],
##           change in log-odds per tenfold increase in images; from 23)
## Needs results/brm_mod_rs.RDS (13) and results/ed7_lake_effects.csv (23).
## Output: figures/supplementary_figure_4.pdf. Test: SF_N <- 12 (first lakes only).
## =============================================================================
if (!exists("SF_TEST")) source("00_config.R")
suppressPackageStartupMessages({ library(patchwork) })

N_DRAWS <- 1000
NCOL <- 6; NROW <- 8
IMG_BRK <- c(0, 1, 10, 100, 1000)
JOK <- "j\u00f6kulhlaup"
MODEL_RS <- file.path(DIRS$results, "brm_mod_rs.RDS")
EFF_FILE <- file.path(DIRS$results, "ed7_lake_effects.csv")

if (!exists("SF_TEST")) {
  suppressPackageStartupMessages(library(brms))
  if (!file.exists(MODEL_RS)) stop("Run 13_ed_image_availability.R first")
  mod <- readRDS(MODEL_RS)
  dat <- mod$data
  epred_lake <- function(nd) posterior_epred(mod, newdata = nd, re_formula = NULL, ndraws = N_DRAWS)
  epred_pop  <- function(nd) posterior_epred(mod, newdata = nd, re_formula = NA, ndraws = N_DRAWS)
}
if (!file.exists(EFF_FILE)) stop("Run 23_ed_image_massloss.R first (writes ", EFF_FILE, ")")
eff <- read_csv(EFF_FILE, show_col_types = FALSE) %>% filter(panel == "a_images")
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
mns <- function(v) sub("^-", "\u2212", sprintf("%.1f", round(v, 1) + 0))
lake_name <- function(g) {
  nm <- str_trim(str_replace(g, "^[^:]*:\\s*", ""))
  id <- str_extract(g, "^RGI60-[0-9.]+")
  ifelse(is.na(nm) | nm %in% c("", "NA", "Unknown"), id, nm)
}

lakes <- tibble(glacier_and_lake = unique(as.character(dat$glacier_and_lake))) %>%
  mutate(region = region_of_id(glacier_and_lake)) %>%
  mutate(key = name_key(glacier_and_lake)) %>%
  left_join(eff %>% select(key, median, lower, upper), by = "key") %>%
  arrange(region, glacier_and_lake) %>%
  mutate(lab = paste0(lake_name(glacier_and_lake), "\n\u03b2 = ", mns(median), " [", mns(lower), ", ", mns(upper), "]"),
         lab = make.unique(lab, sep = " "),
         lab = factor(lab, levels = lab))
if (any(is.na(lakes$median))) warning(sum(is.na(lakes$median)), " lakes without slope from ", EFF_FILE)
if (exists("SF_N")) lakes <- head(lakes, SF_N)   # test: first SF_N lakes only

# lake-level curves over the full x axis, from 0 images to the largest image count
# of all lakes (same range for all lakes and for the population curve)
x_rng <- range(dat$log_n)
nd <- tidyr::expand_grid(glacier_and_lake = lakes$glacier_and_lake,
                         log_n = seq(x_rng[1], x_rng[2], length.out = 60))
ep <- epred_lake(nd)
cur <- nd %>% mutate(med = apply(ep, 2, median), q_lo = apply(ep, 2, quantile, 0.025),
                     q_hi = apply(ep, 2, quantile, 0.975)) %>%
  left_join(select(lakes, glacier_and_lake, region, lab), by = "glacier_and_lake")
nd_pop <- tibble(log_n = seq(x_rng[1], x_rng[2], length.out = 60))
pop <- nd_pop %>% mutate(med = apply(epred_pop(nd_pop), 2, median))
obs <- dat %>% filter(glacier_and_lake %in% lakes$glacier_and_lake) %>%
  left_join(select(lakes, glacier_and_lake, lab), by = "glacier_and_lake") %>%
  mutate(y = nglofs_bin + if_else(nglofs_bin == 1, -1, 1) * runif(n(), 0, 0.06))
set.seed(1)

page_plot <- function(labs_page) {
  cp <- filter(cur, lab %in% labs_page); op <- filter(obs, lab %in% labs_page)
  pp <- tidyr::expand_grid(pop, lab = factor(labs_page, levels = levels(lakes$lab)))
  ggplot() +
    geom_line(data = pp, aes(log_n, med), colour = "grey50", linetype = "dashed", linewidth = 0.3) +
    geom_point(data = op, aes(log_n, y), size = 0.35, alpha = 0.5, shape = 16) +
    geom_ribbon(data = cp, aes(log_n, ymin = q_lo, ymax = q_hi, fill = region), alpha = 0.3) +
    geom_line(data = cp, aes(log_n, med, colour = region), linewidth = 0.5) +
    facet_wrap(~ lab, ncol = NCOL, drop = TRUE) +
    scale_x_continuous(limits = x_rng, breaks = log10(IMG_BRK + 1), labels = IMG_BRK) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_colour_continent() + scale_fill_continent() +
    labs(x = "Satellite images with <10% cloud cover per year (log scale)",
         y = paste0("Probability of at least one reported ", JOK, " per year")) +
    theme_paper() +
    theme(strip.background = element_blank(), strip.text = element_text(size = FIG_PT, hjust = 0, lineheight = 0.95),
          panel.spacing.x = grid::unit(2, "mm"), panel.spacing.y = grid::unit(1.5, "mm"),
          legend.position = "bottom") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1)), fill = "none")
}

pages <- split(levels(droplevels(lakes$lab)), ceiling(seq_along(levels(droplevels(lakes$lab))) / (NCOL * NROW)))
out <- file.path(DIRS$figures, "supplementary_figure_4.pdf")
cairo_pdf(out, width = 210 / 25.4, height = 297 / 25.4, onefile = TRUE, family = FIG_FONT)
for (pg in pages) {
  nr <- ceiling(length(pg) / NCOL)
  p <- page_plot(pg)
  # same panel size on every page: fill the rest of a short page with empty space
  print(if (nr < NROW) p / plot_spacer() + plot_layout(heights = c(nr + 0.8, NROW - nr)) else p)
}
invisible(dev.off())
message("Written: ", out, " (", nrow(lakes), " lakes, ", length(pages), " pages)")
