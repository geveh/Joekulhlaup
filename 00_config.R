################################################################################
## 00_config.R -- settings shared by all revision scripts
## Source this file at the top of every script (also inside parallel workers).
################################################################################

suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(sf)
  library(units)
  library(brms)
  library(posterior)
  library(loo)
  library(foreach)
  library(doParallel)
})

# ---- Paths (adjust to your machine) ------------------------------------------

# Set the working directory to the folder with these scripts before sourcing.
SCRIPT_DIR <- getwd()                                  # folder with these scripts
BASE_DIR   <- file.path(SCRIPT_DIR, "data_input")      # input data (Zenodo, see README)
REV_DIR    <- file.path(SCRIPT_DIR, "output")          # all outputs go here

GLOF_SHEET_ID <- "1PCfrYGLF_mjfpYT7qvIFSro0V5816ACV_ProfFSH_cY"
GLOF_FILE     <- file.path(BASE_DIR, "glofdatabase_2026_02_23.ods")
DOWNLOAD_DB   <- FALSE   # TRUE = download a fresh copy of the Google sheet
                         # (keep FALSE to reproduce the frozen database version)
POLY_ROOT     <- file.path(BASE_DIR, "GLOF_data")   # folders RGI60_01 ... RGI60_19 with *BEF.gpkg / *AFT.gpkg

DIRS <- list(
  data       = file.path(REV_DIR, "data"),
  fits_area  = file.path(REV_DIR, "fits_area"),
  fits_count = file.path(REV_DIR, "fits_count"),
  fits_prior = file.path(REV_DIR, "fits_prior"),
  results    = file.path(REV_DIR, "results"),
  figures    = file.path(REV_DIR, "figures"),
  front      = file.path(REV_DIR, "results", "ice_front"),       # 07a-07e
  front_pts  = file.path(REV_DIR, "data", "dam_front_points"),   # 07a: points for ITS_LIVE sampling
  profiles   = file.path(REV_DIR, "figures", "lake_profiles"),   # 07a: one figure per lake
  intersect  = file.path(REV_DIR, "lake_intersections")          # 07d/07e: classified by hand
)
invisible(lapply(DIRS, dir.create, recursive = TRUE, showWarnings = FALSE))

# Ice-dam front and migration (07a-07e)
TRANSECT_FILE <- file.path(POLY_ROOT, "Centerlines", "Transects_smooth.gpkg")  # centreline X -> X' per lake
VELOCITY_DIR  <- file.path(BASE_DIR, "dam_fronts_positions")   # QGIS exports <region>_repro_v.gpkg (ITS_LIVE)
WGMS_DIR      <- file.path(BASE_DIR, "wgms-amce-2026-02-10", "glacier")  # *_mwe.csv, *_mwe_sigma.csv

# ---- Sampling ----------------------------------------------------------------

MCMC <- list(iter = 10000, warmup = 2000, chains = 4, cores = 1, seed = 2026)
CTRL_AREA  <- list(adapt_delta = 0.98, max_treedepth = 12)
CTRL_COUNT <- list(adapt_delta = 0.95, max_treedepth = 12)
N_WORKERS  <- 42
N_WORKERS_SELECT <- 16   # 04_select_hazard.R loads 12 fits per lake: ~2-3 GB RAM per worker

# Displacement of ice front and inlet (07a): robust linear trend per segment
MCMC_DISP <- list(iter = 5000, warmup = 1000, chains = 4, seed = 2026)
DOWNSTREAM_OFFSETS <- c(180, 300, 420, 540)   # m beyond the ice-dam front: velocity sampling points
FRONT_EXCLUDE <- c("RGI60-17.05460: Lago T\u00e9mpanos Dos",   # excluded in the submitted analysis
                   "RGI60-14.07098: Kyagar Lake")
PROFILE_BASEMAP <- TRUE   # satellite basemap in the per-lake profile figures (needs internet)
VEL_MAX <- 1000           # m/yr; higher ITS_LIVE values at the front are treated as outliers

# ---- Sample definition -------------------------------------------------------

MIN_EVENTS <- 8

# Lakes for which not all jokulhlaups were mapped (from joekulhlaup_cycle.R).
# Mapping of these lakes was stopped for lack of time although they had many
# reported jokulhlaups.
LAKES_INCOMPLETE <- c("PM32", "n77",  "n407", "n642", "n643",
                      "n500", "n503", "n513", "n582", "n583",
                      "PM26", "PM27", "n327", "PM18", "PM10",
                      "PM40",
                      "PM11", "PM12", "PM13", "PM15", "n112",
                      "n110", "n178", "PM22", "PM23", "PM19",
                      "PM7",  "PM8",  "PM9",  "n493", "n567",
                      "n570", "n571", "PM25", "n634", "n635",
                      "Derfy Lake")

# Lakes excluded manually, with reasons:
#   Lago Argentino: fjord closure, not an ice-dammed lake in the classical sense
#   n622: drains slowly over months, not a sudden outburst; intermediate stages
#         were mapped as separate events, which would look like many
#         consecutive jokulhlaups
LAKES_EXCLUDE_MANUAL <- c("n622", "Lago Argentino")

HMA_PREFIX    <- c("RGI60-13", "RGI60-14", "RGI60-15")
STUDY_PERIOD  <- c(1984, 2025)  # only jokulhlaups in this period are analysed (in- and excluded lakes)
YEARS_DEFAULT <- STUDY_PERIOD[1]:STUDY_PERIOD[2]
YEARS_HMA     <- 1990:2024   # record of Zhang et al. (2024)
# Original analysis: 1990-2024 for ALL lakes in RGI regions 13-15, which drops
# events before 1990 and in 2025 for lakes mapped by ourselves (e.g. Merzbacher).
# TRUE = use 1990-2024 only for lakes with areas from Zhang et al. (external_area).
HMA_YEARS_ONLY_EXTERNAL <- TRUE

# ---- Area uncertainty (Hanshaw & Bookhagen 2014) ------------------------------

USE_AREA_ERROR <- TRUE      # TRUE = measurement error enters the area models via se()
HB_FACTOR      <- 0.6872    # Hanshaw & Bookhagen (2014, The Cryosphere 8, 359), Eq. 1:
                            # error(1 sigma) = (P / G) * 0.6872 * G^2 / 2
PIXEL_SIZE     <- c(planet = 3, rapideye = 6.5, sentinel = 10, landsat = 30)
DEFAULT_PIXEL  <- 30        # used if the sensor is unknown (conservative)

# ---- Models and selection -----------------------------------------------------

AREA_MODELS  <- c("linear", "quadratic", "pw_linear", "pw_lin_quad",
                  "pw_quad_lin", "pw_quadratic")      # = preference order
COUNT_MODELS <- c("zip_const", "zip_trend")           # = preference order
COUNT_VARIANTS <- c("full", "from_first")  # zeros from 1984 (or 1990) vs from first event
# Main analysis: count only years from the first mapped
# jokulhlaup onwards, i.e. the same start as the lake-area models. Years before the
# first mapped jokulhlaup cannot be told apart from years with missed events
# "full" is kept as a sensitivity scenario (zip_full).
MAIN_COUNT_VARIANT <- "from_first"
RHAT_MAX <- 1.05

# Model selection rule (area and count models): models whose elpd difference to
# the best model is below 4 are considered indistinguishable, and the first of them
# in the preference order (= simplest) is selected (Sivula et al. 2022 / loo
# cross-validation FAQ: differences < 4 are small; the SE of the difference is
# unreliable for n < 100 observations, as in all our lakes).
SELECTION_RULE <- "elpd4"

# Shape of the lake-area trajectory (peak / trough / growing / declining / stable),
# averaged over all six area models with LOO weights (see shape_probs() in helpers.R)
SHAPE_NDRAWS     <- 4000   # posterior draws per lake used for the shape probabilities
SHAPE_GRID       <- 101    # time steps between first and last observation
SHAPE_TOL_FACTOR <- 1      # minimum amplitude = factor x median mapping error of the lake
SHAPE_PRIOR_MONOTONIC <- 0.5   # prior weight of the linear (monotonic) model class;
                               # the remaining weight is shared equally by the 5 others

# ---- Sensitivity analyses -----------------------------------------------------

PRIOR_SCALES <- c(0.5, 2)        # multiply the scale of the regression priors
LATE_START_YEAR <- 1995          # subset: drop lakes whose record starts after this year
DEP_START_YEAR  <- 2016          # dependence test only with densely observed events

SCENARIOS <- tribble(
  ~scenario,        ~p,    ~window,     ~count_variant, ~prior_scale, ~rule,
  "base",           0.90,  "observed",  "from_first",   1,            SELECTION_RULE,
  "p75",            0.75,  "observed",  "from_first",   1,            SELECTION_RULE,
  "p95",            0.95,  "observed",  "from_first",   1,            SELECTION_RULE,
  "extrapolated",   0.90,  "full",      "from_first",   1,            SELECTION_RULE,  # hazard extrapolated to 1984-2025
  "zip_full",       0.90,  "observed",  "full",         1,            SELECTION_RULE,  # zeros from 1984 (submitted version)
  "prior_x0.5",     0.90,  "observed",  "from_first",   0.5,          SELECTION_RULE,
  "prior_x2",       0.90,  "observed",  "from_first",   2,            SELECTION_RULE
) %>% distinct(scenario, .keep_all = TRUE)

# ---- Small helpers -----------------------------------------------------------

# Regions, colours and point style shared by ALL Extended Data / Supplementary
# figures: the seven RGI regions of the sample, named as in Figs. 4 and 5, one
# fixed colour each (Okabe-Ito, colour-blind safe). The function names keep the
# old word "continent" so that the scripts calling them need no change.
# Lakes outside these seven regions (only in the database-wide comparisons, e.g.
# 06) are grouped as "Other regions" (grey). Legends show only the regions present.
CONTINENT_LEVELS <- c("Alaska", "Southern Andes", "Iceland", "Scandinavia", "Central Europe",
                      "Central Asia", "South West Asia", "Other regions")
CONTINENT_COLS   <- setNames(c("#0072B2", "#E69F00", "#009E73", "#F0E442", "#CC79A7", "#D55E00", "#56B4E9",
                               "grey60"), CONTINENT_LEVELS)
continent_of <- function(region) factor(case_when(
  region == "Asia, Central"    ~ "Central Asia",
  region == "Asia, South West" ~ "South West Asia",
  region %in% CONTINENT_LEVELS ~ as.character(region),
  TRUE                         ~ "Other regions"), levels = CONTINENT_LEVELS)
scale_fill_continent   <- function(...) scale_fill_manual(values = CONTINENT_COLS, name = NULL, drop = TRUE, ...)
scale_colour_continent <- function(...) scale_colour_manual(values = CONTINENT_COLS, name = NULL, drop = TRUE, ...)
# Standard data point: filled circle, thin grey outline
geom_point_continent <- function(...) geom_point(aes(fill = Continent), shape = 21, colour = "grey40",
                                                 stroke = 0.2, size = 1, alpha = 0.85, ...)
guide_continent <- function() guides(fill = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 2, alpha = 1)))

# Trend in lake area (07a-07e; same classes as Fig. 2)
TREND_LEVELS <- c("decrease", "unchanged", "increase")
TREND_COLS   <- c(decrease = "darkred", unchanged = "grey70", increase = "navy")
TREND_LABS   <- c(decrease = "Decreasing", unchanged = "No trend", increase = "Increasing")
scale_fill_trend   <- function(...) scale_fill_manual(values = TREND_COLS, labels = TREND_LABS, limits = TREND_LEVELS,
                                                      name = "Trend in lake area", ...)
scale_colour_trend <- function(...) scale_colour_manual(values = TREND_COLS, labels = TREND_LABS, limits = TREND_LEVELS,
                                                        name = "Trend in lake area", ...)

# ---- Figures: Arial 7 pt everywhere, text stays editable ---------------------
# All text (axis labels, tick labels, legends, facet strips, panel tags and text
# drawn with annotate()/geom_text()) is Arial 7 pt. theme_bw(base_size = 7)
# alone would give 5.6 pt tick labels and 8.4 pt titles, so every element is
# set explicitly. Do NOT use showtext: it draws letters as filled paths, which is
# why Inkscape could not edit the text.
FIG_FONT <- "Arial"
FIG_PT   <- 7
theme_paper <- function(legend = "bottom") {
  t7 <- element_text(family = FIG_FONT, size = FIG_PT, colour = "black")
  theme_bw(base_size = FIG_PT, base_family = FIG_FONT) +
    theme(text = t7, axis.text = t7, axis.title = t7, strip.text = t7,
          legend.title = t7, legend.text = t7, plot.title = t7, plot.subtitle = t7,
          plot.caption = t7, plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"),
          panel.grid = element_blank(), legend.position = legend)
}
theme_set(theme_paper())

# Axis titles with superscripts: write them as ggtext markdown, e.g.
# "Change in lake area [% yr<sup>\u22121</sup>]", and add md_axes() to the plot.
# Do NOT use plotmath (expression()): in a non-UTF-8 R session, cairo_pdf writes an
# empty PDF as soon as a non-ASCII character (e.g. o-umlaut) appears inside
# expression(). Markdown strings are ordinary text and work in PDF and SVG.
md_axes <- function() theme(axis.title.x = ggtext::element_markdown(),
                            axis.title.y = ggtext::element_markdown())
# Windows screen/png devices only know the font families registered here; without
# this, plots shown in RStudio give "font family not found" warnings.
if (.Platform$OS.type == "windows") windowsFonts(Arial = windowsFont("Arial"))
for (g in c("text", "label")) update_geom_defaults(g, list(family = FIG_FONT, size = FIG_PT / .pt))

# Saves every figure twice:
#  - PDF (cairo_pdf, Arial embedded as text) for the journal;
#  - SVG (svglite) for Inkscape: text stays text with font-family "Arial", and
#    fix_text_size = FALSE avoids the textLength attribute that makes Inkscape
#    stretch or squeeze edited text.
save_fig <- function(plot, name, width, height) {
  f <- file.path(DIRS$figures, name)
  # symbolfamily: any remaining plotmath symbols are taken from Arial, not from the
  # Windows "Symbol" font. (Axis titles use markdown, see md_axes().)
  ggsave(paste0(f, ".pdf"), plot, width = width, height = height, units = "mm",
         device = cairo_pdf, family = FIG_FONT,
         symbolfamily = grDevices::cairoSymbolFont(FIG_FONT, usePUA = FALSE))
  if (file.size(paste0(f, ".pdf")) < 3000)
    warning("PDF of '", name, "' looks empty (", file.size(paste0(f, ".pdf")), " bytes); check the SVG")
  if (requireNamespace("svglite", quietly = TRUE)) {
    ggsave(paste0(f, ".svg"), plot, width = width, height = height, units = "mm",
           device = svglite::svglite, fix_text_size = FALSE,
           system_fonts = list(sans = FIG_FONT))
  } else message("install.packages(\"svglite\") to also get an editable SVG of ", name)
  invisible(f)
}

lake_file_id <- function(x) gsub("[.: ]", "_", x)
