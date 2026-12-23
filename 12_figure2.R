################################################################################
## 12_figure2.R -- Figure 2 (lake-area trends, maps, examples), fully in R
##
## Rebuilds the composed Figure 2 of the submitted manuscript with the results of
## the revised pipeline:
##   a  overview map with the regional map extents
##   b  shapes of the lake-area trajectories across all lakes (population_shapes.csv)
##   c-f, i, j  regional maps: trend before/after a breakpoint (segments/arrows),
##      bubble size = pre-jokulhlaup lake area, fill = year of breakpoint;
##      new: analysed / candidate lakes per region (from 11_candidate_lakes.R)
##   g  photograph of Lake No Lake (PNG, PHOTO_FILE)
##   h  pre-jokulhlaup lake area of Lake No Lake through time with the model
##   legends (bubble size, breakpoint year, arrow key)
##
## The maps keep the projections, clustering and arrow rules of magnitude_plot.R.
## All regional maps share one scale (KM_PER_MM). Hand-placed names of mountain
## ranges, seas and countries are read from LABEL_FILE (lon/lat, angle, type),
## so they stay at the same place when the data change. Panel positions are set
## in the table `layout` below (mm from the top-left corner of the figure).
##
## Run after 04 (area_stats, hazard) and 11 (candidate_counts_region.csv).
## Outputs: figures/figure2.pdf/.svg, plus every panel on its own
##          (figures/figure2_parts/*.pdf) for manual fine-tuning in Inkscape.
##
## Open points (TODO):
##  - fill colour of the bubbles: year of breakpoint (as submitted; only 15 lakes
##    have a breakpoint now) or posterior probability of a peak (POINT_FILL)
##  - positions and angles in LABEL_FILE were estimated from the submitted figure
##  - panel letters in `layout$tag` follow the submitted caption; check
################################################################################

if (!exists("FIG2_TEST")) source("00_config.R")
suppressPackageStartupMessages({
  library(sf); library(dbscan); library(terra); library(grid); library(ggnewscale)
})
sf_use_s2(FALSE)

# ---- Settings -----------------------------------------------------------------

FIG_WIDTH_MM  <- 180            # Nature double column
FIG_HEIGHT_MM <- 221            # recomputed from the panels below
RGI7_DIR   <- file.path(BASE_DIR, "RGI2000-v7.0-G-global")   # glacier outlines (*valid.gpkg); NA = no glaciers
PHOTO_FILE <- file.path(BASE_DIR, "figures_input", "LakeNoLake_Tulsequah.png")
LABEL_FILE <- file.path(SCRIPT_DIR, "fig2_map_labels.csv")
POINT_FILL <- "bp_year"         # "bp_year" (as submitted) or "p_peak"
EXAMPLE_LAKE <- "RGI60-01.01521: Lake No Lake"
RING_SPACING <- 1.15            # lakes within 70 km are spread on a ring whose circumference is
                                # RING_SPACING x the sum of their bubble diameters (1 = touching)
RING_MIN_MM  <- 3.5             # smallest ring radius in mm (submitted figure: 35 km at 10 km/mm)
SHOW_CANDIDATES <- TRUE         # candidate lakes that were not analysed as small open squares
SHOW_AVERAGED <- TRUE           # panel b: also show model-averaged peaks/minima (differ from the best model)
EXCLUDE_FROM_MAPS <- "RGI60-13.05000"   # Merzbacher: far from all other HMA lakes (as submitted)

COL_LAND    <- "#F3F1EA"   # very light neutral (R3A14); was "#8EE6C1"
COL_SEA     <- "#EDF6F9"
COL_BORDER  <- "#2d3559"
COL_TREND   <- c("Credibly positive" = "navy", "Credibly negative" = "darkred", "Not credible" = "grey60")

# Regional maps: oblique Mercator projections of magnitude_plot.R and the RGI
# regions whose candidate lakes are counted for each map
maps <- tibble::tribble(
  ~map,                    ~regions,                                              ~proj,
  "NWN America (Alaska)",  "Alaska",                                              "+proj=omerc +lat_0=32.94741845 +lonc=-98.98342722 +alpha=-32.42420323 +k_0=1.00020144 +gamma=-83.57262073 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs",
  "Europe (Iceland)",      "Iceland",                                             "+proj=omerc +lat_0=65.76570359 +lonc=3.19245488 +alpha=89.99950051 +k_0=0.99999165 +gamma=71.79557966 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs",
  "Europe (Scandinavia)",  "Scandinavia",                                         "+proj=omerc +lat_0=63.31469765 +lonc=9.87541709 +alpha=27.98116403 +k_0=0.99999519 +gamma=8.99195278 +datum=WGS84 +units=m +no_defs",
  "Europe (Alps)",         "Central Europe",                                      "+proj=omerc +lat_0=46.17523154 +lonc=7.67463442 +alpha=-24.18697063 +k_0=1 +gamma=-4.18749806 +datum=WGS84 +units=m +no_defs",
  "S America (Patagonia)", "Southern Andes",                                      "+proj=omerc +lat_0=-38.34283602 +lonc=-73.67223914 +alpha=-0.50092585 +k_0=1.00000417 +gamma=-0.50092585 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs",
  "High Mountain Asia",    "Asia, Central|Asia, South West|Asia, South East",     "+proj=omerc +lat_0=-0.00064121 +lonc=134.41474140 +alpha=-46.83542910 +k_0=0.99958948 +gamma=-66.83542910 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")

map_of_region <- function(region) dplyr::case_when(
  region == "Alaska"         ~ "NWN America (Alaska)",
  region == "Iceland"        ~ "Europe (Iceland)",
  region == "Scandinavia"    ~ "Europe (Scandinavia)",
  region == "Central Europe" ~ "Europe (Alps)",
  region == "Southern Andes" ~ "S America (Patagonia)",
  TRUE                       ~ "High Mountain Asia")

# Panel positions in mm (x, y = top-left corner from the top-left of the figure).
# align_bottom: a map is made tall enough to end at the bottom of the named panel.
# Maps get their width and height from the common scale; a width given for a map
# widens its extent (same scale) to at least that width. w/h of the other panels
# are their sizes. Estimated from the submitted figure (180 mm wide).
layout <- tibble::tribble(
  ~panel,                  ~tag, ~x,    ~y,    ~w,   ~h,   ~align_bottom,
  "overview",              "a",  0,     0,     90,   40,   NA,
  "legend",                "",   4,     40,    80,   30,   NA,
  "shapes",                "b",  4,     71,    86,   36,   NA,
  "Europe (Scandinavia)",  "c",  95,    0,     NA,   NA,   NA,
  "Europe (Iceland)",      "d",  127.5, 0,     NA,   NA,   NA,
  "Europe (Alps)",         "e",  127.5, 34,    30,   NA,   NA,
  "S America (Patagonia)", "f",  159.5, 0,     NA,   NA,   "Europe (Alps)",
  "photo",                 "g",  127.5, 56,    52.5, 29.5,   NA,
  "example",               "h",  127.5, 89,    52.5, 46,   NA,
  "NWN America (Alaska)",  "i",  5,     108,   175,  NA,   NA,
  "High Mountain Asia",    "j",  5,     168,   175,  NA,   NA)
# Right column (d, e, f, g, h) is arranged automatically below (GAP_MM between
# c and d/e/g, between d/e and f, and between d and e); f, g, h, i and j end at
# the right edge of the figure. The x/y/w values given above for d-h are only
# starting values.
GAP_MM   <- 3.5                 # horizontal gap between c | d, e, g and d, e | f (room for the panel letters)
GAP_V_MM <- 2.5                 # vertical gap between all stacked panels (c | i, i | j, d | e, e | g, g | h)


# Labels without border: ggplot2 >= 4.0 uses border.colour, 3.5 linewidth, older versions label.size
NO_BORDER <- if (packageVersion("ggplot2") >= "4.0.0") list(border.colour = NA) else
  if (packageVersion("ggplot2") >= "3.5.0") list(linewidth = 0) else list(label.size = 0)
annotate_label <- function(...) do.call(annotate, c(list("label"), list(...), NO_BORDER))

# ---- Data ---------------------------------------------------------------------

area_stats <- readRDS(file.path(DIRS$results, "base", "area_stats.RDS"))
lakes      <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
hazard     <- readRDS(file.path(DIRS$results, "base", "hazard.RDS"))
shapes     <- read_csv(file.path(DIRS$results, "population_shapes.csv"), show_col_types = FALSE)
# Candidate lakes (11_candidate_lakes.R). Counted per map by location: only lakes
# inside the map frame, whatever their RGI region (e.g. map c shows only the
# Norwegian lakes of RGI region Scandinavia).
cand_file  <- file.path(DIRS$results, "candidate_lakes_table.csv")
cand       <- if (file.exists(cand_file)) read_csv(cand_file, show_col_types = FALSE) %>%
  filter(!is.na(Longitude), !is.na(Latitude)) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE) else NULL
if (is.null(cand)) message("candidate_lakes_table.csv not found: run 11_candidate_lakes.R; maps without counts")

# Bubble size: lake area at the breakpoint (lakes with a breakpoint) or the median
# mapped pre-jokulhlaup area (all other lakes), as in the submitted figure
area_med <- lakes %>% group_by(glacier_and_lake) %>%
  summarise(area_median_obs = median(Lake_area_before_UTM, na.rm = TRUE), .groups = "drop")

df <- area_stats %>%
  left_join(area_med, by = "glacier_and_lake") %>%
  filter(!RGI_Glacier_Id %in% EXCLUDE_FROM_MAPS) %>%
  mutate(map = map_of_region(Major_RGI_Region),
         bp = has_bp == "yes" & bp_within_record %in% TRUE,
         bubble_area = if_else(bp, bp_area_median, area_median_obs),
         bubble_area = pmax(bubble_area, 1e3, na.rm = TRUE),
         fill_value = if (POINT_FILL == "p_peak") p_peak else if_else(bp, bp_loc_median, NA_real_)) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE)

exp_levels  <- sort(unique(floor(log10(df$bubble_area))))
size_values <- setNames(seq(1.5, 6, length.out = length(exp_levels)), exp_levels)

labels_hand <- if (file.exists(LABEL_FILE)) read_csv(LABEL_FILE, show_col_types = FALSE) else {
  message("No label file (", LABEL_FILE, "): maps without names of ranges and seas"); NULL }

world50 <- rnaturalearth::ne_countries(scale = if (requireNamespace("rnaturalearthhires", quietly = TRUE)) 10 else 50,
                                       returnclass = "sf") %>% st_make_valid()

# ---- Regional maps --------------------------------------------------------------

# Arrows: ggarrow (as submitted) if installed, otherwise grid arrows
arrow_layer <- function(data, head_mm) {
  if (requireNamespace("ggarrow", quietly = TRUE)) {
    ggarrow::geom_arrow_segment(data = data,
      aes(x = x, y = y, xend = post_xend, yend = post_yend, colour = post_type, linewidth = post_lwd / 2),
      justify = 1, length_head = unit(head_mm, "mm"), show.legend = FALSE, inherit.aes = FALSE)
  } else {
    geom_segment(data = data,
      aes(x = x, y = y, xend = post_xend, yend = post_yend, colour = post_type, linewidth = post_lwd / 2),
      arrow = arrow(length = unit(head_mm, "mm"), type = "closed"), linejoin = "mitre",
      show.legend = FALSE, inherit.aes = FALSE)
  }
}

glacier_layer <- function(region_poly, crs) {
  if (is.na(RGI7_DIR) || !dir.exists(RGI7_DIR)) { message("RGI7_DIR not found: maps without glaciers"); return(NULL) }
  files <- list.files(RGI7_DIR, pattern = "valid.gpkg$", full.names = TRUE, recursive = TRUE)
  if (!length(files)) { message("No *valid.gpkg in RGI7_DIR: maps without glaciers"); return(NULL) }
  bb <- st_bbox(st_transform(region_poly, 4326))
  # every RGI 7.0 file is read with a spatial filter (GeoPackages have a spatial
  # index, so only glaciers inside the map frame are loaded)
  gl <- lapply(files, function(f) tryCatch({
    g <- suppressMessages(st_read(f, quiet = TRUE, wkt_filter = st_as_text(st_as_sfc(bb))))
    if (nrow(g)) st_make_valid(st_geometry(g)) else NULL
  }, error = function(e) { message("RGI file skipped: ", basename(f), " (", conditionMessage(e), ")"); NULL }))
  gl <- do.call(c, gl[!sapply(gl, is.null)])
  if (is.null(gl) || !length(gl)) { message("No glaciers found inside the map frame"); return(NULL) }
  message(length(gl), " glacier outlines inside the map frame")
  gl <- st_transform(gl, crs)
  r  <- terra::rast(terra::ext(terra::vect(region_poly)), resolution = 300, crs = crs)
  rr <- terra::rasterize(terra::vect(gl), r)
  m  <- terra::as.matrix(rr, wide = TRUE)
  col <- matrix(ifelse(is.na(m), NA, "white"), nrow = nrow(m))
  e <- terra::ext(rr)
  annotation_raster(col, xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4], interpolate = FALSE)
}

# Graticule labels inside the map frame (left: latitudes, bottom: longitudes), so
# that the map panel fills its box exactly and maps can be placed edge to edge
graticule_labels <- function(frame, crs, nb) {
  ll <- st_bbox(st_transform(st_segmentize(frame, 2000), 4326))
  xb <- pretty(ll[c("xmin", "xmax")], n = nb); yb <- pretty(ll[c("ymin", "ymax")], n = nb)
  fb <- st_bbox(frame)
  edge_bottom <- st_sfc(st_linestring(rbind(c(fb["xmin"], fb["ymin"]), c(fb["xmax"], fb["ymin"]))), crs = crs)
  edge_left   <- st_sfc(st_linestring(rbind(c(fb["xmin"], fb["ymin"]), c(fb["xmin"], fb["ymax"]))), crs = crs)
  cut <- function(lines, edge, lab, side) {
    out <- lapply(seq_along(lines), function(i) {
      p <- suppressWarnings(st_intersection(st_transform(lines[i], crs), edge))
      if (!length(p) || st_is_empty(p)) return(NULL)
      cc <- st_coordinates(st_cast(p, "POINT"))[1, ]
      tibble(x = cc[1], y = cc[2], label = lab[i], side = side)
    })
    bind_rows(out)
  }
  deg <- function(v, pos, neg) paste0(abs(v), "\u00b0", ifelse(v >= 0, pos, neg))
  mer <- st_sfc(lapply(xb, function(x) st_linestring(cbind(x, seq(-89, 89, 0.5)))), crs = 4326)
  par <- st_sfc(lapply(yb, function(y) st_linestring(cbind(seq(-179.5, 179.5, 0.5), y))), crs = 4326)
  list(xb = xb, yb = yb,
       lab = bind_rows(cut(mer, edge_bottom, deg(xb, "E", "W"), "bottom"),
                       cut(par, edge_left,   deg(yb, "N", "S"), "left")))
}

make_map <- function(m, km_per_mm = NULL, return_extent_only = FALSE) {
  crs <- maps$proj[maps$map == m]
  pts <- df %>% filter(map == m) %>% st_transform(crs)
  xy  <- st_coordinates(pts)

  # spread lakes within 70 km on a ring around their mean position. The ring radius
  # grows with the number and size of the bubbles, so that they overlap less.
  kmpm <- if (is.null(km_per_mm)) 10 else km_per_mm               # extent-only call: scale of the submitted figure
  pts$cluster <- dbscan::dbscan(xy, eps = 70000, minPts = 1)$cluster
  pd <- pts %>% st_drop_geometry() %>% mutate(x0 = xy[, 1], y0 = xy[, 2],
           d_mm = size_values[as.character(floor(log10(bubble_area)))]) %>%
    group_by(cluster) %>%
    mutate(n = n(), i = row_number(), cx = mean(x0), cy = mean(y0),
           ring_mm = pmax(RING_MIN_MM, RING_SPACING * sum(d_mm) / (2 * pi)),
           angle = 2 * pi * (cumsum(d_mm) - d_mm / 2) / sum(d_mm),   # spacing proportional to bubble size
           x = cx + ifelse(n == 1, 0, ring_mm * kmpm * 1000 * cos(angle)),
           y = cy + ifelse(n == 1, 0, ring_mm * kmpm * 1000 * sin(angle))) %>% ungroup()

  bb <- c(xmin = min(pd$x) - 50000, xmax = max(pd$x) + 50000, ymin = min(pd$y) - 50000, ymax = max(pd$y) + 50000)
  w_min <- layout$w[layout$panel == m]; h_min <- layout$h[layout$panel == m]
  if (!is.null(km_per_mm) && length(w_min) && !is.na(w_min)) {               # widen to the width set in `layout`
    extra <- max(0, w_min * km_per_mm * 1000 - (bb["xmax"] - bb["xmin"])) / 2
    bb["xmin"] <- bb["xmin"] - extra; bb["xmax"] <- bb["xmax"] + extra
  }
  if (!is.null(km_per_mm) && length(h_min) && !is.na(h_min)) {               # heighten to the height set in `layout`
    extra <- max(0, h_min * km_per_mm * 1000 - (bb["ymax"] - bb["ymin"])) / 2
    bb["ymin"] <- bb["ymin"] - extra; bb["ymax"] <- bb["ymax"] + extra
  }
  if (return_extent_only) return(bb)
  w_mm <- (bb["xmax"] - bb["xmin"]) / 1000 / km_per_mm
  h_mm <- (bb["ymax"] - bb["ymin"]) / 1000 / km_per_mm
  m_per_mm <- km_per_mm * 1000
  shaft <- 2.5 * m_per_mm                                          # 2.5 mm, doubled if credible

  trend <- function(slope, cred) case_when(slope > 0 & cred ~ "Credibly positive",
                                           slope < 0 & cred ~ "Credibly negative", TRUE ~ "Not credible")
  ang <- function(type) case_when(type == "Credibly positive" ~ pi / 4,
                                  type == "Credibly negative" ~ -pi / 4, TRUE ~ 0)
  pd <- pd %>% mutate(
    post_type = trend(post_slope_median, post_credible), pre_type = trend(pre_slope_median, pre_credible),
    post_mult = ifelse(post_credible, 2, 1), pre_mult = ifelse(pre_credible, 2, 1),
    post_xend = x + shaft * post_mult * cos(ang(post_type)), post_yend = y + shaft * post_mult * sin(ang(post_type)),
    pre_xstart = x - shaft * pre_mult * cos(ang(pre_type)), pre_ystart = y - shaft * pre_mult * sin(ang(pre_type)),
    post_lwd = post_mult, pre_lwd = pre_mult,
    area_bin = factor(floor(log10(bubble_area)), levels = exp_levels))

  frame <- st_as_sfc(st_bbox(bb, crs = st_crs(crs)))
  frame_ll <- st_transform(st_segmentize(frame, 2000), 4326)
  land <- suppressWarnings(st_intersection(world50, frame_ll)) %>% st_transform(crs)

  p <- ggplot() +
    geom_sf(data = land, fill = COL_LAND, colour = NA, inherit.aes = FALSE) +
    glacier_layer(st_segmentize(frame, 2000), crs) +
    geom_sf(data = land, fill = NA, colour = COL_BORDER, linewidth = 0.3, inherit.aes = FALSE)

  if (SHOW_CANDIDATES && !is.null(cand)) {
    cnd <- st_transform(cand, crs) %>% filter(Group != "analysed")
    cnd <- cnd[lengths(st_within(cnd, frame)) > 0, ]
    if (nrow(cnd)) p <- p + geom_point(data = tibble(x = st_coordinates(cnd)[, 1], y = st_coordinates(cnd)[, 2]),
                                       aes(x, y), shape = 0, size = 0.8, stroke = 0.25, colour = "grey25",
                                       inherit.aes = FALSE)
  }

  if (!is.null(labels_hand) && any(labels_hand$map == m)) {
    lab <- labels_hand %>% filter(map == m) %>%
      st_as_sf(coords = c("lon", "lat"), crs = 4326) %>% st_transform(crs)
    lab <- lab %>% mutate(x = st_coordinates(lab)[, 1], y = st_coordinates(lab)[, 2]) %>% st_drop_geometry() %>%
      mutate(text = ifelse(spaced, gsub("(.)", "\\1 ", label), label),       # letter-spaced as submitted
             colour = case_when(type == "mountain" ~ "#3d4a1f", type == "sea" ~ COL_BORDER, TRUE ~ "black"),
             fontface = ifelse(type == "sea", "italic", "plain"))
    p <- p + geom_text(data = lab, aes(x, y, label = text, angle = angle, colour = I(colour), fontface = fontface),
                       size = 6 / .pt, family = FIG_FONT, inherit.aes = FALSE)
  }

  p <- p +
    geom_segment(data = pd, aes(x = pre_xstart, y = pre_ystart, xend = x, yend = y, colour = pre_type,
                                linewidth = pre_lwd / 2), show.legend = FALSE) +
    arrow_layer(filter(pd, post_type == "Not credible"), head_mm = 1) +
    arrow_layer(filter(pd, post_type != "Not credible"), head_mm = 1.8) +
    scale_colour_manual(values = COL_TREND, guide = "none") +
    scale_linewidth_identity() +
    geom_point(data = filter(pd, is.na(fill_value)), aes(x, y, size = area_bin),
               shape = 21, fill = "grey60", colour = "grey60") +
    ggnewscale::new_scale_fill() +
    geom_point(data = filter(pd, !is.na(fill_value)), aes(x, y, size = area_bin, fill = fill_value),
               shape = 21, colour = "black", stroke = 0.3) +
    scale_size_manual(values = size_values, drop = FALSE, guide = "none") +
    (if (POINT_FILL == "p_peak")
       scale_fill_viridis_c(option = "rocket", limits = c(0, 1), guide = "none")
     else scale_fill_viridis_c(option = "rocket", limits = c(1980, 2030), oob = scales::squish, guide = "none")) +
    annotate_label(x = bb["xmin"], y = bb["ymax"], label = m, hjust = 0, vjust = 1,
             size = (if (w_mm < 25) 5 else FIG_PT) / .pt, family = FIG_FONT, label.r = unit(0, "pt"),
             label.padding = unit(1, "pt"), fill = "white")

  if (!is.null(cand)) {
    inside <- lengths(st_within(st_transform(cand, crs), frame)) > 0
    cc <- tibble(analysed = sum(inside & cand$Group == "analysed"), candidates = sum(inside))
    message(sprintf("%s: %d of %d candidate lakes inside the map are analysed", m, cc$analysed, cc$candidates))
    small <- w_mm < 25
    p <- p + annotate_label(x = bb["xmax"], y = if (small) bb["ymin"] else bb["ymin"] + 3 * m_per_mm,
                      label = paste0("n = ", cc$analysed, " (out of ", cc$candidates, " lakes)"),
                      hjust = 1, vjust = if (small) 1.1 else 0, size = (if (small) 5 else 6) / .pt,
                      family = FIG_FONT, label.r = unit(0, "pt"),
                      label.padding = unit(0.5, "pt"), fill = if (small) NA else "white")
    # small maps: label below the map frame (outside), see clip below
  }

  nb <- if (w_mm < 25 || h_mm < 25) 2 else 4
  gr <- graticule_labels(frame, crs, nb)
  if (nrow(gr$lab)) p <- p +
    geom_text(data = filter(gr$lab, side == "bottom"), aes(x, y, label = label), vjust = -0.4,
              size = 5 / .pt, family = FIG_FONT, colour = "grey30", inherit.aes = FALSE) +
    geom_text(data = filter(gr$lab, side == "left"), aes(x, y, label = label), hjust = -0.15,
              size = 5 / .pt, family = FIG_FONT, colour = "grey30", inherit.aes = FALSE)
  p <- p + scale_x_continuous(breaks = gr$xb) + scale_y_continuous(breaks = gr$yb) +
    coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")], crs = crs,
             expand = FALSE, clip = if (w_mm < 25) "off" else "on") +
    labs(x = NULL, y = NULL) +
    theme_paper() +
    theme(panel.background = element_rect(fill = COL_SEA, colour = NA),
          panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3),
          panel.grid = element_line(colour = "grey85", linewidth = 0.15),
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.ticks.length = unit(0, "mm"), plot.margin = margin(0, 0, 0, 0))

  list(plot = p, w = unname(w_mm), h = unname(h_mm), frame = frame)
}

# Common scale: the Alaska map fills the width given for it in `layout`
ext_ak <- make_map("NWN America (Alaska)", return_extent_only = TRUE)
KM_PER_MM <- (ext_ak["xmax"] - ext_ak["xmin"]) / 1000 / (FIG_WIDTH_MM - 2 * layout$x[layout$panel == "NWN America (Alaska)"])
message(sprintf("Scale of all regional maps: %.1f km per mm", KM_PER_MM))
map_list <- setNames(lapply(maps$map, make_map, km_per_mm = KM_PER_MM), maps$map)
# ---- Right column: equal gaps, flush right edges ---------------------------------
set_lay <- function(panel, ...) { v <- list(...); for (k in names(v)) layout[[k]][layout$panel == panel] <<- v[[k]] }
# c is moved left far enough that d (at its natural width) fits between c and f
f_x  <- FIG_WIDTH_MM - map_list[["S America (Patagonia)"]]$w          # f flush with the right edge
c_x  <- f_x - GAP_MM - map_list[["Europe (Iceland)"]]$w - GAP_MM - map_list[["Europe (Scandinavia)"]]$w
set_lay("Europe (Scandinavia)", x = min(c_x, layout$x[layout$panel == "Europe (Scandinavia)"]))
if (c_x < 90) warning("Map c starts at ", round(c_x, 1), " mm and may overlap panel b; reduce GAP_MM or the map sizes")
c_right <- layout$x[layout$panel == "Europe (Scandinavia)"] + map_list[["Europe (Scandinavia)"]]$w
de_x <- c_right + GAP_MM                                               # d, e, g: one gap right of c
de_w <- f_x - GAP_MM - de_x                                            # d, e: one gap left of f
set_lay("Europe (Iceland)", x = de_x, y = 0, w = de_w)
map_list[["Europe (Iceland)"]] <- make_map("Europe (Iceland)", km_per_mm = KM_PER_MM)
set_lay("Europe (Alps)", x = de_x, y = map_list[["Europe (Iceland)"]]$h + GAP_V_MM, w = de_w)
map_list[["Europe (Alps)"]] <- make_map("Europe (Alps)", km_per_mm = KM_PER_MM)
e_bottom <- layout$y[layout$panel == "Europe (Alps)"] + map_list[["Europe (Alps)"]]$h
set_lay("S America (Patagonia)", x = f_x, y = 0, h = e_bottom)       # f ends flush with e
map_list[["S America (Patagonia)"]] <- make_map("S America (Patagonia)", km_per_mm = KM_PER_MM)
set_lay("photo", x = de_x, y = e_bottom + GAP_V_MM, w = FIG_WIDTH_MM - de_x)
g_bottom <- layout$y[layout$panel == "photo"] + layout$h[layout$panel == "photo"]
# h: white box flush with the right edge of c (its plot area starts one gap further right)
set_lay("example", x = c_right, y = g_bottom + GAP_V_MM, w = FIG_WIDTH_MM - c_right)
# i below c and j below i, each one vertical gap apart; the figure ends with j
c_bottom <- layout$y[layout$panel == "Europe (Scandinavia)"] + map_list[["Europe (Scandinavia)"]]$h
set_lay("NWN America (Alaska)", y = c_bottom + GAP_V_MM)
set_lay("High Mountain Asia", y = c_bottom + GAP_V_MM + map_list[["NWN America (Alaska)"]]$h + GAP_V_MM)
FIG_HEIGHT_MM <- layout$y[layout$panel == "High Mountain Asia"] + map_list[["High Mountain Asia"]]$h
message(sprintf("Figure size: %.0f x %.0f mm", FIG_WIDTH_MM, FIG_HEIGHT_MM))
print(tibble(map = names(map_list), width_mm = sapply(map_list, `[[`, "w"), height_mm = sapply(map_list, `[[`, "h")))

# ---- a: overview map --------------------------------------------------------------

winkel <- "+proj=wintri +datum=WGS84 +no_defs"
world_ov <- rnaturalearth::ne_countries(scale = 50, returnclass = "sf") %>%
  filter(continent != "Antarctica") %>% st_make_valid() %>%
  summarise(geometry = st_union(geometry)) %>% st_transform(winkel)
extents <- bind_rows(lapply(names(map_list), function(m)
  st_sf(map = m, geometry = st_transform(st_segmentize(map_list[[m]]$frame, 5000), winkel))))
ext_lab <- extents %>% mutate(label = c("NWN America (Alaska)" = "NWN America", "Europe (Iceland)" = "",
                                        "Europe (Scandinavia)" = "Europe", "Europe (Alps)" = "",
                                        "S America (Patagonia)" = "S America",
                                        "High Mountain Asia" = "High Mountain Asia")[map]) %>%
  filter(label != "") %>% st_centroid()
p_overview <- ggplot() +
  geom_sf(data = world_ov, fill = COL_LAND, colour = COL_BORDER, linewidth = 0.2) +
  geom_sf(data = extents, fill = "orange1", colour = "tomato4", linewidth = 0.3) +
  do.call(geom_sf_label, c(list(data = ext_lab, mapping = aes(label = label), size = FIG_PT / .pt,
                family = FIG_FONT, nudge_y = 1.2e6, label.r = unit(0, "pt"), label.padding = unit(1, "pt")),
                NO_BORDER)) +
  coord_sf(crs = winkel, expand = FALSE, datum = NA) +
  theme_void(base_family = FIG_FONT, base_size = FIG_PT)

# ---- b: trend classes across all lakes ---------------------------------------------
# Bars: credible trend classes of the selected model per lake (strict classification,
# as the maps). The model-averaged shape probabilities (population_shapes.csv) are
# NOT used for the bars: they classify every posterior draw with the mapping
# uncertainty as tolerance, so a lake without a credible trend is mostly counted as
# growing or declining and hardly ever as "stable". Only the expected numbers of
# peaks and minima from them are given in the subtitle.

if (!exists("classify_trends")) source(file.path(SCRIPT_DIR, "helpers.R"))
class_levels <- c("Increase -> decrease", "Decrease -> increase", "Trend emerges/disappears",
                  "Other breakpoint behaviour", "Consistently decreasing", "Consistently increasing", "No trend")
# ASCII only: "\u2192" cannot be drawn in a non-UTF-8 R session (Windows)
class_md <- c("<span style='color:navy'>Increase</span>, then <span style='color:darkred'>decrease</span>",
              "<span style='color:darkred'>Decrease</span>, then <span style='color:navy'>increase</span>",
              "Trend emerges/disappears", "Other breakpoint behaviour",
              "Consistently <span style='color:darkred'>decreasing</span>",
              "Consistently <span style='color:navy'>increasing</span>", "No trend")
tc <- classify_trends(area_stats, strict = TRUE) %>%
  mutate(group = if_else(bp, "Turning point", "No turning point"),
         trend_class = factor(trend_class_credible, levels = class_levels)) %>%
  count(group, trend_class, .drop = TRUE) %>%
  mutate(label = sprintf("n = %d (%d%%)", n, round(100 * n / nrow(area_stats))),
         group = factor(group, levels = c("Turning point", "No turning point")))
# Model-averaged numbers of lakes with a peak or a minimum within their record
# (posterior median and 95% interval; population_shapes.csv)
pk <- shapes %>% filter(group == "all", quantity %in% c("n_peak", "n_trough")) %>%
  transmute(trend_class = c(n_peak = "Peak", n_trough = "Minimum")[quantity], n = median,
            lower, upper, group = "Averaged over\nall models",
            label = sprintf("n = %d [%d, %d]", median, lower, upper))
tc <- tc %>% mutate(group = recode(as.character(group), "Turning point" = "Turning point\n(only best model)",
                                   "No turning point" = "No turning point\n(only best model)"),
                    trend_class = as.character(trend_class))
b_dat <- bind_rows(tc %>% mutate(lower = NA_real_, upper = NA_real_), if (SHOW_AVERAGED) pk) %>%
  mutate(group = droplevels(factor(group, levels = c("Turning point\n(only best model)", "No turning point\n(only best model)",
                                                     "Averaged over\nall models"))),
         trend_class = factor(trend_class, levels = rev(c(class_levels, "Peak", "Minimum"))))
p_shapes <- ggplot(b_dat, aes(n, trend_class, fill = group)) +
  geom_col(width = 0.75, show.legend = FALSE) +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.3, linewidth = 0.3, na.rm = TRUE, orientation = "y") +
  geom_text(aes(x = ifelse(is.na(upper), 0.5, upper + 1), label = label), hjust = 0,
            size = FIG_PT / .pt, family = FIG_FONT) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = setNames(c("grey55", "grey68", "grey82"), levels(b_dat$group)), drop = TRUE) +
  scale_y_discrete(labels = c(setNames(class_md, class_levels), Peak = "Peak within record",
                              Minimum = "Minimum within record")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Lakes", y = NULL) +
  theme(axis.text.y = ggtext::element_markdown(), strip.background = element_blank(),
        strip.text.y = element_text(angle = 0, hjust = 0))

# ---- g: photograph ------------------------------------------------------------------

p_photo <- if (file.exists(PHOTO_FILE)) {
  img <- png::readPNG(PHOTO_FILE)
  ggplot() + annotation_raster(img, 0, 1, 0, 1) + coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    annotate_label(x = 0, y = 1, hjust = 0, vjust = 1, label = "Lake No Lake, British Columbia, CA",
             size = FIG_PT / .pt, family = FIG_FONT, label.r = unit(0, "pt")) +
    theme_void()
} else {
  message("Photo not found (", PHOTO_FILE, "): placeholder in panel g")
  ggplot() + annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "grey85") +
    annotate("text", x = 0.5, y = 0.5, label = "Photo Lake No Lake\n(PHOTO_FILE)", size = FIG_PT / .pt,
             family = FIG_FONT) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void()
}

# ---- h: example lake ----------------------------------------------------------------

ex_obs <- lakes %>% filter(glacier_and_lake == EXAMPLE_LAKE) %>%
  transmute(t = Image_date_before_dec, area = Lake_area_before_UTM / 1e6,
            lo = pmax(Lake_area_before_UTM - Lake_area_before_err, 0) / 1e6,   # +-1 sigma mapping
            hi = (Lake_area_before_UTM + Lake_area_before_err) / 1e6)          # error (Methods)
ex_fit <- hazard %>% filter(glacier_and_lake == EXAMPLE_LAKE) %>%
  transmute(year, med = area_median / 1e6, lo = area_lower / 1e6, hi = area_upper / 1e6)
ex_st  <- area_stats %>% filter(glacier_and_lake == EXAMPLE_LAKE)
p_example <- ggplot() +
  {if (nrow(ex_st) && ex_st$has_bp == "yes")
     annotate("rect", xmin = ex_st$bp_loc_lower, xmax = ex_st$bp_loc_upper, ymin = -Inf, ymax = Inf,
              fill = "navy", alpha = 0.12)} +
  geom_ribbon(data = ex_fit, aes(year, ymin = lo, ymax = hi), fill = "grey75") +
  geom_line(data = ex_fit, aes(year, med), linewidth = 0.4) +
  geom_linerange(data = ex_obs, aes(t, ymin = lo, ymax = hi), colour = "grey45", linewidth = 0.25) +
  geom_point(data = ex_obs, aes(t, area), size = 0.6) +
  labs(x = NULL, y = "Lake area [km<sup>2</sup>]") +
  md_axes() + theme(plot.margin = margin(2, 0, 2, GAP_MM + 1, "mm"))
if (nrow(ex_st) && ex_st$has_bp == "yes") {
  yr <- range(c(ex_obs$lo, ex_obs$hi, ex_fit$lo, ex_fit$hi), na.rm = TRUE)
  y_bp <- yr[1] - 0.22 * diff(yr)                      # below the data, with room for the label
  p_example <- p_example +
    geom_vline(xintercept = ex_st$bp_loc_median, linetype = "dashed", linewidth = 0.3, colour = "grey30") +
    # posterior median year of the breakpoint and 95% interval
    annotate("segment", x = ex_st$bp_loc_lower, xend = ex_st$bp_loc_upper, y = y_bp, yend = y_bp,
             linewidth = 0.8, colour = "navy") +
    annotate("point", x = ex_st$bp_loc_median, y = y_bp, shape = 21, size = 1.6, fill = "white",
             colour = "navy", stroke = 0.6) +
    annotate("text", x = ex_st$bp_loc_median, y = y_bp, vjust = -0.7, size = FIG_PT / .pt, family = FIG_FONT,
             label = sprintf("TP %.0f [%.0f, %.0f]", ex_st$bp_loc_median, ex_st$bp_loc_lower, ex_st$bp_loc_upper))
  message(sprintf("Panel h: BP (maximum of the quadratic trend) %.1f [%.1f, %.1f]",
                  ex_st$bp_loc_median, ex_st$bp_loc_lower, ex_st$bp_loc_upper))
}
# NOTE: for Lake No Lake the selected model is quadratic; the "breakpoint" is the
# maximum of the parabola (bp_loc from 04), not a kink of a piecewise model.
# TODO: interval = band of area_lower/area_upper from 04 (check whether credible or predictive)

# ---- Legend ---------------------------------------------------------------------------

# The whole legend is drawn by hand in millimetres (1 plot unit = 1 mm), so that
# it looks the same in every ggplot2 version and the arrows, bubbles and colours
# match the maps exactly (same geoms, same sizes).
LEG_W <- layout$w[layout$panel == "legend"]; LEG_H <- layout$h[layout$panel == "legend"]
fill_lim <- if (POINT_FILL == "p_peak") c(0, 1) else c(1980, 2030)
fill_brk <- if (POINT_FILL == "p_peak") seq(0, 1, 0.25) else seq(1980, 2030, 10)
fill_ttl <- if (POINT_FILL == "p_peak") "Probability\nof a peak" else "Year of\nturning point"
bar <- tibble(v = seq(fill_lim[1], fill_lim[2], length.out = 60)) %>%
  mutate(y = 3 + (v - fill_lim[1]) / diff(fill_lim) * 17, h = 1.1 * 17 / 59)
bar_lab <- tibble(v = fill_brk, y = 3 + (fill_brk - fill_lim[1]) / diff(fill_lim) * 17)
# bubbles: same sizes as in the maps
# bubbles in one row (diameter of a ggplot point of size s is about 1.35 s mm with stroke)
bub <- tibble(lv = exp_levels, d = size_values[as.character(exp_levels)]) %>%
  mutate(w = pmax(1.35 * d + 1.4, 5.5), x = 17 + cumsum(w) - w / 2, y = 15)
# arrow key: same shaft lengths (2.5 mm, doubled if credible), widths and heads as the maps
kx <- 60; kx2 <- 72
key <- tibble(post_type = c("Credibly positive", "Not credible", "Credibly negative"), y = c(19, 14, 9)) %>%
  mutate(mult = ifelse(post_type == "Not credible", 1, 2),
         ang = c(pi / 4, 0, -pi / 4),
         pre_type = post_type, pre_lwd = mult, post_lwd = mult,
         x = kx, pre_xstart = kx - 2.5 * mult * cos(ang), pre_ystart = y - 2.5 * mult * sin(ang))
key_post <- key %>% mutate(x = kx2, post_xend = kx2 + 2.5 * mult * cos(ang), post_yend = y + 2.5 * mult * sin(ang))
t7 <- FIG_PT / .pt
p_legend <- ggplot() +
  # colour bar
  geom_tile(data = bar, aes(x = 3, y = y, fill = v, height = h), width = 2.5) +
  (if (POINT_FILL == "p_peak") scale_fill_viridis_c(option = "rocket", limits = fill_lim, guide = "none")
   else scale_fill_viridis_c(option = "rocket", limits = fill_lim, guide = "none")) +
  annotate("segment", x = 4.25, xend = 4.9, y = bar_lab$y, yend = bar_lab$y, linewidth = 0.2) +
  annotate("text", x = 5.4, y = bar_lab$y, label = bar_lab$v, hjust = 0, size = t7, family = FIG_FONT) +
  annotate("text", x = 1.75, y = LEG_H - 0.5, label = fill_ttl, hjust = 0, vjust = 1, size = t7,
           family = FIG_FONT, lineheight = 0.9) +
  # bubbles
  geom_point(data = bub, aes(x, y, size = I(d)), shape = 21, fill = "white", colour = "black", stroke = 0.3) +
  annotate("text", x = bub$x, y = 7.5, label = paste0("10^", bub$lv), parse = TRUE, size = t7,
           family = FIG_FONT) +
  ggtext::geom_richtext(data = tibble(x = 17, y = LEG_H - 0.5,
                                      l = "Pre-j\u00f6kulhlaup<br>lake area [m<sup>2</sup>]"),
                        aes(x, y, label = l), hjust = 0, vjust = 1, size = t7, family = FIG_FONT,
                        fill = NA, label.colour = NA, label.padding = unit(0, "pt"), lineheight = 1.1) +
  # arrow key (segments before, arrows after the turning point)
  geom_segment(data = key, aes(x = pre_xstart, y = pre_ystart, xend = x, yend = y, colour = pre_type,
                               linewidth = pre_lwd / 2)) +
  arrow_layer(filter(key_post, post_type == "Not credible"), head_mm = 1) +
  arrow_layer(filter(key_post, post_type != "Not credible"), head_mm = 1.8) +
  geom_point(data = key, aes(x, y), size = 1, colour = "grey30") +
  geom_point(data = key_post, aes(x, y), size = 1, colour = "grey30") +
  scale_colour_manual(values = COL_TREND, guide = "none") + scale_linewidth_identity() +
  annotate("text", x = c(kx, kx2), y = 24.8, label = c("before", "after"), size = 6 / .pt, family = FIG_FONT) +
  annotate("text", x = (kx + kx2) / 2, y = LEG_H - 0.5, label = "Trend relative to turning point", vjust = 1,
           size = t7, family = FIG_FONT) +
  # candidate lakes that were not analysed (small open squares in the maps)
  annotate("point", x = kx - 7, y = 2.5, shape = 0, size = 0.8, stroke = 0.25, colour = "grey25") +
  annotate("text", x = kx - 5.5, y = 2.5, hjust = 0, label = "Candidate lake, not analysed",
           size = t7, family = FIG_FONT) +
  coord_cartesian(xlim = c(0, LEG_W), ylim = c(0, LEG_H), expand = FALSE, clip = "off") +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

# ---- Assembly -------------------------------------------------------------------------

panels <- c(list(overview = p_overview, shapes = p_shapes, photo = p_photo, example = p_example),
            lapply(map_list, `[[`, "plot"))
sizes  <- layout %>% arrange(desc(panel %in% names(map_list))) %>% rowwise() %>%
  mutate(w = if (panel %in% names(map_list)) map_list[[panel]]$w else w,
         h = if (panel %in% names(map_list)) map_list[[panel]]$h else h) %>% ungroup()

draw_figure <- function() {
  grid.newpage()
  pushViewport(viewport(width = unit(FIG_WIDTH_MM, "mm"), height = unit(FIG_HEIGHT_MM, "mm")))
  for (i in seq_len(nrow(sizes))) {
    s <- sizes[i, ]
    vp <- viewport(x = unit(s$x, "mm"), y = unit(FIG_HEIGHT_MM - s$y, "mm"),
                   width = unit(s$w, "mm"), height = unit(s$h, "mm"), just = c("left", "top"))
    pushViewport(vp)
    if (s$panel == "legend") {
      grid.draw(ggplotGrob(p_legend))
    } else {
      grid.draw(ggplotGrob(panels[[s$panel]]))
    }
    inside <- s$x < 2 || s$panel == "example"
    if (nzchar(s$tag)) grid.text(s$tag, x = unit(if (inside) 0.5 else -0.5, "mm"), y = unit(1, "npc") - unit(if (inside) 0.5 else 0, "mm"),
                                 just = c(if (inside) "left" else "right", "top"),
                                 gp = gpar(fontfamily = FIG_FONT, fontsize = FIG_PT, fontface = "bold"))
    popViewport()
  }
  # TODO: pointer "g,h" from map i to Lake No Lake, as submitted
  popViewport()
}

f <- file.path(DIRS$figures, "figure2")
cairo_pdf(paste0(f, ".pdf"), width = FIG_WIDTH_MM / 25.4, height = FIG_HEIGHT_MM / 25.4, family = FIG_FONT)
draw_figure(); invisible(dev.off())
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(paste0(f, ".svg"), width = FIG_WIDTH_MM / 25.4, height = FIG_HEIGHT_MM / 25.4,
                   fix_text_size = FALSE, system_fonts = list(sans = FIG_FONT))
  draw_figure(); invisible(dev.off())
}

# Every panel on its own, in its final size, for fine-tuning in Inkscape
dir.create(file.path(DIRS$figures, "figure2_parts"), showWarnings = FALSE)
for (i in seq_len(nrow(sizes))) {
  s <- sizes[i, ]; if (s$panel == "legend") next
  ggsave(file.path(DIRS$figures, "figure2_parts", paste0(gsub("[^A-Za-z]+", "_", s$panel), ".pdf")),
         panels[[s$panel]], width = s$w, height = s$h, units = "mm", device = cairo_pdf)
}
message("Done: figures/figure2.pdf and figures/figure2_parts/")
