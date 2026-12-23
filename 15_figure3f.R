################################################################################
## 15_figure3f.R
##
## Figure 3f: migration of Lake No Lake, 1984-2025. Mapped pre-jokulhlaup lake
## outlines coloured by year, profile X-X' from the upstream end (X) onto the ice
## dam (X'), ice-front positions as triangles, and the ice front at the turning
## point (TP) in pre-jokulhlaup lake area. As in the submitted figure, the map is
## rotated by 90 degrees clockwise (north to the right), so that the lake migrates
## from right to left towards the trunk glacier.
##
## Needs (no refitting):
##   results/ice_front/lakes/RGI60-01_01521__Lake_No_Lake.RDS  (cache from 07a)
##   results/base/area_stats.RDS                                (TP, 04)
##   internet access for the Esri World Imagery background (maptiles); without
##   it the panel is drawn without background.
## Output: figures/figure3f.pdf / .svg
## Labels are placed automatically near the points they refer to; fine-tune
## their positions in Inkscape if needed.
## File is ASCII only (non-ASCII characters as \u escapes).
################################################################################

if (!exists("FIG3F_TEST")) {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
}
library(dplyr)
library(sf)
library(ggplot2)

EXAMPLE_LAKE <- "RGI60-01.01521: Lake No Lake"
WIDTH_MM     <- 113    # panel f in Figure 3 (180 mm wide): ~113 x 40 mm
HEIGHT_MM    <- 40
BASEMAP      <- TRUE     # Esri World Imagery via maptiles (needs internet)
BASEMAP_ZOOM <- 15
PAD_M        <- 250      # margin around the outlines [m]
COL_FRONT    <- "#0072B2"
COL_COORD    <- "grey80"   # coordinate labels inside the frame (light grey on the imagery)
TRI_SIZE_M   <- 45       # half-size of the ice-front triangles [m]
N_LAT        <- 4        # approximate number of latitude labels (top)
N_LON        <- 2        # approximate number of longitude labels (left)

# ---- Data ---------------------------------------------------------------------
cache <- readRDS(file.path(DIRS$front, "lakes", paste0(lake_file_id(EXAMPLE_LAKE), ".RDS")))
pa  <- cache$plot
lg  <- pa$lg %>% arrange(Image_date_before_dec)            # oldest first, newest on top
obs <- pa$obs
tp  <- readRDS(file.path(DIRS$results, "base", "area_stats.RDS")) %>%
  filter(glacier_and_lake == EXAMPLE_LAKE) %>% pull(bp_loc_median)

# ---- Rotation: 90 degrees clockwise about the centre (north to the right) -------
bb <- st_bbox(lg)
cx <- mean(bb[c("xmin", "xmax")]); cy <- mean(bb[c("ymin", "ymax")])
rot_xy  <- function(x, y) cbind(x = y - cy, y = -(x - cx))
rot_sfc <- function(g) {
  g2 <- (st_geometry(g) - c(cx, cy)) * matrix(c(0, 1, -1, 0), 2, 2)  # (x, y) -> (y, -x)
  st_set_crs(g2, NA)
}
lg_r   <- st_sf(year = lg$Image_date_before_dec, geometry = rot_sfc(lg))
line_r <- rot_sfc(pa$line)
front  <- as_tibble(rot_xy(pa$front_utm[, 1], pa$front_utm[, 2])) %>% mutate(t = obs$t)

# Ice-front triangles pointing down, filled by the trend class as in Figure 3g
tri <- do.call(rbind, lapply(seq_len(nrow(front)), function(i) {
  p <- front[i, ]
  st_sf(t = p$t, geometry = st_sfc(st_polygon(list(rbind(
    c(p$x - 0.8 * TRI_SIZE_M, p$y + 0.7 * TRI_SIZE_M), c(p$x + 0.8 * TRI_SIZE_M, p$y + 0.7 * TRI_SIZE_M),
    c(p$x, p$y - 0.9 * TRI_SIZE_M), c(p$x - 0.8 * TRI_SIZE_M, p$y + 0.7 * TRI_SIZE_M))))))
}))
tri_fill <- unname(TREND_COLS[as.character(obs$col_class)])

# Key positions
i_first <- which.min(front$t); i_last <- which.max(front$t)
i_tp    <- which.min(abs(front$t - tp))
ends    <- st_coordinates(line_r)[, 1:2]
x_lab   <- tibble(label = c("X", "X\u2032"), x = ends[c(1, nrow(ends)), 1], y = ends[c(1, nrow(ends)), 2])

ext <- st_bbox(lg_r) + c(-PAD_M, -PAD_M, PAD_M, PAD_M)
# fixed panel size: widen x or y so that the extent has the aspect HEIGHT_MM / WIDTH_MM
w <- ext[["xmax"]] - ext[["xmin"]]; h <- ext[["ymax"]] - ext[["ymin"]]
if (h / w < HEIGHT_MM / WIDTH_MM) {
  dh <- (w * HEIGHT_MM / WIDTH_MM - h) / 2; ext[["ymin"]] <- ext[["ymin"]] - dh; ext[["ymax"]] <- ext[["ymax"]] + dh
} else {
  dw <- (h * WIDTH_MM / HEIGHT_MM - w) / 2; ext[["xmin"]] <- ext[["xmin"]] - dw; ext[["xmax"]] <- ext[["xmax"]] + dw
}
# keep X and X' inside the panel (the profile runs beyond the outlines)
x_lab$x <- pmin(pmax(x_lab$x, ext["xmin"] + 0.01 * diff(ext[c("xmin", "xmax")])),
                ext["xmax"] - 0.03 * diff(ext[c("xmin", "xmax")]))

# ---- Background (rotated Esri imagery) -------------------------------------------
bg <- NULL
if (BASEMAP) bg <- tryCatch({
  # the panel extent in UTM (undo the rotation): rotated x = northing - cy,
  # rotated y = -(easting - cx)
  utm_box <- st_as_sfc(st_bbox(c(xmin = cx - ext[["ymax"]], xmax = cx - ext[["ymin"]],
                                 ymin = cy + ext[["xmin"]], ymax = cy + ext[["xmax"]]), crs = st_crs(lg)))
  r <- maptiles::get_tiles(st_buffer(utm_box, 1000), provider = "Esri.WorldImagery",
                           zoom = BASEMAP_ZOOM, crop = TRUE)
  r <- terra::project(r, st_crs(lg)$wkt, method = "bilinear")
  e <- terra::ext(r)
  r <- terra::flip(terra::t(r), direction = "horizontal")   # rotate 90 deg clockwise
  terra::crs(r) <- ""
  terra::ext(r) <- terra::ext(e$ymin - cy, e$ymax - cy, -(e$xmax - cx), -(e$xmin - cx))
  r <- terra::crop(r, terra::ext(ext[["xmin"]], ext[["xmax"]], ext[["ymin"]], ext[["ymax"]]))
  er <- terra::ext(r)
  arr <- terra::as.array(r)[, , 1:3] / 255
  arr[is.na(arr)] <- 1
  list(arr = arr, xmin = er$xmin, xmax = er$xmax, ymin = er$ymin, ymax = er$ymax)
}, error = function(e) { message("No background imagery: ", conditionMessage(e)); NULL })

# ---- Latitude / longitude labels inside the frame (as in the submitted figure) ----
# After the rotation, latitude increases to the right (top edge) and longitude
# changes from top to bottom (left edge, written vertically).
ll_c  <- st_coordinates(st_transform(st_sfc(st_point(c(cx, cy)), crs = st_crs(lg)), 4326))
corners <- st_transform(st_as_sfc(st_bbox(lg)), 4326) %>% st_bbox()
to_rot <- function(lon, lat) {
  m <- st_coordinates(st_transform(st_sfc(lapply(seq_along(lon), function(i) st_point(c(lon[i], lat[i]))),
                                          crs = 4326), st_crs(lg)))
  rot_xy(m[, 1], m[, 2])
}
lat_br <- pretty(c(corners[["ymin"]], corners[["ymax"]]), n = N_LAT)
lon_br <- pretty(c(corners[["xmin"]], corners[["xmax"]]), n = N_LON)
lat_pos <- as_tibble(to_rot(rep(ll_c[1], length(lat_br)), lat_br)) %>%
  mutate(label = sprintf("%.2f\u00b0N", lat_br)) %>% filter(x > ext[["xmin"]] + 0.05 * (ext[["xmax"]] - ext[["xmin"]]),
         x < ext[["xmax"]] - 0.05 * (ext[["xmax"]] - ext[["xmin"]]))
lon_pos <- as_tibble(to_rot(lon_br, rep(ll_c[2], length(lon_br)))) %>%
  mutate(label = sprintf("%.2f\u00b0W", abs(lon_br))) %>% filter(y > ext[["ymin"]] + 0.15 * (ext[["ymax"]] - ext[["ymin"]]),
         y < ext[["ymax"]] - 0.15 * (ext[["ymax"]] - ext[["ymin"]]))
tick <- 0.012 * (ext[["xmax"]] - ext[["xmin"]])
coord_labels <- list(
  annotate("segment", x = lat_pos$x, xend = lat_pos$x, y = ext[["ymax"]], yend = ext[["ymax"]] - tick,
           linewidth = 0.3, colour = COL_COORD),
  annotate("text", x = lat_pos$x, y = ext[["ymax"]] - 1.4 * tick, label = lat_pos$label,
           vjust = 1, size = FIG_PT / .pt, colour = COL_COORD),
  annotate("segment", x = ext[["xmin"]], xend = ext[["xmin"]] + tick, y = lon_pos$y, yend = lon_pos$y,
           linewidth = 0.3, colour = COL_COORD),
  annotate("text", x = ext[["xmin"]] + 1.4 * tick, y = lon_pos$y, label = lon_pos$label,
           angle = 90, vjust = 1, size = FIG_PT / .pt, colour = COL_COORD))

# Legend inside the panel; the syntax changed in ggplot2 3.5.0
LEGEND_INSIDE <- if (packageVersion("ggplot2") >= "3.5.0")
  theme(legend.position = "inside", legend.position.inside = c(0.5, 0.005)) else
  theme(legend.position = c(0.5, 0.005))

# ---- Plot -------------------------------------------------------------------------
lab <- function(i, txt, dx, dy, hjust = 0.5)
  list(annotate("segment", x = front$x[i] + dx * 0.75, y = front$y[i] + dy * 0.75,
                xend = front$x[i] + sign(dx) * TRI_SIZE_M * 1.2, yend = front$y[i] + sign(dy) * TRI_SIZE_M * 1.2,
                linewidth = 0.3, arrow = grid::arrow(length = grid::unit(1.2, "mm"))),
       annotate("text", x = front$x[i] + dx, y = front$y[i] + dy, label = txt,
                hjust = hjust, vjust = 0.5, size = FIG_PT / .pt, lineheight = 0.9))

span <- diff(ext[c("xmin", "xmax")])
p <- ggplot() +
  { if (!is.null(bg)) annotation_raster(bg$arr, bg$xmin, bg$xmax, bg$ymin, bg$ymax, interpolate = TRUE) } +
  geom_sf(data = lg_r, aes(fill = year), colour = "grey85", linewidth = 0.1, alpha = 0.75) +
  geom_sf(data = line_r, linewidth = 0.4, colour = "black") +
  geom_sf(data = tri, fill = tri_fill, colour = COL_FRONT, linewidth = 0.3) +
  coord_labels +
  geom_text(data = x_lab, aes(x, y, label = label), size = (FIG_PT + 2) / .pt,
            hjust = c(-0.4, 0), vjust = c(0.5, -0.6)) +
  lab(i_first, paste0("Ice front\nin ", floor(min(front$t))), dx = 0,  dy =  0.075 * span) +
  lab(i_tp,    sprintf("Ice front at\nTP (%.0f)", tp),        dx = 0,  dy =  0.075 * span) +
  lab(i_last,  paste0("Ice front\nin ", floor(max(front$t))), dx = 0,  dy = -0.10 * span) +
  # north arrow (north points to the right) and 500 m scale bar
  annotate("segment", x = ext["xmax"] - 0.07 * span, xend = ext["xmax"] - 0.02 * span,
           y = ext["ymax"] - 0.06 * span, yend = ext["ymax"] - 0.06 * span,
           linewidth = 0.4, arrow = grid::arrow(length = grid::unit(1.5, "mm"), type = "closed")) +
  annotate("text", x = ext["xmax"] - 0.085 * span, y = ext["ymax"] - 0.06 * span, label = "N",
           hjust = 1, size = FIG_PT / .pt) +
  annotate("segment", x = ext["xmin"] + 0.03 * span, xend = ext["xmin"] + 0.03 * span + 500,
           y = ext["ymin"] + 0.05 * span, yend = ext["ymin"] + 0.05 * span, linewidth = 0.8) +
  annotate("text", x = ext["xmin"] + 0.03 * span + 250, y = ext["ymin"] + 0.05 * span,
           label = "500 m", vjust = -0.6, size = FIG_PT / .pt) +
  scale_fill_viridis_c(name = "Year of j\u00f6kulhlaup", limits = c(1984, 2026),
                       breaks = c(1985, 1995, 2005, 2015, 2025),
                       guide = guide_colourbar(direction = "horizontal", title.position = "top",
                                               barwidth = grid::unit(40, "mm"),
                                               barheight = grid::unit(2.5, "mm"))) +
  coord_sf(xlim = ext[c("xmin", "xmax")], ylim = ext[c("ymin", "ymax")], expand = FALSE, datum = NA, clip = "on") +
  labs(x = NULL, y = NULL) +
  theme_paper() +
  LEGEND_INSIDE +
  theme(legend.justification = c(0.5, 0), legend.background = element_blank(),
        legend.title = element_text(hjust = 0.5),
        axis.text = element_blank(), axis.ticks = element_blank(),
        plot.margin = margin(0.5, 0.5, 0.5, 0.5, unit = "mm"))

save_fig(p, "figure3f", width = WIDTH_MM, height = HEIGHT_MM)
saveRDS(p, file.path(DIRS$figures, "figure3_panel_f.RDS"))   # for 16_figure3.R
message("Figure 3f: TP ", round(tp, 1), "; ice front at TP drawn for the outline of ", round(front$t[i_tp], 1))
