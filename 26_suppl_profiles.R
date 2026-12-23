## =============================================================================
## Supplementary Figure 2: ice-front and upstream-end positions for every lake
## (one A4 page per lake), redrawn from the caches of 07a
## (results/ice_front/lakes/<lake>.RDS; nothing is refitted). Same layout as the
## profile figures of 07a, with the terms of the manuscript (ice front, upstream end,
## turning point, m yr-1) and region in the title. Lakes in the order of the regions.
##   map: lake outlines coloured by year, centreline X-X', ice front and upstream end
##   middle: displacement of both along the centreline with the segment trends
##   bottom: extent of the lake along the centreline per jokulhlaup ("barcode")
## Output: figures/supplementary_figure_2.pdf. Needs internet for the basemap
## (PROFILE_BASEMAP in 00_config.R).
## =============================================================================
if (!exists("SF_TEST")) source("00_config.R")
suppressPackageStartupMessages({ library(sf); library(patchwork) })

regions <- readRDS(file.path(DIRS$results, "base", "count_stats.RDS")) %>%
  transmute(glacier_and_lake, region = continent_of(Major_RGI_Region))
TITLE_FUN <- function(x) paste0(x, " (", regions$region[match(x, regions$glacier_and_lake)], ")")

disp_label <- function(r) if (is.null(r)) NULL else
  sprintf("%s%s (%d\u2013%d): %s m [%s, %s]; %s m yr<sup>\u22121</sup> [%s, %s]",
          if (r$series == "front") "Ice front" else "Upstream end",
          if (r$segment == "full") "" else if (r$segment == "pre") ", before turning point" else ", after turning point",
          r$year_from, r$year_to,
          num(r$total_displacement_m), num(r$total_disp_lower_m), num(r$total_disp_upper_m),
          num(r$rate_m_per_yr), num(r$rate_lower_m_per_yr), num(r$rate_upper_m_per_yr))
num <- function(v) sub("^-", "\u2212", sprintf("%.0f", v))

# Esri World Imagery; where the highest zoom only has grey "no data" tiles, the next
# lower zoom is tried (share of flat grey pixels > 10%)
grey_share <- function(r) {
  v <- terra::values(r, mat = TRUE); v <- v[stats::complete.cases(v), 1:3, drop = FALSE]
  flat <- pmax(v[, 1], v[, 2], v[, 3]) - pmin(v[, 1], v[, 2], v[, 3]) <= 3
  mean(flat & v[, 1] > 90 & v[, 1] < 215)
}
get_basemap <- function(area, zooms = 15:12) {
  for (z in zooms) {
    r <- tryCatch(maptiles::get_tiles(area, provider = "Esri.WorldImagery", zoom = z, crop = TRUE),
                  error = function(e) NULL)
    if (!is.null(r) && grey_share(r) <= 0.1) return(r)
  }
  r
}

plot_profile <- function(x, lg, line, obs, back_utm, front_utm, fits, stats, bp) {
  ends <- st_coordinates(line)[c(1, nrow(st_coordinates(line))), 1:2]
  lab  <- st_sf(label = c("X", "X'"), geometry = st_sfc(st_point(ends[1, ]), st_point(ends[2, ]), crs = st_crs(lg)))
  pts  <- st_sf(type = rep(c("Back", "Front"), each = nrow(obs)),
                geometry = st_sfc(lapply(seq_len(2 * nrow(obs)), function(i)
                  st_point(rbind(back_utm, front_utm)[i, ])), crs = st_crs(lg)))
  cols_bf <- c(Back = "#E69F00", Front = "#0072B2")
  present <- TREND_LEVELS[TREND_LEVELS %in% as.character(obs$col_class)]
  yrs <- range(lg$Image_date_before_dec)
  # map extent: lake outlines, centreline (incl. X, X') and all positions, plus a 5% margin;
  # the satellite image is fetched for a larger box and the panel is cut to the extent,
  # so the image fills the whole panel (no white corners after reprojection)
  bb <- st_bbox(c(st_geometry(lg), st_geometry(line), st_geometry(pts)))
  pad <- 0.05 * max(bb["xmax"] - bb["xmin"], bb["ymax"] - bb["ymin"])
  bb <- bb + c(-pad, -pad, pad, pad)
  big <- st_as_sfc(bb + c(-2, -2, 2, 2) * pad, crs = st_crs(lg))
  bb_ll <- st_bbox(st_transform(st_as_sfc(bb, crs = st_crs(lg)), 4326))
  lon_breaks <- pretty(c(bb_ll["xmin"], bb_ll["xmax"]), n = 2)   # few longitude labels: no overlap
  basemap <- if (PROFILE_BASEMAP) get_basemap(big) else NULL
  p_map <- ggplot() +
    { if (!is.null(basemap)) tidyterra::geom_spatraster_rgb(data = basemap) } +
    geom_sf(data = mutate(lg, yr = Image_date_before_dec), aes(fill = yr), colour = "grey55", alpha = 0.5) +
    geom_sf(data = line, linewidth = 0.3) +
    geom_sf(data = pts, aes(shape = type, colour = type), size = 2, stroke = 0.5) +
    geom_sf_text(data = lab, aes(label = label), size = FIG_PT / .pt) +
    scale_shape_manual(values = c(Back = 24, Front = 25), labels = c(Back = "Upstream end", Front = "Ice front"),
                       name = "Position along profile") +
    scale_colour_manual(values = cols_bf, labels = c(Back = "Upstream end", Front = "Ice front"),
                        name = "Position along profile") +
    scale_fill_viridis_c(name = "Year of j\u00f6kulhlaup", limits = yrs,
                         breaks = scales::breaks_pretty(4)(yrs),
                         guide = guide_colourbar(barheight = grid::unit(25, "mm"), barwidth = grid::unit(3, "mm"))) +
    scale_x_continuous(breaks = lon_breaks) + coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")], expand = FALSE) + labs(x = NULL, y = NULL)

  ribbons <- function(series, colour) lapply(names(fits)[startsWith(names(fits), series)], function(k) {
    f <- fits[[k]]; if (is.null(f)) return(NULL)
    list(geom_ribbon(data = f$plot_df, aes(x = x, ymin = lower, ymax = upper), fill = f$ribbon, alpha = 0.25,
                     inherit.aes = FALSE),
         geom_line(data = f$plot_df, aes(x = x, y = estimate), colour = colour, linewidth = 0.6, inherit.aes = FALSE))
  })
  title <- paste(na.omit(sapply(split(stats, seq_len(nrow(stats))), disp_label)), collapse = "<br>")
  p_disp <- ggplot(obs, aes(t)) +
    { if (!is.na(bp)) geom_vline(xintercept = bp, linetype = "dashed", linewidth = 0.4) } +
    ribbons("front", cols_bf["Front"]) + ribbons("back", cols_bf["Back"]) +
    geom_line(aes(y = rel_front), colour = cols_bf["Front"], linewidth = 0.3) +
    geom_point(aes(y = rel_front, size = area_km2, fill = col_class), shape = 25, colour = cols_bf["Front"]) +
    geom_line(aes(y = rel_back), colour = cols_bf["Back"], linewidth = 0.3) +
    geom_point(aes(y = rel_back, size = area_km2, fill = col_class), shape = 24, colour = cols_bf["Back"]) +
    scale_fill_manual(values = TREND_COLS, labels = TREND_LABS, limits = present, name = "Trend in lake area",
                      guide = guide_legend(override.aes = list(shape = 22, size = 3, colour = "grey30"), order = 3)) +
    scale_size(range = c(0.5, 3), name = "Pre-j\u00f6kulhlaup lake area [km\u00b2]",
               guide = guide_legend(override.aes = list(shape = 24, fill = "grey70", colour = "grey30"), order = 4)) +
    labs(x = "Year", y = "Displacement along the centreline [m]\n(relative to the first observation)", subtitle = title)

  rng <- range(c(obs$back_d, obs$front_d)); y_ann <- max(obs$t) + 1
  p_bar <- ggplot(obs) +
    geom_segment(aes(x = back_d, xend = front_d, y = t, yend = t, colour = col_class), linewidth = 0.5,
                 show.legend = FALSE) +
    { if (!is.na(bp)) geom_hline(yintercept = bp, linetype = "dashed", linewidth = 0.4) } +
    annotate("text", x = rng, y = y_ann, label = c("X", "X'"), hjust = c(1.2, -0.2)) +
    scale_colour_manual(values = TREND_COLS, limits = present) + scale_y_reverse(name = "Year") +
    scale_x_continuous(name = "Distance along the centreline from X [m]")

  tg <- function(p, l) p + labs(tag = l)
  p <- tg(p_map, "a") + tg(p_disp, "b") + tg(p_bar, "c") + guide_area() +
    plot_layout(design = "AA\nBD\nCD", heights = c(2, 1, 1), widths = c(4, 1), guides = "collect") +
    plot_annotation(title = TITLE_FUN(x)) &
    theme_paper(legend = "right") &
    theme(legend.box = "vertical", legend.justification = c(0, 0.5), legend.direction = "vertical",
          plot.subtitle = ggtext::element_markdown(size = FIG_PT, lineheight = 1.1),
          plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"))
  p
}


files <- list.files(file.path(DIRS$front, "lakes"), pattern = "\\.RDS$", full.names = TRUE)
caches <- lapply(files, readRDS)
lk <- sapply(caches, function(cc) cc$plot$x)
keep <- lk %in% regions$glacier_and_lake                 # lakes of the current analysis only
ord <- order(match(as.character(regions$region[match(lk, regions$glacier_and_lake)]), CONTINENT_LEVELS), lk)
ord <- ord[keep[ord]]
if (exists("SF_N")) ord <- head(ord, SF_N)                # test: first SF_N lakes only

out <- file.path(DIRS$figures, "supplementary_figure_2.pdf")
cairo_pdf(out, width = 210 / 25.4, height = 297 / 25.4, onefile = TRUE, family = FIG_FONT)
for (k in seq_along(ord)) {
  cc <- caches[[ord[k]]]
  message(k, "/", length(ord), ": ", cc$plot$x)
  print(tryCatch(do.call(plot_profile, cc$plot), error = function(e) {
    message("  failed: ", conditionMessage(e))
    ggplot() + annotate("text", x = 0, y = 0, label = paste(cc$plot$x, "\nfailed:", conditionMessage(e))) + theme_void()
  }))
}
invisible(dev.off())
message("Written: ", out, " (", length(ord), " lakes)")
