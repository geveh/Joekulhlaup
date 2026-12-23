################################################################################
## 07a_ice_front.R -- position of the ice-dam front and of the lake inlet
## First part of the former displacment.R.
##
## For every lake with mapped outlines:
##  1. Intersect each pre-jokulhlaup outline with the lake's centreline (transect
##     from X, upstream, to X', across the ice dam). Along the transect:
##       back  = upstream end of the lake (inlet),
##       front = downstream end = ice-dam front.
##  2. Displacement of front and back relative to the first observation, and a
##     robust Bayesian linear trend (Student-t) per trend segment of lake area
##     (same segments as Fig. 2, from 04): erosion / migration rate in m/yr.
##  3. One profile figure per lake: map, displacement, "barcode" of the lake extent.
## Also writes the points DOWNSTREAM_OFFSETS m beyond the front. Ice velocities at
## these points are sampled from ITS_LIVE in QGIS (manual step, see README); this is
## only needed again if lakes or outlines are added.
##
## Inputs : data/lakes_analysis_SF.RDS (01), results/base/area_stats.RDS (04),
##          TRANSECT_FILE
## Outputs: results/ice_front/front_coords.RDS   front/back/downstream positions per outline
##          results/ice_front/erosion_draws.RDS  posterior draws of the displacement per segment
##          results/ice_front/disp_stats.RDS     rates per segment (median and 95% interval)
##          results/ice_front/07a_problems.csv   lakes that failed or need checking
##          data/dam_front_points/<region>.gpkg  points for the ITS_LIVE sampling
##          figures/lake_profiles/<lake>.pdf (ED 2 is drawn by 19_ed_front_vs_back.R)
##
## Changes compared with displacment.R:
##  - lake set, outlines and UTM zone from 01 (lakes with outlines only; n622 excluded);
##  - segments and trend classes from the new model selection (trend_segments());
##  - if several transects touch a lake, the one crossing most outlines is used
##    (before, all were merged into one line, giving wrong distances) -> reported;
##  - Stan model compiled once and reused (before: compiled for every fit);
##  - segments with fewer than 3 outlines are not fitted;
##  - figures: Arial 7 pt, trend colours from 00_config.R.
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))
suppressPackageStartupMessages({ library(lwgeom); library(patchwork) })
sf_use_s2(FALSE)
invisible(lapply(DIRS[c("front", "front_pts", "profiles")], dir.create, recursive = TRUE, showWarnings = FALSE))

lakes_sf  <- readRDS(file.path(DIRS$data, "lakes_analysis_SF.RDS"))
seg_all   <- trend_segments(readRDS(file.path(DIRS$results, "base", "area_stats.RDS")))
transects <- st_read(TRANSECT_FILE, quiet = TRUE)

uni_lakes <- lakes_sf %>%
  filter(!st_is_empty(geometry), glacier_and_lake %in% seg_all$glacier_and_lake,
         !glacier_and_lake %in% FRONT_EXCLUDE) %>%
  pull(glacier_and_lake) %>% unique() %>% sort()
message(length(uni_lakes), " lakes with mapped outlines")

# ---- Stan model: compiled once in the main process ------------------------------
disp_prior <- prior(student_t(3, 0, 2.5), class = "Intercept") +
  prior(student_t(3, 0, 2.5), class = "b") +
  prior(student_t(3, 0, 2.5), class = "sigma")
tmpl_file <- file.path(REV_DIR, "templates", "disp_linear.rds")
if (!file.exists(tmpl_file)) {
  dir.create(dirname(tmpl_file), showWarnings = FALSE)
  saveRDS(brm(y_scale ~ x_scale, data = data.frame(x_scale = c(-1, 0, 1), y_scale = c(-1, 0, 1)),
              family = student(), prior = disp_prior, chains = 0), tmpl_file)
}

# ---- Geometry helpers -------------------------------------------------------------

# Distance of a point along a polyline (projection onto the nearest segment)
dist_along_line <- function(pt, line_coords, cum_dist) {
  p <- st_coordinates(pt)[1, 1:2]
  n <- nrow(line_coords) - 1L
  dx <- line_coords[2:(n + 1), 1] - line_coords[1:n, 1]
  dy <- line_coords[2:(n + 1), 2] - line_coords[1:n, 2]
  len2 <- dx^2 + dy^2
  t <- pmax(0, pmin(1, ((p[1] - line_coords[1:n, 1]) * dx + (p[2] - line_coords[1:n, 2]) * dy) / len2))
  sq <- (p[1] - (line_coords[1:n, 1] + t * dx))^2 + (p[2] - (line_coords[1:n, 2] + t * dy))^2
  i <- which.min(sq)
  cum_dist[i] + t[i] * sqrt(len2[i])
}

# Point at a given distance along a polyline
point_at <- function(d, line_coords, cum_dist) {
  i <- min(findInterval(d, cum_dist, rightmost.closed = TRUE), nrow(line_coords) - 1L)
  f <- (d - cum_dist[i]) / (cum_dist[i + 1] - cum_dist[i])
  line_coords[i, 1:2] + f * (line_coords[i + 1, 1:2] - line_coords[i, 1:2])
}

# Transect of a lake: the one crossing most outlines (ties: longest overlap)
pick_transect <- function(lg) {
  tr <- st_transform(transects, st_crs(lg))
  hits <- st_intersects(tr, lg)
  n <- lengths(hits)
  if (max(n) == 0) stop("no transect crosses the outlines")
  cand <- which(n == max(n))
  if (length(cand) > 1) {
    len <- sapply(cand, function(i) sum(st_length(st_intersection(st_geometry(tr[i, ]), st_union(lg)))))
    cand <- cand[which.max(len)]
  }
  line <- st_union(st_geometry(tr[cand, ]))
  if (st_geometry_type(line) == "MULTILINESTRING") line <- st_line_merge(line)
  if (!st_geometry_type(line) %in% "LINESTRING") stop("transect is not a single line")
  list(line = line, n_candidates = sum(n > 0))
}

# ---- Displacement trend of one series in one segment ------------------------------
standardise <- function(v) list(scaled = (v - mean(v)) / sd(v), mean = mean(v), sd = sd(v))

fit_segment <- function(t, y, grid, x_mean, x_sd) {
  if (length(y) < 3 || sd(y) == 0) return(NULL)
  ys <- standardise(y)
  fit <- update(get_disp_template(), newdata = data.frame(x_scale = (t - x_mean) / x_sd, y_scale = ys$scaled),
                recompile = FALSE, iter = MCMC_DISP$iter, warmup = MCMC_DISP$warmup,
                chains = MCMC_DISP$chains, cores = 1, seed = MCMC_DISP$seed, refresh = 0,
                control = list(adapt_delta = 0.95, max_treedepth = 12))
  ev <- posterior_epred(fit, newdata = data.frame(x_scale = (grid - x_mean) / x_sd)) * ys$sd + ys$mean
  b <- posterior_summary(fit, variable = "b_x_scale")
  list(plot_df = tibble(x = grid, estimate = apply(ev, 2, median),
                        lower = apply(ev, 2, quantile, 0.025), upper = apply(ev, 2, quantile, 0.975)),
       post_diff = ev[, ncol(ev)] - ev[, 1],      # displacement over the segment (m)
       ribbon = if (b[, "Q2.5"] > 0) "cyan" else if (b[, "Q97.5"] < 0) "darkorange" else "grey85")
}
get_disp_template <- function() {
  if (!exists(".DISP_TMPL", envir = globalenv())) assign(".DISP_TMPL", readRDS(tmpl_file), envir = globalenv())
  get(".DISP_TMPL", envir = globalenv())
}

disp_row <- function(f, series, seg, lake) {
  if (is.null(f)) return(NULL)
  q <- quantile(f$post_diff, c(0.025, 0.5, 0.975))
  per <- seg$t1 - seg$t0
  tibble(glacier_and_lake = lake, series = series, segment = seg$segment, trend_lake_area = seg$trend,
         year_from = floor(seg$t0), year_to = ceiling(seg$t1), obs_period_yr = per,
         total_displacement_m = unname(q[2]), total_disp_lower_m = unname(q[1]), total_disp_upper_m = unname(q[3]),
         rate_m_per_yr = unname(q[2]) / per, rate_lower_m_per_yr = unname(q[1]) / per,
         rate_upper_m_per_yr = unname(q[3]) / per)
}
disp_label <- function(r) if (is.null(r)) NULL else
  sprintf("%s%s (%d\u2013%d): %.0f m [%.0f, %.0f] | %.0f m/yr [%.0f, %.0f]",
          if (r$series == "front") "Front erosion" else "Back migration",
          if (r$segment == "full") "" else paste0(" (", r$segment, "-bp)"), r$year_from, r$year_to,
          r$total_displacement_m, r$total_disp_lower_m, r$total_disp_upper_m,
          r$rate_m_per_yr, r$rate_lower_m_per_yr, r$rate_upper_m_per_yr)

# ---- One lake ------------------------------------------------------------------------
process_lake <- function(x) {
  lg <- lakes_sf %>% filter(glacier_and_lake == x, !st_is_empty(geometry)) %>% arrange(Image_date_before_dec)
  lg <- st_transform(lg, as.integer(lg$utm_epsg[1])) %>% st_make_valid()
  tr <- pick_transect(lg)
  # Cache: positions and fits are reused if outlines, transect, segments and MCMC
  # settings are unchanged, so the figures can be redrawn quickly.
  cache <- file.path(DIRS$front, "lakes", paste0(lake_file_id(x), ".RDS"))
  sig <- rlang::hash(list(st_as_binary(st_geometry(lg)), st_as_binary(tr$line),
                          seg_all[seg_all$glacier_and_lake == x, c("segment", "t0", "t1", "trend")], MCMC_DISP))
  if (file.exists(cache)) {
    cc <- readRDS(cache)
    if (identical(cc$sig, sig)) { do.call(plot_profile, cc$plot); return(cc$result) }
  }
  line_coords <- st_coordinates(tr$line)[, 1:2]
  cum_dist <- c(0, cumsum(sqrt(rowSums(diff(line_coords)^2))))
  total_len <- tail(cum_dist, 1)

  # 1. back and front position for every outline
  pos <- lapply(seq_len(nrow(lg)), function(j) {
    ints <- try(st_intersection(st_geometry(lg[j, ]), tr$line), silent = TRUE)
    if (inherits(ints, "try-error") || length(ints) == 0 || all(st_is_empty(ints))) return(NULL)
    pts <- try(st_cast(st_boundary(ints), "POINT"), silent = TRUE)
    if (inherits(pts, "try-error") || length(pts) < 2) return(NULL)
    d <- sapply(seq_along(pts), function(k) dist_along_line(pts[k], line_coords, cum_dist))
    tibble(j = j, back_d = min(d), front_d = max(d))
  }) %>% bind_rows()
  if (nrow(pos) < 3) stop("fewer than 3 outlines cross the transect")

  obs <- lg[pos$j, ] %>%
    st_drop_geometry() %>%
    transmute(t = Image_date_before_dec, year = as.integer(substr(Image_date_before, 1, 4)),
              area_km2 = Lake_area_before_UTM / 1e6) %>%
    bind_cols(pos %>% select(-j)) %>%
    mutate(rel_front = front_d - first(front_d), rel_back = back_d - first(back_d),
           col_class = factor(trend_at(seg_all, x, t), levels = TREND_LEVELS))

  # Coordinates (UTM and WGS84) of back, front and downstream points
  xy <- function(d) t(sapply(d, point_at, line_coords = line_coords, cum_dist = cum_dist))
  to_wgs <- function(m) st_coordinates(st_transform(st_sfc(lapply(seq_len(nrow(m)), function(i) st_point(m[i, ])),
                                                             crs = st_crs(lg)), 4326))
  back_utm <- xy(obs$back_d); front_utm <- xy(obs$front_d)
  back_w <- to_wgs(back_utm); front_w <- to_wgs(front_utm)
  coords <- obs %>% transmute(glacier_and_lake = x, year, t, col_class = as.character(col_class),
                              back_x_wgs84 = back_w[, 1], back_y_wgs84 = back_w[, 2], back_cum_dist_m = back_d,
                              front_x_wgs84 = front_w[, 1], front_y_wgs84 = front_w[, 2], front_cum_dist_m = front_d)
  for (o in DOWNSTREAM_OFFSETS) {
    dd <- pmin(obs$front_d + o, total_len)
    w <- to_wgs(xy(dd))
    coords[[paste0("ds", o, "_x_wgs84")]] <- w[, 1]
    coords[[paste0("ds", o, "_y_wgs84")]] <- w[, 2]
    coords[[paste0("ds", o, "_cum_dist_m")]] <- dd
  }

  # 2. displacement trends per segment
  x_mean <- mean(obs$t); x_sd <- sd(obs$t)
  grid <- seq(min(obs$t), max(obs$t), length.out = 100)
  segs <- seg_all %>% filter(glacier_and_lake == x)
  bp <- segs$bp_year[1]
  if (!is.na(bp) && (bp <= min(obs$t) || bp >= max(obs$t))) {   # breakpoint outside the mapped outlines
    segs <- tibble(glacier_and_lake = x, segment = "full", t0 = min(obs$t), t1 = max(obs$t),
                   bp_year = NA_real_, trend = names(which.max(table(obs$col_class))))
    bp <- NA_real_
  }
  segs <- segs %>% mutate(t0 = pmax(t0, min(obs$t)), t1 = pmin(t1, max(obs$t)))
  fits <- list(); rows <- list(); draws <- list()
  for (k in seq_len(nrow(segs))) {
    s <- segs[k, ]
    in_s <- switch(s$segment, full = rep(TRUE, nrow(obs)), pre = obs$t < bp, post = obs$t > bp)
    g <- switch(s$segment, full = grid, pre = grid[grid < bp], post = grid[grid >= bp])
    for (series in c("front", "back")) {
      y <- if (series == "front") obs$rel_front else obs$rel_back
      f <- fit_segment(obs$t[in_s], y[in_s], g, x_mean, x_sd)
      key <- paste(series, s$segment, sep = "_")
      fits[[key]] <- f
      rows[[key]] <- disp_row(f, series, s, x)
      if (!is.null(f)) draws[[key]] <- tibble(glacier_and_lake = x,
        series = if (s$segment == "full") series else key, segment = s$segment,
        post_diff = f$post_diff, obs_period = s$t1 - s$t0, trend_lake_area = s$trend)
    }
  }
  stats <- bind_rows(rows)

  # 3. profile figure
  plot_args <- list(x = x, lg = lg, line = tr$line, obs = obs, back_utm = back_utm, front_utm = front_utm,
                    fits = lapply(fits, function(f) if (is.null(f)) NULL else f[c("plot_df", "ribbon")]),
                    stats = stats, bp = bp)
  do.call(plot_profile, plot_args)

  result <- list(front_coords = coords, erosion = bind_rows(draws), stats = stats,
                 note = if (tr$n_candidates > 1) paste(tr$n_candidates, "transects touch the lake; used the one crossing most outlines") else NA_character_)
  dir.create(dirname(cache), showWarnings = FALSE)
  saveRDS(list(sig = sig, plot = plot_args, result = result), cache)
  result
}

# ---- Profile figure of one lake ------------------------------------------------------
# A4 portrait. Upper half: map; lower half: displacement and barcode, legends on the
# right. Legends only list classes that occur in the figure.
plot_profile <- function(x, lg, line, obs, back_utm, front_utm, fits, stats, bp) {
  ends <- st_coordinates(line)[c(1, nrow(st_coordinates(line))), 1:2]
  lab  <- st_sf(label = c("X", "X'"), geometry = st_sfc(st_point(ends[1, ]), st_point(ends[2, ]), crs = st_crs(lg)))
  pts  <- st_sf(type = rep(c("Back", "Front"), each = nrow(obs)),
                geometry = st_sfc(lapply(seq_len(2 * nrow(obs)), function(i)
                  st_point(rbind(back_utm, front_utm)[i, ])), crs = st_crs(lg)))
  cols_bf <- c(Back = "#E69F00", Front = "#0072B2")
  present <- TREND_LEVELS[TREND_LEVELS %in% as.character(obs$col_class)]
  yrs <- range(lg$Image_date_before_dec)
  bb_ll <- st_bbox(st_transform(lg, 4326))
  lon_breaks <- pretty(c(bb_ll["xmin"], bb_ll["xmax"]), n = 2)   # few longitude labels: no overlap

  basemap <- if (PROFILE_BASEMAP) tryCatch(maptiles::get_tiles(lg, provider = "Esri.WorldImagery", zoom = 15),
                                           error = function(e) NULL) else NULL
  p_map <- ggplot() +
    { if (!is.null(basemap)) tidyterra::geom_spatraster_rgb(data = basemap) } +
    geom_sf(data = mutate(lg, yr = Image_date_before_dec), aes(fill = yr), colour = "grey55", alpha = 0.5) +
    geom_sf(data = line, linewidth = 0.3) +
    geom_sf(data = pts, aes(shape = type, colour = type), size = 2, stroke = 0.5) +
    geom_sf_text(data = lab, aes(label = label), size = FIG_PT / .pt) +
    scale_shape_manual(values = c(Back = 24, Front = 25), labels = c(Back = "Upstream end (inlet)", Front = "Ice-dam front"),
                       name = "Position along profile") +
    scale_colour_manual(values = cols_bf, labels = c(Back = "Upstream end (inlet)", Front = "Ice-dam front"),
                        name = "Position along profile") +
    scale_fill_viridis_c(name = "Year of j\u00f6kulhlaup", limits = yrs,
                         breaks = scales::breaks_pretty(4)(yrs),
                         guide = guide_colourbar(barheight = grid::unit(25, "mm"), barwidth = grid::unit(3, "mm"))) +
    scale_x_continuous(breaks = lon_breaks) + coord_sf(expand = FALSE) + labs(x = NULL, y = NULL)

  ribbons <- function(series, colour) lapply(names(fits)[startsWith(names(fits), series)], function(k) {
    f <- fits[[k]]; if (is.null(f)) return(NULL)
    list(geom_ribbon(data = f$plot_df, aes(x = x, ymin = lower, ymax = upper), fill = f$ribbon, alpha = 0.25,
                     inherit.aes = FALSE),
         geom_line(data = f$plot_df, aes(x = x, y = estimate), colour = colour, linewidth = 0.6, inherit.aes = FALSE))
  })
  title <- paste(na.omit(sapply(split(stats, seq_len(nrow(stats))), disp_label)), collapse = "\n")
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
    labs(x = "Year", y = "Relative displacement [m]\n(from first observation)", subtitle = title)

  rng <- range(c(obs$back_d, obs$front_d)); y_ann <- max(obs$t) + 1
  p_bar <- ggplot(obs) +
    geom_segment(aes(x = back_d, xend = front_d, y = t, yend = t, colour = col_class), linewidth = 0.5,
                 show.legend = FALSE) +
    { if (!is.na(bp)) geom_hline(yintercept = bp, linetype = "dashed", linewidth = 0.4) } +
    annotate("text", x = rng, y = y_ann, label = c("X", "X'"), hjust = c(1.2, -0.2)) +
    scale_colour_manual(values = TREND_COLS, limits = present) + scale_y_reverse(name = "Year") +
    scale_x_continuous(name = "Distance along transect [m]")

  p <- p_map + p_disp + p_bar + guide_area() +
    plot_layout(design = "AA\nBD\nCD", heights = c(2, 1, 1), widths = c(4, 1), guides = "collect") +
    plot_annotation(title = x) &
    theme_paper(legend = "right") &
    theme(legend.box = "vertical", legend.justification = c(0, 0.5), legend.direction = "vertical",
          plot.subtitle = element_text(size = FIG_PT, lineheight = 1.1))
  ggsave(file.path(DIRS$profiles, paste0(lake_file_id(x), ".pdf")), p, width = 210, height = 297, units = "mm",
         device = cairo_pdf, family = FIG_FONT)
}

# ---- Run in parallel ---------------------------------------------------------------
cl <- makeCluster(min(N_WORKERS_SELECT, length(uni_lakes)), outfile = file.path(REV_DIR, "worker_log.txt"))
invisible(clusterEvalQ(cl, {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
  suppressPackageStartupMessages({ library(lwgeom); library(patchwork) })
  sf_use_s2(FALSE)
  NULL
}))
clusterExport(cl, c("lakes_sf", "seg_all", "transects", "tmpl_file", "dist_along_line", "point_at",
                    "pick_transect", "standardise", "fit_segment", "get_disp_template", "disp_row",
                    "disp_label", "process_lake", "plot_profile"))
res <- parLapplyLB(cl, uni_lakes, function(x)
  tryCatch(process_lake(x), error = function(e) list(error = conditionMessage(e))))
stopCluster(cl)
names(res) <- uni_lakes

problems <- bind_rows(
  tibble(glacier_and_lake = uni_lakes, problem = sapply(res, function(r) if (is.null(r$error)) NA_character_ else r$error)),
  tibble(glacier_and_lake = uni_lakes, problem = sapply(res, function(r) if (is.null(r$note)) NA_character_ else r$note))) %>%
  filter(!is.na(problem))
write_csv(problems, file.path(DIRS$front, "07a_problems.csv"))
if (nrow(problems)) { message("Check (results/ice_front/07a_problems.csv):"); print(problems, n = Inf) }

ok <- res[sapply(res, function(r) is.null(r$error))]
if (length(ok) == 0) stop("No lake could be processed, see results/ice_front/07a_problems.csv")
front_coords  <- bind_rows(lapply(ok, `[[`, "front_coords"))
erosion_draws <- bind_rows(lapply(ok, `[[`, "erosion"))
disp_stats    <- bind_rows(lapply(ok, `[[`, "stats"))
saveRDS(front_coords,  file.path(DIRS$front, "front_coords.RDS"))
saveRDS(erosion_draws, file.path(DIRS$front, "erosion_draws.RDS"))
saveRDS(disp_stats,    file.path(DIRS$front, "disp_stats.RDS"))
message(length(ok), " of ", length(uni_lakes), " lakes processed")

# ---- Downstream points for the ITS_LIVE sampling (same format as before) -------------
front_coords %>%
  mutate(rgi_region = str_extract(glacier_and_lake, "RGI60-\\d{2}")) %>%
  select(glacier_and_lake, year, col_class, rgi_region, matches("^ds\\d+_")) %>%
  pivot_longer(matches("^ds\\d+_"), names_to = c("location", ".value"),
               names_pattern = "(ds\\d+)_(x|y|cum_dist_m)(?:_wgs84)?$") %>%
  st_as_sf(coords = c("x", "y"), crs = 4326) %>%
  split(.$rgi_region) %>%
  iwalk(function(d, region) st_write(d, file.path(DIRS$front_pts, paste0(region, ".gpkg")),
                                     delete_dsn = TRUE, quiet = TRUE))

# The figure front vs back displacement rate (Extended Data Fig. 2) is drawn by
# 19_ed_front_vs_back.R from disp_stats.RDS.
