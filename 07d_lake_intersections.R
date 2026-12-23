################################################################################
## 07d_lake_intersections.R -- where did the lake gain and lose area?
## Writes, per lake and trend segment, the symmetric difference between the
## outline at the start and at the end of the segment (one polygon per piece) for
## classification by hand. Part of the former displacment.R.
##
## Manual step afterwards: open each file in QGIS and fill the column "loss":
##   g = area gained by ice-front erosion (lake extends into the former ice dam)
##   l = area lost by lowering of the lake level (shoreline retreats upstream)
## then run 07e_gain_loss.R.
##
## Files that already exist are NOT overwritten (your classification is kept),
## unless the segment changed (other start/end outline, e.g. after a new model
## selection): then the old file is moved to lake_intersections/_outdated/ and a new
## one is written. Files of segments that no longer exist are moved there too.
##
## Inputs : data/lakes_analysis_SF.RDS (01), results/base/area_stats.RDS (04)
## Output : lake_intersections/<lake>_<int|noint>_<segment>.gpkg (UTM projection)
##   int   = the two outlines overlap -> symmetric difference
##   noint = they do not overlap      -> both outlines
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))
sf_use_s2(FALSE)
outdated <- file.path(DIRS$intersect, "_outdated")
dir.create(outdated, recursive = TRUE, showWarnings = FALSE)

lakes_sf <- readRDS(file.path(DIRS$data, "lakes_analysis_SF.RDS")) %>% filter(!st_is_empty(geometry))
seg_all  <- trend_segments(readRDS(file.path(DIRS$results, "base", "area_stats.RDS"))) %>%
  filter(glacier_and_lake %in% lakes_sf$glacier_and_lake, !glacier_and_lake %in% FRONT_EXCLUDE)

# Outline closest in time to t
closest <- function(d, t) d[which.min(abs(d$Image_date_before_dec - t)), ]

pieces <- function(a, b) {
  ga <- st_geometry(a); gb <- st_geometry(b)
  if (st_intersects(ga, gb, sparse = FALSE)[1, 1]) {
    g <- st_sym_difference(st_union(ga), st_union(gb)); type <- "int"
  } else {
    g <- c(st_union(ga), st_union(gb)); type <- "noint"
  }
  g <- suppressWarnings(st_collection_extract(st_make_valid(g), "POLYGON")) %>% st_cast("POLYGON")
  list(geometry = g[as.numeric(st_area(g)) > 0], type = type)
}

written <- kept <- 0; expected <- character(0)
for (i in seq_len(nrow(seg_all))) {
  s <- seg_all[i, ]
  d <- lakes_sf %>% filter(glacier_and_lake == s$glacier_and_lake) %>% arrange(Image_date_before_dec)
  d <- st_transform(d, as.integer(d$utm_epsg[1])) %>% st_make_valid()
  a <- closest(d, s$t0); b <- closest(d, s$t1)
  if (a$Image_date_before_dec == b$Image_date_before_dec) {
    message("Skipped (same outline at start and end): ", s$glacier_and_lake, " ", s$segment); next
  }
  pc <- pieces(a, b)
  stem <- paste0(gsub("[-.:]", "_", s$RGI_Glacier_Id), "_", s$Lake)
  f <- file.path(DIRS$intersect, paste0(stem, "_", pc$type, "_", s$segment, ".gpkg"))
  expected <- c(expected, basename(f))
  out <- st_sf(glacier_and_lake = s$glacier_and_lake, segment = s$segment, trend = s$trend,
               date_from = a$Image_date_before, date_to = b$Image_date_before,
               utm_epsg = as.integer(d$utm_epsg[1]), loss = NA_character_, geometry = pc$geometry)
  if (file.exists(f)) {
    old <- st_read(f, quiet = TRUE)
    same <- all(c("date_from", "date_to") %in% names(old)) &&
      identical(as.character(old$date_from[1]), as.character(out$date_from[1])) &&
      identical(as.character(old$date_to[1]), as.character(out$date_to[1]))
    if (same) { kept <- kept + 1; next }
    file.rename(f, file.path(outdated, basename(f)))
  }
  st_write(out, f, quiet = TRUE)
  written <- written + 1
}

stale <- setdiff(list.files(DIRS$intersect, pattern = "\\.gpkg$"), expected)
if (length(stale)) file.rename(file.path(DIRS$intersect, stale), file.path(outdated, stale))
message(written, " files written, ", kept, " kept (classification unchanged), ",
        length(stale), " moved to _outdated/. Fill the column 'loss' (g / l) in QGIS, then run 07e.")
