################################################################################
## 07b_velocity_mass_balance.R -- ice velocity at the dam and mass balance of the
## damming glacier Middle part of the former displacment.R.
##
## Ice velocity: ITS_LIVE annual mosaics (v2.1, 120 m) sampled in QGIS at the points
##   DOWNSTREAM_OFFSETS m beyond the ice-dam front (written by 07a). Manual step:
##   load the QGIS project itslive_RGIxxA_v2.1_static_and_annual.qgz, reproject the
##   points of 07a (data/dam_front_points/<region>.gpkg) to the mosaic projection,
##   "Sample raster values" for all annual layers, save as <region>_repro_v.gpkg in
##   VELOCITY_DIR. Only needed for lakes without velocities (listed below).
##   For each point the velocity of the year of the outline is used.
## Mass balance: annual mass balance (m w.e.) of the damming glacier from the WGMS
##   AMCE files (*_mwe.csv, *_mwe_sigma.csv), summarised per trend segment.
##
## Inputs : VELOCITY_DIR/*_repro_v.gpkg, WGMS_DIR, results/ice_front/front_coords.RDS (07a),
##          results/base/area_stats.RDS (04), data/lakes_analysis.RDS (01)
## Outputs: results/ice_front/velocities_obs.RDS   one row per point and year
##          results/ice_front/velocities_missing.csv lakes of 07a without velocities
##          results/ice_front/mwe_all.RDS           annual mass balance per glacier
##          results/ice_front/mwe_segments.RDS      mean mass balance per trend segment
##          (figure: 21_ed_velocity_by_lake.R)
##
## Changes compared with displacment.R:
##  - the trend class of each velocity point is taken from the NEW segments (the
##    class stored in the QGIS export dates from the submitted analysis);
##  - mass balance of lakes without breakpoint: the period ended at the last
##    observation of a previous lake (variable "pre" of the loop); now first to last
##    observation of the same lake;
##  - WGMS files are matched by name (<x>_mwe.csv with <x>_mwe_sigma.csv).
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))
dir.create(DIRS$front, recursive = TRUE, showWarnings = FALSE)

seg_all <- trend_segments(readRDS(file.path(DIRS$results, "base", "area_stats.RDS")))
lakes   <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))

# ---- 1. Ice velocities --------------------------------------------------------------
read_velocity <- function(f) {
  layer <- grep("repro_v$", st_layers(f)$name, value = TRUE)[1]
  g <- st_read(f, layer = layer, quiet = TRUE) %>% st_drop_geometry()
  vcols <- grep("^ITS_LIVE_velocity_.*_\\d{4}_V", names(g), value = TRUE)    # one column per year
  yrs <- str_match(vcols, "_(\\d{4})_V")[, 2]
  m <- sapply(g[vcols], function(v) suppressWarnings(as.numeric(v)))
  m <- matrix(m, nrow = nrow(g), dimnames = list(NULL, yrs))
  tibble(glacier_and_lake = g$glacier_and_lake, year = as.integer(g$year), location = g$location,
         velocity = m[cbind(seq_len(nrow(g)), match(as.character(g$year), yrs))])
}
vel <- list.files(VELOCITY_DIR, pattern = "_repro_v\\.gpkg$", full.names = TRUE) %>%
  lapply(read_velocity) %>% bind_rows() %>%
  filter(!is.na(velocity), year >= STUDY_PERIOD[1], year <= STUDY_PERIOD[2],
         glacier_and_lake %in% seg_all$glacier_and_lake) %>%
  group_by(glacier_and_lake) %>%
  mutate(col_class = trend_at(seg_all, glacier_and_lake[1], year)) %>%
  ungroup()
saveRDS(vel, file.path(DIRS$front, "velocities_obs.RDS"))
message(n_distinct(vel$glacier_and_lake), " lakes with ITS_LIVE velocities; ",
        sum(vel$velocity > VEL_MAX), " values > ", VEL_MAX, " m/yr (excluded in 07c/07e)")

fronts <- readRDS(file.path(DIRS$front, "front_coords.RDS"))
missing <- tibble(glacier_and_lake = setdiff(unique(fronts$glacier_and_lake), vel$glacier_and_lake))
write_csv(missing, file.path(DIRS$front, "velocities_missing.csv"))
if (nrow(missing)) message(nrow(missing), " lakes of 07a have no velocities (sample them in QGIS, see header): ",
                           paste(missing$glacier_and_lake, collapse = "; "))

# Figure of the velocities per lake (Extended Data Fig. 5): 21_ed_velocity_by_lake.R

# ---- 2. Mass balance of the damming glacier ---------------------------------------
ids <- unique(lakes$RGI_Glacier_Id)
read_mwe <- function(f) {
  long <- function(file, value) read_csv(file, show_col_types = FALSE) %>%
    filter(outline_id %in% ids) %>%
    pivot_longer(-outline_id, names_to = "year", values_to = value)
  m <- long(f, "mean")
  sig <- sub("_mwe\\.csv$", "_mwe_sigma.csv", f)
  if (file.exists(sig)) m <- left_join(m, long(sig, "sigma"), by = c("outline_id", "year"))
  m %>% transmute(RGI_Glacier_Id = outline_id, year = as.integer(year), mean, sigma = if ("sigma" %in% names(m)) sigma else NA_real_)
}
mwe_all <- list.files(WGMS_DIR, pattern = "_mwe\\.csv$", full.names = TRUE) %>% lapply(read_mwe) %>% bind_rows()
saveRDS(mwe_all, file.path(DIRS$front, "mwe_all.RDS"))
message(n_distinct(mwe_all$RGI_Glacier_Id), " of ", length(ids), " damming glaciers with WGMS mass balance")

# Mean annual mass balance per trend segment: pre = [first obs, bp), post = [bp, last obs]
mwe_seg <- seg_all %>%
  rowwise() %>%
  mutate(summ = list({
    m <- mwe_all$mean[mwe_all$RGI_Glacier_Id == RGI_Glacier_Id & mwe_all$year >= t0 &
                        (if (segment == "pre") mwe_all$year < t1 else mwe_all$year <= t1)]
    m <- m[!is.na(m)]
    tibble(n = length(m), mwe_mean = if (length(m)) mean(m) else NA_real_,
           mwe_sd = if (length(m) > 1) sd(m) else NA_real_)
  })) %>%
  ungroup() %>% unnest(summ) %>%
  mutate(mwe_se = mwe_sd / sqrt(n))
saveRDS(mwe_seg, file.path(DIRS$front, "mwe_segments.RDS"))
