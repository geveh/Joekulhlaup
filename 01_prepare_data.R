################################################################################
## 01_prepare_data.R
## Reads the GLOF database, documents why candidate lakes were excluded,
## computes lake areas in UTM, perimeters, and area uncertainties
## (Hanshaw & Bookhagen 2014), and keeps flood volume / peak discharge.
##
## Outputs (in DIRS$data):
##   ice_events_all.RDS    all ice-dammed lake events in the database (for 06)
##   candidate_lakes.RDS   one row per candidate ice-dammed lake + exclusion reason
##   lakes_analysis.RDS    analysed events (replaces filtered_data_SF.RDS), no geometry
##   lakes_analysis_SF.RDS same with geometry
##   area_checks.csv       comparison of sheet / geodesic / UTM areas and CRS of files
################################################################################

source("00_config.R")
library(readODS)

# Use planar GEOS / ellipsoidal lwgeom instead of s2 (s2 fails on degenerate edges)
sf_use_s2(FALSE)

if (DOWNLOAD_DB) {
  url <- paste0("https://docs.google.com/spreadsheets/d/", GLOF_SHEET_ID, "/export?format=ods")
  download.file(url, destfile = GLOF_FILE, mode = "wb")
}

# ---- 1. Read all RGI sheets --------------------------------------------------

sheetnames <- list_ods_sheets(GLOF_FILE)
sheetnames <- sheetnames[grep("RGI", sheetnames)]

raw <- lapply(sheetnames, function(r) {
  # Warnings "cannot translate ... to native encoding" come from invisible
  # characters such as byte-order marks (BOM) in R sessions that are not UTF-8.
  # They are muffled here; the characters are removed below and real losses are
  # still reported by the encoding check.
  d <- withCallingHandlers(read_ods(GLOF_FILE, sheet = r), warning = function(w) {
    if (grepl("native|Kodierung|translate", conditionMessage(w))) invokeRestart("muffleWarning")
  })
  d$.row <- seq_len(nrow(d)) + 1L      # row number in the sheet (header = row 1)
  d <- d[-c(1:2), ]
  if (nrow(d) == 0) return(NULL)
  d %>% as_tibble() %>% mutate(across(everything(), as.character), .sheet = r)
}) %>% bind_rows()

# Clean all text cells: remove byte-order marks (BOM, often shown as "<U+FEFF>")
# and zero-width characters anywhere in a cell, replace non-breaking spaces by
# normal spaces, and trim surrounding white space. Many RGI IDs in the database
# start with a BOM (copied from other sources); this makes them valid again.
# stringr/stringi work in UTF-8 independent of the session encoding; the
# characters are written as ASCII escapes so that the patterns survive any locale.
clean_text <- function(x) {
  x <- str_remove_all(x, "[\\x{FEFF}\\x{200B}\\x{200C}\\x{200D}\\x{2060}]")
  x <- str_remove_all(x, fixed("<U+FEFF>"))       # in case a BOM was already turned into text
  x <- str_replace_all(x, "\\x{00A0}", " ")
  str_trim(x)
}
raw[] <- lapply(raw, function(x) if (is.character(x)) clean_text(x) else x)

# Encoding check. In an R session whose native encoding is not UTF-8 (older R or
# a Windows locale such as cp1252), read_ods() replaces characters it cannot
# represent (e.g. Chinese lake names) by "<U+xxxx>" or "?" and warns
# "cannot translate ... to native encoding".
#  - Free-text columns and lake names: harmless, as long as two different lakes
#    on the same glacier do not end up with the same name (checked below).
#  - Machine-readable identifiers (Lake_mr, used for the polygon file names),
#    glacier IDs, dates and sensors must not be affected.
message("Native encoding: ", l10n_info()$codeset, " (UTF-8: ", l10n_info()$`UTF-8`, ")")
enc_cols <- names(raw)[sapply(raw, function(x) any(grepl("<U\\+[0-9A-Fa-f]{4,}>", x)))]
if (length(enc_cols)) {
  message("Columns with characters lost in the native encoding: ", paste(enc_cols, collapse = ", "))
  key_cols <- c("Lake_mr", "Lake_type",          # RGI_Glacier_Id is checked separately below
                "Image_date_before", "Image_date_after", "Satellite_before", "Satellite_after")
  if (any(enc_cols %in% key_cols))
    stop("Identifier columns affected: ", paste(intersect(enc_cols, key_cols), collapse = ", "),
         ". Run R in a UTF-8 session (R >= 4.2 on Windows uses UTF-8 by default).")
}

# RGI IDs must look like "RGI60-13.12345". Invisible or non-ASCII characters
# break the polygon file names and the lake identifiers. All cells that do not
# match are listed with sheet name and row number in data/invalid_rgi_ids.csv
# (fix them in the Google sheet). The script stops if any of them belongs to an
# ice-dammed lake with a mapped area.
bad_id <- raw %>%
  filter(!is.na(RGI_Glacier_Id), RGI_Glacier_Id != "",
         !str_detect(RGI_Glacier_Id, "^RGI60-\\d{2}\\.\\d{5}$")) %>%
  mutate(relevant = Lake_type == "ice" & !is.na(suppressWarnings(as.numeric(Lake_area_before))))
if (nrow(bad_id)) {
  write_csv(bad_id %>% select(.sheet, .row, RGI_Glacier_Id, Lake, Lake_mr, Lake_type, Date, relevant),
            file.path(DIRS$data, "invalid_rgi_ids.csv"))
  message(nrow(bad_id), " rows with invalid RGI IDs (", sum(bad_id$relevant),
          " of them ice-dammed with mapped area), see data/invalid_rgi_ids.csv")
  print(bad_id %>% select(.sheet, .row, RGI_Glacier_Id, Lake, relevant), n = Inf)
  if (any(bad_id$relevant))
    stop("Invalid RGI IDs in analysed rows - please correct them in the database first.")
}

# Lake names must identify lakes uniquely on each glacier (same number of
# distinct Lake and Lake_mr values); otherwise lakes would be merged.
name_clash <- raw %>%
  filter(Lake_type == "ice", !is.na(Lake_mr)) %>%
  group_by(RGI_Glacier_Id) %>%
  summarise(n_lake = n_distinct(Lake), n_lake_mr = n_distinct(Lake_mr),
            lakes = paste(unique(Lake), collapse = " | "), .groups = "drop") %>%
  filter(n_lake != n_lake_mr)
if (nrow(name_clash)) {
  print(name_clash, width = Inf)
  stop("Lake and Lake_mr do not match one-to-one on these glaciers (see above).")
}

# Volume and discharge columns (mean, min, max -- matched by pattern)
vq_cols <- grep("Flood_Volume|Peak_discharge", names(raw), value = TRUE)
message("Volume/discharge columns found: ", paste(vq_cols, collapse = ", "))

ice <- raw %>%
  filter(Lake_type == "ice") %>%
  mutate(
    Lake_area_before = as.numeric(Lake_area_before),
    Lake_area_after  = as.numeric(Lake_area_after),
    Latitude  = as.numeric(Latitude),
    Longitude = as.numeric(Longitude),
    across(all_of(vq_cols), ~ suppressWarnings(as.numeric(.x))),
    Image_date_before_dec = suppressWarnings(decimal_date(ymd(Image_date_before))),
    Image_date_after_dec  = suppressWarnings(decimal_date(ymd(Image_date_after))),
    # Year of the event: from Date; if Date is empty (e.g. events from Rick et al.
    # 2023, reported only as a time window), from Date_Max, else from Date_Min.
    event_year = suppressWarnings(as.integer(coalesce(str_extract(Date, "\\d{4}"),
                                                      str_extract(Date_Max, "\\d{4}"),
                                                      str_extract(Date_Min, "\\d{4}")))),
    glacier_and_lake = paste0(RGI_Glacier_Id, ": ", Lake)
  ) %>%
  filter(glacier_and_lake != "RGI60-17.15898: NA")

# All ice-dammed lake events, independent of the study period (used in 06 for the
# area-volume relation)
saveRDS(ice, file.path(DIRS$data, "ice_events_all.RDS"))

# Study period: only jokulhlaups between STUDY_PERIOD[1] and STUDY_PERIOD[2] are
# considered, for included and excluded lakes alike. The year of an event is the
# year of the last image before drainage; if no image date exists (events known
# only from reports), the year of the reported date is used.
ice_all <- ice
ice <- ice %>%
  mutate(year = coalesce(as.integer(floor(Image_date_before_dec)), event_year)) %>%
  filter(!is.na(year), between(year, STUDY_PERIOD[1], STUDY_PERIOD[2]))
message("Ice-dammed lake events in ", STUDY_PERIOD[1], "-", STUDY_PERIOD[2], ": ", nrow(ice),
        " of ", nrow(ice_all), " (", nrow(ice_all) - nrow(ice), " outside the period or undated)")

# ---- 2. Candidate lakes and exclusion reasons --------------------

mapped <- ice %>%
  filter(!is.na(Lake_area_before), !is.na(Lake_area_after),
         !is.na(Image_date_before), !is.na(Image_date_after))

candidates <- ice %>%
  group_by(Major_RGI_Region, Mountain_range_Region, RGI_Glacier_Id, Lake, glacier_and_lake) %>%
  summarise(
    Longitude   = first(Longitude),
    Latitude    = first(Latitude),
    n_events_db = n(),
    first_event = suppressWarnings(min(event_year, na.rm = TRUE)),
    last_event  = suppressWarnings(max(event_year, na.rm = TRUE)),
    .groups = "drop") %>%
  left_join(mapped %>%
              group_by(glacier_and_lake) %>%
              summarise(n_mapped = n(),
                        median_area_before = median(Lake_area_before),
                        max_area_before    = max(Lake_area_before),
                        first_mapped = min(Image_date_before_dec),
                        last_mapped  = max(Image_date_before_dec),
                        .groups = "drop"),
            by = "glacier_and_lake") %>%
  mutate(
    n_mapped = replace_na(n_mapped, 0L),
    exclusion_reason = case_when(
      Lake %in% LAKES_INCOMPLETE     ~ "jokulhlaups not completely mapped",
      n_mapped < MIN_EVENTS          ~ paste0("fewer than ", MIN_EVENTS, " mapped jokulhlaups"),
      Lake %in% LAKES_EXCLUDE_MANUAL ~ "excluded manually",
      TRUE                           ~ "included"),
    included = exclusion_reason == "included")

saveRDS(candidates, file.path(DIRS$data, "candidate_lakes.RDS"))
print(count(candidates, exclusion_reason))
print(count(candidates, Major_RGI_Region, included))

# ---- 3. Analysed events -------------------------------------------------------

keep_cols <- c("Major_RGI_Region", "Mountain_range_Region", "RGI_Glacier_Id", "Lake",
               "Lake_type", "Lake_mr", "Longitude", "Latitude", "Date",
               "First_reference_found", "Reference",
               "Lake_area_before", "Image_date_before", "Satellite_before", "Certainty_level_before",
               "Lake_area_after",  "Image_date_after",  "Satellite_after",  "Certainty_level_after",
               "Image_date_before_dec", "Image_date_after_dec", "glacier_and_lake", vq_cols)

dat <- mapped %>%
  filter(glacier_and_lake %in% candidates$glacier_and_lake[candidates$included]) %>%
  select(any_of(keep_cols)) %>%
  arrange(glacier_and_lake, Image_date_before_dec)

# ---- 4. Polygons: UTM area, perimeter, CRS check ------------------------------

lonlat_to_utm_epsg <- function(lon, lat) {
  zone <- floor((lon + 180) / 6) + 1
  zone <- pmin(zone, 60)
  zone[lat >= 56 & lat < 64 & lon >= 3 & lon < 12] <- 32
  sv <- lat >= 72 & lat < 84
  zone[sv & lon >= 0  & lon < 9]  <- 31
  zone[sv & lon >= 9  & lon < 21] <- 33
  zone[sv & lon >= 21 & lon < 33] <- 35
  zone[sv & lon >= 33 & lon < 42] <- 37
  ifelse(lat >= 0, 32600 + zone, 32700 + zone)
}

all.dirs <- list.dirs(POLY_ROOT, full.names = TRUE, recursive = FALSE)
rgi.dirs <- grep(paste(paste0("RGI60_", str_pad(1:19, 2, pad = "0")), collapse = "|"),
                 all.dirs, value = TRUE)
all.vec <- unlist(lapply(rgi.dirs, list.files, pattern = "(BEF|AFT)\\.(gpkg|shp)$",
                         full.names = TRUE, recursive = TRUE))
vec.index <- setNames(all.vec, basename(all.vec))

poly_file <- function(rgi, lake_mr, date, tag) {
  stem <- paste0(gsub("[-\\.]", "_", rgi), "_", lake_mr, "_", gsub("-", "", date), "_", tag)
  hit <- vec.index[c(paste0(stem, ".gpkg"), paste0(stem, ".shp"))]
  hit <- hit[!is.na(hit)]
  if (length(hit)) hit[[1]] else NA_character_
}

# Reads one lake polygon. Geometry is first projected to UTM and repaired there
# (planar GEOS), because the spherical engine s2 rejects polygons with duplicate
# vertices ("Edge ... is degenerate"). Polygons that still fail are reported and
# skipped (the area from the database sheet is then used), so a single broken
# file does not stop the loop. Files without any geometry return status "empty":
# for post-jokulhlaup (AFT) files this means a completely drained lake (area 0);
# empty pre-jokulhlaup (BEF) files are listed for checking.
read_poly <- function(f, epsg) {
  if (is.na(f)) return(list(status = "missing"))
  tryCatch({
    # Attribute fields of some GeoPackages contain characters that a non-UTF-8 R
    # session cannot represent ("cannot translate ... to native encoding").
    # Only the geometry is used, so the warning is muffled and the file is noted.
    g <- withCallingHandlers(st_read(f, quiet = TRUE), warning = function(w) {
      if (grepl("native|Kodierung|translate", conditionMessage(w))) {
        enc_files <<- union(enc_files, basename(f))
        invokeRestart("muffleWarning")
      }
    })
    g <- st_zm(g)
    crs_in <- st_crs(g)$epsg
    if (nrow(g) == 0 || all(st_is_empty(g)))
      return(list(status = "empty", crs_in = ifelse(is.null(crs_in), NA_integer_, crs_in),
                  area_utm = 0, perim_utm = 0))
    g_utm <- g %>% st_transform(epsg) %>% st_make_valid() %>% st_union() %>% st_make_valid()
    g_wgs <- st_transform(g_utm, 4326)
    file_crs_area <- if (isTRUE(st_is_longlat(g))) NA_real_ else   # old behaviour, only for projected files
      drop_units(st_area(st_union(st_make_valid(g))))
    list(
      status    = "ok",
      crs_in    = ifelse(is.null(crs_in), NA_integer_, crs_in),
      area_file = file_crs_area,
      area_geod = drop_units(st_area(g_wgs)),          # ellipsoidal (s2 switched off below)
      area_utm  = drop_units(st_area(g_utm)),
      perim_utm = drop_units(st_perimeter(g_utm)),
      geom_wgs  = st_geometry(g_wgs)[[1]])
  }, error = function(e) {
    message("Polygon failed: ", basename(f), " -- ", conditionMessage(e))
    list(status = "failed", error = conditionMessage(e))
  })
}

dat <- dat %>% mutate(utm_epsg = lonlat_to_utm_epsg(Longitude, Latitude))
n <- nrow(dat)
out <- tibble(poly_status = rep(NA_character_, n), poly_error = NA_character_,
              crs_in = NA_integer_, area_file = NA_real_, area_geod = NA_real_,
              Lake_area_before_UTM = NA_real_, perim_before = NA_real_,
              Lake_area_after_UTM = NA_real_, perim_after = NA_real_, aft_status = NA_character_)
geoms <- vector("list", n)
enc_files <- character(0)   # polygon files with non-representable characters in their attributes

for (i in seq_len(n)) {
  b <- read_poly(poly_file(dat$RGI_Glacier_Id[i], dat$Lake_mr[i], dat$Image_date_before[i], "BEF"),
                 dat$utm_epsg[i])
  a <- read_poly(poly_file(dat$RGI_Glacier_Id[i], dat$Lake_mr[i], dat$Image_date_after[i], "AFT"),
                 dat$utm_epsg[i])
  out$poly_status[i] <- b$status
  if (b$status == "failed") out$poly_error[i] <- b$error
  if (b$status == "ok") {
    out$crs_in[i] <- b$crs_in; out$area_file[i] <- b$area_file; out$area_geod[i] <- b$area_geod
    out$Lake_area_before_UTM[i] <- b$area_utm; out$perim_before[i] <- b$perim_utm
    geoms[[i]] <- b$geom_wgs
  }
  if (a$status %in% c("ok", "empty")) {      # empty AFT file = completely drained (area 0)
    out$Lake_area_after_UTM[i] <- a$area_utm; out$perim_after[i] <- a$perim_utm
  }
  if (a$status %in% c("failed", "empty")) out$aft_status[i] <- a$status
}
dat <- bind_cols(dat, out)

# CRS / area check: large differences point to polygons stored in a distorting CRS
area_checks <- dat %>%
  transmute(glacier_and_lake, Image_date_before, poly_status, crs_in,
            area_sheet = Lake_area_before, area_file, area_geod, area_utm = Lake_area_before_UTM,
            rel_diff_file_vs_utm = (area_file - area_utm) / area_utm,
            rel_diff_geod_vs_utm = (area_geod - area_utm) / area_utm)
write_csv(area_checks, file.path(DIRS$data, "area_checks.csv"))
print(count(dat, poly_status))
print(count(dat, aft_status))
if (length(enc_files)) message("Polygon files with non-representable characters in attribute fields ",
                               "(harmless, only geometry is used): ", paste(enc_files, collapse = ", "))
# Pre-jokulhlaup polygons that failed or are empty -> area from the database sheet; please check
write_csv(filter(dat, poly_status %in% c("failed", "empty")) %>%
            select(glacier_and_lake, Image_date_before, poly_status, poly_error, Lake_area_before),
          file.path(DIRS$data, "polygons_failed.csv"))
# Empty post-jokulhlaup polygons (treated as area 0); check against the sheet area
write_csv(filter(dat, aft_status == "empty") %>%
            select(glacier_and_lake, Image_date_after, area_after_sheet = Lake_area_after),
          file.path(DIRS$data, "polygons_after_empty.csv"))
message("Polygons with |area(file CRS) - area(UTM)| > 2%: ",
        sum(abs(area_checks$rel_diff_file_vs_utm) > 0.02, na.rm = TRUE))
print(count(area_checks, crs_in))

# ---- 5. Areas used in the analysis and their uncertainty -----------------------

sensor_pixel <- function(sat) {
  s <- tolower(as.character(sat))
  case_when(
    str_detect(s, "planet")              ~ PIXEL_SIZE[["planet"]],
    str_detect(s, "rapid")               ~ PIXEL_SIZE[["rapideye"]],
    str_detect(s, "sentinel|^s2|s-2")    ~ PIXEL_SIZE[["sentinel"]],
    str_detect(s, "landsat|^l[1-9]|tm|oli|etm") ~ PIXEL_SIZE[["landsat"]],
    TRUE ~ NA_real_)
}

# Hanshaw & Bookhagen (2014): error (1 sigma) = (P / G) * HB_FACTOR * G^2 / 2
hb_error <- function(perimeter, pixel) (perimeter / pixel) * HB_FACTOR * pixel^2 / 2

dat <- dat %>%
  mutate(
    external_area    = poly_status == "missing",      # no own polygon file (e.g. Zhang et al.)
    Lake_area_before = if_else(!is.na(Lake_area_before_UTM), Lake_area_before_UTM, Lake_area_before),
    Lake_area_after  = if_else(!is.na(Lake_area_after_UTM), Lake_area_after_UTM, Lake_area_after),
    pixel_before = coalesce(sensor_pixel(Satellite_before), DEFAULT_PIXEL),
    pixel_after  = coalesce(sensor_pixel(Satellite_after),  DEFAULT_PIXEL))

message("Unrecognised sensor names (set to ", DEFAULT_PIXEL, " m): ")
print(dat %>% filter(is.na(sensor_pixel(Satellite_before))) %>% count(Satellite_before))

# Perimeter-area relation from own polygons, used where no polygon exists (HMA, Zhang et al.)
pa_fit <- lm(log(perim_before) ~ log(Lake_area_before), data = dat %>% filter(poly_status == "ok"))
message("log(U) ~ log(A): ", paste(round(coef(pa_fit), 3), collapse = ", "),
        "; R2 = ", round(summary(pa_fit)$r.squared, 3))
pred_perim <- function(a) exp(predict(pa_fit, newdata = data.frame(Lake_area_before = a)))

# Figure: log-log relation between lake area and perimeter of our own outlines,
# used to estimate perimeters (and thus mapping errors) where no outline exists
pa_dat <- dat %>% filter(poly_status == "ok") %>%
  mutate(Continent = continent_of(Major_RGI_Region))
pa_grid <- tibble(Lake_area_before = exp(seq(log(min(pa_dat$Lake_area_before)),
                                             log(max(pa_dat$Lake_area_before)), length.out = 100)))
pa_pred <- predict(pa_fit, newdata = pa_grid, interval = "prediction", level = 0.95)
pa_grid <- pa_grid %>% mutate(fit = exp(pa_pred[, "fit"]), lwr = exp(pa_pred[, "lwr"]), upr = exp(pa_pred[, "upr"]))
pa_ci <- confint(pa_fit)
pa_lab <- sprintf("log U = %.2f + %.2f log A\nslope 95%% CI [%.2f, %.2f]\nR\u00b2 = %.2f, n = %d outlines",
                  coef(pa_fit)[1], coef(pa_fit)[2], pa_ci[2, 1], pa_ci[2, 2],
                  summary(pa_fit)$r.squared, nrow(pa_dat))
p_pa <- ggplot(pa_dat, aes(Lake_area_before, perim_before)) +
  geom_ribbon(data = pa_grid, aes(x = Lake_area_before, ymin = lwr, ymax = upr), inherit.aes = FALSE,
              fill = "grey85") +
  geom_point_continent() +
  geom_line(data = pa_grid, aes(x = Lake_area_before, y = fit), inherit.aes = FALSE, linewidth = 0.5) +
  annotate("text", x = min(pa_dat$Lake_area_before), y = max(pa_dat$perim_before),
           hjust = 0, vjust = 1, size = FIG_PT / ggplot2::.pt, label = pa_lab) +
  scale_x_log10(breaks = scales::breaks_log(), labels = scales::label_log()) +
  scale_y_log10(breaks = scales::breaks_log(), labels = scales::label_log()) +
  scale_fill_continent() +
  labs(x = "Pre-j\u00f6kulhlaup lake area [m\u00b2]", y = "Perimeter of lake outline [m]") +
  theme_paper() + guide_continent()
save_fig(p_pa, "perimeter_area", width = 89, height = 95)

dat <- dat %>%
  mutate(
    perim_before = if_else(is.na(perim_before), pred_perim(Lake_area_before), perim_before),
    perim_after  = if_else(is.na(perim_after) & Lake_area_after > 0,
                           pred_perim(Lake_area_after), perim_after),
    Lake_area_before_err = hb_error(perim_before, pixel_before),
    Lake_area_after_err  = if_else(Lake_area_after > 0, hb_error(perim_after, pixel_after), 0),
    rel_err_before = Lake_area_before_err / Lake_area_before)

print(dat %>% group_by(pixel_before) %>%
        summarise(n = n(), median_rel_err = median(rel_err_before)))

saveRDS(dat, file.path(DIRS$data, "lakes_analysis.RDS"))
dat_sf <- dat
dat_sf$geometry <- st_sfc(lapply(geoms, function(g) if (is.null(g)) st_polygon() else g), crs = 4326)
dat_sf <- st_as_sf(dat_sf)
saveRDS(dat_sf, file.path(DIRS$data, "lakes_analysis_SF.RDS"))

message("Lakes: ", n_distinct(dat$glacier_and_lake), "; mapped lake states: ", nrow(dat))
