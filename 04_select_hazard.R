################################################################################
## 04_select_hazard.R
## Model selection (corrected 2-SE rule), lake-area and count statistics,
## hazard for all scenarios in SCENARIOS, and a sensitivity summary.
## No model is refitted here. Prior scenarios are skipped until
## 04b_fit_prior_sensitivity.R has been run.
##
## Outputs per scenario in DIRS$results/<scenario>/:
##   area_stats.RDS, count_stats.RDS, hazard.RDS, peaks.RDS, model_tables.RDS
##   stats_area/, stats_counts/, hazard/  (one file per lake, old format)
## plus DIRS$results/base/winners.RDS and DIRS$results/sensitivity_summary.csv
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))

dat_all <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
lakes <- unique(dat_all$glacier_and_lake)

cl <- makeCluster(N_WORKERS_SELECT, outfile = file.path(REV_DIR, "worker_log.txt")); registerDoParallel(cl)   # memory-bound

res <- foreach(lk = lakes, .errorhandling = "pass") %dopar% {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
  site <- dat_all %>% filter(glacier_and_lake == lk)
  pr <- prep_area_data(site)

  # -- area models
  rules <- unique(SCENARIOS$rule)
  fa <- setNames(lapply(AREA_MODELS, function(m) load_fit(fit_path(DIRS$fits_area, lk, m))), AREA_MODELS)
  w_area_r <- setNames(lapply(rules, function(r) select_model(fa, AREA_MODELS, r)), rules)
  w_area <- w_area_r[[SELECTION_RULE]]
  mt <- model_table(fa) %>% mutate(glacier_and_lake = lk, selected = model == w_area)

  # -- count models per variant
  fc <- list(); w_count <- list()
  for (v in COUNT_VARIANTS) {
    fc[[v]] <- setNames(lapply(COUNT_MODELS, function(m)
      load_fit(fit_path(DIRS$fits_count, lk, m, paste0("__", v)))), COUNT_MODELS)
    w_count[[v]] <- setNames(lapply(rules, function(r) select_model(fc[[v]], COUNT_MODELS, r)), rules)
  }

  out <- list(winner = tibble(glacier_and_lake = lk, area_model = w_area,
                              count_model_full = w_count$full[[SELECTION_RULE]],
                              count_model_from_first = w_count$from_first[[SELECTION_RULE]]),
              model_table = mt, scen = list())

  # -- shape of the trajectory, averaged over all six area models (helpers.R)
  sh <- shape_probs(fa, pr$sc, pr$dat, seed = MCMC$seed + match(lk, lakes))
  if (!is.null(sh)) {
    out$shape <- bind_cols(tibble(glacier_and_lake = lk), sh$probs)
    out$shape_draws <- sh$draws
  }

  for (k in seq_len(nrow(SCENARIOS))) {
    S <- SCENARIOS[k, ]
    v <- S$count_variant
    wa <- w_area_r[[S$rule]]; wc <- w_count[[v]][[S$rule]]
    if (is.na(wa) || is.na(wc)) next
    if (S$prior_scale == 1) {
      f_area <- fa[[wa]]; f_count <- fc[[v]][[wc]]
    } else {
      sfx <- paste0("__prior", S$prior_scale)
      f_area  <- load_fit(fit_path(DIRS$fits_prior, lk, wa, sfx))
      f_count <- load_fit(fit_path(DIRS$fits_prior, lk, wc, paste0("__", v, sfx)))
      if (is.null(f_area) || is.null(f_count)) next
    }
    cd <- prep_count_data(site, pr$sc, v)
    out$scen[[S$scenario]] <- list(
      area  = area_summary(f_area, wa, site, pr$sc),
      count = count_summary(f_count, wc, site, pr$sc, cd$x_scale),
      hazard = hazard_lake(f_area, f_count, site, pr$dat, pr$sc, p = S$p, window = S$window))
  }
  rm(fa, fc); gc()          # free memory before the worker takes the next lake
  out
}
stopCluster(cl)

failed <- res[sapply(res, inherits, "error")]
if (length(failed)) { message(length(failed), " lakes failed:"); print(sapply(failed, conditionMessage)) }
res <- res[!sapply(res, inherits, "error")]

# ---- Write results ---------------------------------------------------------------

dir.create(file.path(DIRS$results, "base"), showWarnings = FALSE, recursive = TRUE)
winners <- bind_rows(lapply(res, `[[`, "winner"))
saveRDS(winners, file.path(DIRS$results, "base", "winners.RDS"))
model_tables <- bind_rows(lapply(res, `[[`, "model_table"))

# Shape probabilities per lake (all six models, LOO-weighted) and mixture draws
res_sh <- res[!sapply(res, function(r) is.null(r$shape))]
shape_tab <- bind_rows(lapply(res_sh, `[[`, "shape"))
shape_D <- do.call(rbind, lapply(res_sh, `[[`, "shape_draws"))       # lakes x draws
rownames(shape_D) <- shape_tab$glacier_and_lake
saveRDS(shape_tab, file.path(DIRS$results, "shape_probabilities.RDS"))
write_csv(shape_tab, file.path(DIRS$results, "shape_probabilities.csv"))

for (sn in SCENARIOS$scenario) {
  parts <- lapply(res, function(r) r$scen[[sn]])
  parts <- parts[!sapply(parts, is.null)]
  if (!length(parts)) { message("Scenario ", sn, ": no results (skipped)."); next }
  od <- file.path(DIRS$results, sn)
  for (d in c("stats_area", "stats_counts", "hazard")) dir.create(file.path(od, d), recursive = TRUE, showWarnings = FALSE)

  area_stats  <- bind_rows(lapply(parts, `[[`, "area")) %>%
    left_join(shape_tab, by = "glacier_and_lake")   # shape from the main fits (all scenarios)
  count_stats <- bind_rows(lapply(parts, `[[`, "count"))
  hazard      <- bind_rows(lapply(parts, `[[`, "hazard"))
  peaks       <- hazard_peaks(hazard)

  saveRDS(area_stats,  file.path(od, "area_stats.RDS"))
  saveRDS(count_stats, file.path(od, "count_stats.RDS"))
  saveRDS(hazard,      file.path(od, "hazard.RDS"))
  saveRDS(peaks,       file.path(od, "peaks.RDS"))
  saveRDS(model_tables, file.path(od, "model_tables.RDS"))

  # one file per lake in the old format, so that the old plot scripts keep working
  for (p in parts) {
    id <- lake_file_id(p$area$glacier_and_lake)
    saveRDS(p$area,  file.path(od, "stats_area",   paste0(id, ".RDS")))
    saveRDS(p$count, file.path(od, "stats_counts", paste0(id, ".RDS")))
    saveRDS(hazard_long_compat(p$hazard), file.path(od, "hazard", paste0(id, ".RDS")))
  }
  message("Scenario ", sn, ": ", length(parts), " lakes written.")
}

# ---- How large can the error of the Poisson approximation be? ---------
# The true annual probability of >= 1 large jokulhlaup lies between the Poisson value
# 1 - exp(-lambda_L) (large jokulhlaups at random times) and lambda_L, the annual
# rate of large jokulhlaups [1/yr]. The upper bound holds for any distribution in
# time (years without jokulhlaups included) and is reached only if no year has more
# than one large jokulhlaup. A coupling between
# refilling interval and size (05) or regular annual drainage moves it towards
# lambda_L. rel_gap = (min(lambda_L, 1) - Poisson value) / Poisson value = largest possible
# relative underestimate. The median lambda_L per lake-year follows from the median
# probability, because 1 - exp(-x) is monotonic.
# lambda_L depends on the threshold A* (lambda_L = lambda x P(A > A*)), so the
# bounds are reported for the 75th, 90th (base) and 95th percentile thresholds.
q_row <- function(d, what) {
  q <- c(0.5, 0.75, 0.95, 1)
  tibble(years = what, n_lake_years = nrow(d), quantile = c("50%", "75%", "95%", "max"),
         lambda_L = quantile(d$lambda_L, q, na.rm = TRUE), rel_gap = quantile(d$rel_gap, q, na.rm = TRUE))
}
poisson_bounds <- bind_rows(lapply(intersect(c("p75", "base", "p95"), SCENARIOS$scenario), function(sn) {
  hz <- readRDS(file.path(DIRS$results, sn, "hazard.RDS")) %>%
    mutate(lambda_L = -log(1 - p_large_median),
           # a probability cannot exceed 1: upper bound = min(lambda_L, 1)
           rel_gap  = (pmin(lambda_L, 1) - p_large_median) / p_large_median)
  bind_rows(
    q_row(hz, "all lake-years"),
    q_row(hz %>% group_by(glacier_and_lake) %>% slice_max(p_large_median, n = 1, with_ties = FALSE) %>% ungroup(),
          "year of peak hazard per lake")) %>%
    mutate(scenario = sn, threshold = paste0("A*", round(100 * SCENARIOS$p[SCENARIOS$scenario == sn])),
           .before = 1)
}))
write_csv(poisson_bounds, file.path(DIRS$results, "poisson_bounds.csv"))
message("\nLargest possible underestimate of the annual probability by the Poisson approximation:")
print(poisson_bounds, n = Inf)

# ---- Sensitivity summary (key numbers per scenario and subset) --------------------

lake_info <- dat_all %>%
  group_by(glacier_and_lake) %>%
  summarise(region = first(Major_RGI_Region),
            hma = str_sub(first(glacier_and_lake), 1, 8) %in% HMA_PREFIX,
            external = any(external_area),
            first_year = min(Image_date_before_dec), .groups = "drop")

SUBSETS <- list(
  all            = lake_info$glacier_and_lake,
  no_HMA         = lake_info$glacier_and_lake[!lake_info$hma],
  no_external    = lake_info$glacier_and_lake[!lake_info$external],
  no_late_start  = lake_info$glacier_and_lake[lake_info$first_year <= LATE_START_YEAR + 1])

pct <- function(x) round(100 * mean(x, na.rm = TRUE), 1)

key_numbers <- function(a, c, pk) {
  a_old <- classify_trends(a, strict = FALSE)
  a_new <- classify_trends(a, strict = TRUE)
  tibble(
    n_lakes = nrow(a),
    pct_bp_old            = pct(a_old$bp),
    pct_bp_strict         = pct(a_new$bp),
    pct_incr_decr_old     = pct(a_old$trend_class_sign == "Increase -> decrease"),
    pct_incr_decr_strict  = pct(a_new$trend_class_credible == "Increase -> decrease"),
    pct_currently_decr    = pct(a_new$current_trend == "decreasing"),
    pct_currently_incr    = pct(a_new$current_trend == "increasing"),
    pct_freq_increasing   = pct(c$pct_change_lower > 0),
    pct_freq_decreasing   = pct(c$pct_change_upper < 0),
    median_freq           = round(median(c$freq_at_xbar_median), 2),
    pct_peak_1980s = pct(pk$decade == "1980s"), pct_peak_1990s = pct(pk$decade == "1990s"),
    pct_peak_2000s = pct(pk$decade == "2000s"), pct_peak_2010s = pct(pk$decade == "2010s"),
    pct_peak_2020s = pct(pk$decade == "2020s"),
    pct_peak_within_record = pct(pk$peak_position == "within record"),
    pct_peak_at_start      = pct(pk$peak_position == "at or before record start"),
    pct_peak_at_end        = pct(pk$peak_position == "at or after record end"),
    mean_p_peak   = round(100 * mean(a$p_peak, na.rm = TRUE), 1),     # expected % of lakes with a peak
    mean_p_trough = round(100 * mean(a$p_trough, na.rm = TRUE), 1),
    n_p_peak_gt09   = sum(a$p_peak > 0.9, na.rm = TRUE),
    n_p_trough_gt09 = sum(a$p_trough > 0.9, na.rm = TRUE),
    median_peak_area_1980s = median(pk$peak_area[pk$decade == "1980s"]),
    median_peak_area_2020s = median(pk$peak_area[pk$decade == "2020s"]))
}

summary_tab <- list()
for (sn in SCENARIOS$scenario) {
  od <- file.path(DIRS$results, sn)
  if (!file.exists(file.path(od, "area_stats.RDS"))) next
  a <- readRDS(file.path(od, "area_stats.RDS"))
  cs <- readRDS(file.path(od, "count_stats.RDS"))   # not "c": would mask base::c()
  pk <- readRDS(file.path(od, "peaks.RDS"))
  for (ss in names(SUBSETS)) {
    L <- SUBSETS[[ss]]
    summary_tab[[paste(sn, ss)]] <- key_numbers(filter(a, glacier_and_lake %in% L),
                                                filter(cs, glacier_and_lake %in% L),
                                                filter(pk, glacier_and_lake %in% L)) %>%
      mutate(scenario = sn, subset = ss, .before = 1)
  }
}
summary_tab <- bind_rows(summary_tab)
write_csv(summary_tab, file.path(DIRS$results, "sensitivity_summary.csv"))

# ---- Population level: are peaks more common than troughs? ------------------------
# For each mixture draw, the number of lakes per shape class is counted (lake-level
# uncertainty is propagated). Under monotonic evolution, spurious interior extrema
# from noise are equally likely peaks or troughs (theta ~ 0.5); theta > 0.5 points
# to a widespread rise-and-fall pattern. Lakes are treated as independent.
groups <- c(SUBSETS, split(lake_info$glacier_and_lake, paste0("region: ", lake_info$region)))
population <- map_dfr(names(groups), function(g) {
  keep <- rownames(shape_D) %in% groups[[g]]
  if (sum(keep) < 3) return(NULL)
  population_shapes(shape_D[keep, , drop = FALSE]) %>% mutate(group = g, .before = 1)
})
write_csv(population, file.path(DIRS$results, "population_shapes.csv"))
if (nrow(population)) print(population %>% filter(quantity %in% c("share_peak", "share_trough", "theta_peak_vs_trough",
                                            "P(n_peak > n_trough)")), n = Inf, width = Inf)
print(summary_tab, n = Inf, width = Inf)

# How many lakes changed their selected model compared with the old analysis?
old_files <- list.files(file.path(BASE_DIR, "stats_area"), pattern = "RGI60", full.names = TRUE)
if (length(old_files)) {
  old <- bind_rows(lapply(old_files, readRDS)) %>% select(glacier_and_lake, old_model = best_model)
  changed <- winners %>% left_join(old, by = "glacier_and_lake") %>%
    mutate(old_model = str_replace_all(old_model, c("fit\\.pw\\.lin\\.quad" = "pw_lin_quad",
                                                    "fit\\.pw\\.quad\\.lin" = "pw_quad_lin",
                                                    "fit\\.pw\\.quadratic" = "pw_quadratic",
                                                    "fit\\.pw\\.linear" = "pw_linear",
                                                    "fit\\.quadratic" = "quadratic",
                                                    "fit\\.linear" = "linear")))
  write_csv(changed, file.path(DIRS$results, "model_changes_vs_old.csv"))
  print(count(changed, old_model, area_model))
  message(sum(changed$old_model != changed$area_model, na.rm = TRUE),
          " lakes selected a different area model than in the submitted version.")
}
