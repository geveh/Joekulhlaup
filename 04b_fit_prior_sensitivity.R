################################################################################
## 04b_fit_prior_sensitivity.R
## Refits only the SELECTED area and count model of each lake with prior scales
## multiplied by PRIOR_SCALES. Run after 04_select_hazard.R has produced
## results/base/winners.RDS; afterwards run 04 again for the prior scenarios.
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))

dat_all <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
winners <- readRDS(file.path(DIRS$results, "base", "winners.RDS"))

# Compile the needed models once for each prior scale (main process).
site1 <- filter(dat_all, glacier_and_lake == winners$glacier_and_lake[1])
pr1 <- prep_area_data(site1)
make_templates("area",  na.omit(unique(winners$area_model)), pr1$dat, PRIOR_SCALES)
cm_col <- paste0("count_model_", MAIN_COUNT_VARIANT)   # selected count model of the main variant
make_templates("count", na.omit(unique(winners[[cm_col]])),
               prep_count_data(site1, pr1$sc, MAIN_COUNT_VARIANT), PRIOR_SCALES)

cl <- makeCluster(N_WORKERS, outfile = file.path(REV_DIR, "worker_log.txt")); registerDoParallel(cl)

log <- foreach(i = seq_len(nrow(winners)), .errorhandling = "pass") %dopar% {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
  w <- winners[i, ]
  site <- dat_all %>% filter(glacier_and_lake == w$glacier_and_lake)
  pr <- prep_area_data(site)
  cd <- prep_count_data(site, pr$sc, MAIN_COUNT_VARIANT)
  for (s in PRIOR_SCALES) {
    sfx <- paste0("__prior", s)
    if (!is.na(w$area_model))
      fit_area_model(w$area_model, pr$dat, fit_path(DIRS$fits_prior, w$glacier_and_lake, w$area_model, sfx), s = s)
    cm <- w[[cm_col]]
    if (!is.na(cm))
      fit_count_model(cm, cd, fit_path(DIRS$fits_prior, w$glacier_and_lake, cm,
                                       paste0("__", MAIN_COUNT_VARIANT, sfx)), s = s)
  }
  w$glacier_and_lake
}
stopCluster(cl)
message(sum(sapply(log, inherits, "error")), " lakes failed.")
