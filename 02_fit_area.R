################################################################################
## 02_fit_area.R -- fits the six lake-area models for every lake.
## Fits (incl. LOO) are stored in DIRS$fits_area and only refitted if data,
## formula, priors or settings change (brms file_refit = "on_change").
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))

dat_all <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
lakes <- unique(dat_all$glacier_and_lake)

# Compile each model once (main process); workers reuse the compiled models.
make_templates("area", AREA_MODELS, prep_area_data(filter(dat_all, glacier_and_lake == lakes[1]))$dat)

cl <- makeCluster(N_WORKERS, outfile = file.path(REV_DIR, "worker_log.txt")); registerDoParallel(cl)

log <- foreach(lk = lakes, .errorhandling = "pass") %dopar% {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
  site <- dat_all %>% filter(glacier_and_lake == lk)
  pr <- prep_area_data(site)
  for (m in AREA_MODELS) fit_area_model(m, pr$dat, fit_path(DIRS$fits_area, lk, m))
  lk
}
stopCluster(cl)

failed <- log[sapply(log, inherits, "error")]
message(length(lakes) - length(failed), " lakes fitted; ", length(failed), " failed.")
if (length(failed)) print(sapply(failed, conditionMessage))
