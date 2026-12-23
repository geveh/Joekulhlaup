################################################################################
## 03_fit_counts.R -- fits both ZIP models for every lake and both count variants
##   full       : zeros from 1984 (HMA: 1990) to 2025 (HMA: 2024), as before
##   from_first : zeros only from the year of the first mapped jokulhlaup
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))

dat_all <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
lakes <- unique(dat_all$glacier_and_lake)

# Compile each model once (main process); workers reuse the compiled models.
site1 <- filter(dat_all, glacier_and_lake == lakes[1])
make_templates("count", COUNT_MODELS, prep_count_data(site1, prep_area_data(site1)$sc, "full"))

cl <- makeCluster(N_WORKERS, outfile = file.path(REV_DIR, "worker_log.txt")); registerDoParallel(cl)

log <- foreach(lk = lakes, .errorhandling = "pass") %dopar% {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
  site <- dat_all %>% filter(glacier_and_lake == lk)
  sc <- prep_area_data(site)$sc        # x scaling as in the area models
  for (v in COUNT_VARIANTS) {
    cd <- prep_count_data(site, sc, v)
    for (m in COUNT_MODELS) fit_count_model(m, cd, fit_path(DIRS$fits_count, lk, m, paste0("__", v)))
  }
  lk
}
stopCluster(cl)

failed <- log[sapply(log, inherits, "error")]
message(length(lakes) - length(failed), " lakes fitted; ", length(failed), " failed.")
if (length(failed)) print(sapply(failed, conditionMessage))
