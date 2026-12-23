################################################################################
## 07c_migration.R
##
## Question: does retreat of the ice-dam front explain growth and shrinkage of
## ice-dammed lakes, beyond lake-level lowering (inlet migration), ice velocity and
## glacier mass balance?
##
## Unit of analysis: trend segment of pre-jokulhlaup lake area (trend_segments():
## "full", or "pre"/"post" around a breakpoint inside the record; same segments as
## Fig. 2 and 07a/b/d/e).
##
## Rationale:
##  - All rates come from the posteriors of the Bayesian models already fitted,
##    not from new OLS slopes: the lake-area change from the elpd4-selected area
##    model (02/04), the front and inlet displacement from the segment fits of 07a.
##    So the regression uses exactly the trends shown in Fig. 2 and the profiles.
##  - Each rate enters with its posterior uncertainty (brms measurement-error terms:
##    se() for the response, me() for front and inlet rates). Poorly constrained
##    segments (few outlines, short segments) automatically get less weight.
##    se()/me() assume normal measurement errors, so the posterior SD is passed;
##    the script checks how well SD and 95% interval agree (columns *_sd_ci_ratio,
##    = SD / (interval width / 3.92), 1 for a normal posterior) and reports
##    segments with clearly skewed posteriors.
##  - Relative area change uses the MEAN of start and end area as denominator, so
##    that growth and shrinkage are symmetric (relative to the start area, small
##    starting lakes get very large percentages).
##  - Response and predictors are standardised: coefficients are comparable and are
##    reported back-transformed as "% per year of lake-area change per 1 SD of the
##    predictor", with 95% credible interval and P(beta > 0).
##  - Student-t likelihood (as the area models): robust to single extreme segments.
##  - m1-m3 are compared on the SAME segments (those with velocity and mass
##    balance), so that changes in the front effect are not caused by a different
##    sample. m0 and m1 are also fitted on all segments.
##  - Segments are treated as independent (pre and post segments of one lake too);
##    to be stated as an assumption in the Methods.
##
## Inputs : results/base/winners.RDS, area_stats.RDS (04); fits_area/ (02);
##          data/lakes_analysis.RDS (01); results/ice_front/erosion_draws.RDS,
##          front_coords.RDS (07a); velocities_obs.RDS, mwe_segments.RDS (07b)
## Outputs: results/migration_segments.csv/.RDS   one row per segment (all rates with
##                                                median, SD, 95% interval)
##          results/migration_regression.csv      coefficients of all models
##          results/migration_fits.RDS            the brms fits
##          (figure: 20_ed_migration_regression.R)
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))
library(patchwork)

dat_all  <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
winners  <- readRDS(file.path(DIRS$results, "base", "winners.RDS"))
segments <- trend_segments(readRDS(file.path(DIRS$results, "base", "area_stats.RDS"))) %>%
  left_join(distinct(dat_all, glacier_and_lake, Major_RGI_Region), by = "glacier_and_lake")

# Posterior summary of a vector of draws: median, SD, 95% interval, SD / (width/3.92)
summ <- function(v, prefix) {
  nm <- paste0(prefix, c("", "_sd", "_lo", "_hi", "_sd_ci_ratio"))
  v <- v[is.finite(v)]
  if (length(v) < 100) return(setNames(as.list(rep(NA_real_, 5)), nm))
  q <- unname(quantile(v, c(0.025, 0.5, 0.975)))
  setNames(list(q[2], sd(v), q[1], q[3], sd(v) / ((q[3] - q[1]) / 3.92)), nm)
}

# ---- 1. Lake-area change per segment from the selected area model ---------------------
# mu(t) = posterior trend of pre-jokulhlaup lake area (sigma, the scatter of single
# jokulhlaups around the trend, is not included).
# rate = (mu(t1) - mu(t0)) / mean(mu(t0), mu(t1)) / (t1 - t0) * 100   [% / yr]
area_rates <- lapply(split(segments, segments$glacier_and_lake), function(s) {
  lake <- s$glacier_and_lake[1]
  w <- winners %>% filter(glacier_and_lake == lake)
  if (nrow(w) == 0 || is.na(w$area_model)) return(NULL)
  fa <- load_fit(fit_path(DIRS$fits_area, lake, w$area_model))
  if (is.null(fa)) return(NULL)
  sc <- prep_area_data(filter(dat_all, glacier_and_lake == lake))$sc
  bind_rows(lapply(seq_len(nrow(s)), function(i) {
    xs <- (c(s$t0[i], s$t1[i]) - sc$x_mean) / sc$x_sd
    mu <- posterior_linpred(fa, newdata = area_newdata(xs, sc), transform = TRUE) * sc$y_sd + sc$y_mean
    m  <- (mu[, 1] + mu[, 2]) / 2
    r  <- ifelse(m > 0, 100 * (mu[, 2] - mu[, 1]) / m / (s$t1[i] - s$t0[i]), NA_real_)
    as_tibble(c(list(glacier_and_lake = lake, segment = s$segment[i], area_model = w$area_model,
                     area_mean_m2 = median(m)), summ(r, "area_rate")))
  }))
}) %>% bind_rows()

# ---- 2. Front and inlet displacement rates per segment (07a posteriors) ------------
# erosion_draws: displacement over the segment (post_diff, m) / segment length (yr).
# front > 0: front moves down-glacier (dam retreats, lake can extend);
# back  > 0: upstream end moves down-glacier (lake level lowers).
fb_rates <- readRDS(file.path(DIRS$front, "erosion_draws.RDS")) %>%
  mutate(which = ifelse(startsWith(series, "front"), "front", "back"),
         rate = post_diff / obs_period) %>%
  group_by(glacier_and_lake, segment, which) %>%
  summarise(s = list(as_tibble(summ(rate, "rate"))), .groups = "drop") %>%
  unnest(s) %>%
  pivot_wider(names_from = which, values_from = starts_with("rate"), names_glue = "{which}_{.value}")

# Mean lake length along the centreline (for the consistency check m0)
len <- readRDS(file.path(DIRS$front, "front_coords.RDS")) %>%
  inner_join(select(segments, glacier_and_lake, segment, t0, t1), by = "glacier_and_lake",
             relationship = "many-to-many") %>%
  filter(t >= t0, t <= t1) %>%
  group_by(glacier_and_lake, segment) %>%
  summarise(lake_length_m = mean(front_cum_dist_m - back_cum_dist_m), .groups = "drop")

# ---- 3. Ice velocity and mass balance per segment (07b) -------------------------------
vel <- readRDS(file.path(DIRS$front, "velocities_obs.RDS")) %>% filter(velocity <= VEL_MAX, velocity > 0)
vel_seg <- segments %>% select(glacier_and_lake, segment, t0, t1) %>%
  inner_join(vel, by = "glacier_and_lake", relationship = "many-to-many") %>%
  filter(year >= floor(t0), year <= ceiling(t1)) %>%
  group_by(glacier_and_lake, segment) %>%
  summarise(velocity = mean(velocity), n_velocity = n(), .groups = "drop")
mwe_seg <- readRDS(file.path(DIRS$front, "mwe_segments.RDS")) %>%
  filter(n > 0) %>% select(glacier_and_lake, segment, mwe = mwe_mean, n_mwe_years = n)

# ---- 4. Segment table ------------------------------------------------------------------
seg <- segments %>%
  inner_join(area_rates, by = c("glacier_and_lake", "segment")) %>%
  inner_join(fb_rates,   by = c("glacier_and_lake", "segment")) %>%
  left_join(len,     by = c("glacier_and_lake", "segment")) %>%
  left_join(vel_seg, by = c("glacier_and_lake", "segment")) %>%
  left_join(mwe_seg, by = c("glacier_and_lake", "segment")) %>%
  mutate(length_rate    = 100 * (front_rate - back_rate) / lake_length_m,                    # % / yr
         length_rate_sd = 100 * sqrt(front_rate_sd^2 + back_rate_sd^2) / lake_length_m) %>%
  filter(is.finite(area_rate), is.finite(front_rate), is.finite(back_rate),
         area_rate_sd > 0, front_rate_sd > 0, back_rate_sd > 0)
saveRDS(seg, file.path(DIRS$results, "migration_segments.RDS"))
write_csv(seg, file.path(DIRS$results, "migration_segments.csv"))

skewed <- seg %>% filter(if_any(ends_with("sd_ci_ratio"), ~ .x < 0.8 | .x > 1.25))
message(nrow(seg), " segments from ", n_distinct(seg$glacier_and_lake), " lakes; ",
        sum(is.finite(seg$velocity) & is.finite(seg$mwe)), " with velocity and mass balance; ",
        nrow(skewed), " with clearly non-normal rate posteriors ",
        "(SD and 95% interval disagree by > 25%: the normal approximation in se()/me() is rough there).")

# ---- 5. Bayesian measurement-error regressions ------------------------------------------
# Standardise y and predictors (mean 0, SD 1) within each sample; their
# uncertainties are divided by the same SD.
zs <- function(d) {
  m <- function(v) mean(v, na.rm = TRUE); s <- function(v) sd(v, na.rm = TRUE)
  d %>% mutate(
    y  = (area_rate - m(area_rate)) / s(area_rate),        y_se  = area_rate_sd / s(area_rate),
    zf = (front_rate - m(front_rate)) / s(front_rate),     zf_se = front_rate_sd / s(front_rate),
    zb = (back_rate - m(back_rate)) / s(back_rate),        zb_se = back_rate_sd / s(back_rate),
    zl = (length_rate - m(length_rate)) / s(length_rate),  zl_se = length_rate_sd / s(length_rate),
    zv = (log10(velocity) - m(log10(velocity))) / s(log10(velocity)),
    zm = (mwe - m(mwe)) / s(mwe))
}
d_all  <- zs(seg)
d_comp <- zs(filter(seg, is.finite(velocity), is.finite(mwe)))   # same sample for m1-m3

# Weakly informative priors on the standardised scale; nu as in the area models.
# meanme/sdme: mean and SD of the latent true predictor values of me() terms.
pri <- c(prior(student_t(3, 0, 1), class = "Intercept"), prior(student_t(3, 0, 1), class = "b"),
         prior(student_t(3, 0, 1), class = "sigma"), prior(gamma(2, 0.1), class = "nu"),
         prior(normal(0, 1), class = "meanme"), prior(student_t(3, 0, 1), class = "sdme"))

specs <- tribble(
  ~model, ~sample,    ~formula,
  "m0",   "all",      bf(y | se(y_se, sigma = TRUE) ~ me(zl, zl_se)),
  "m1",   "all",      bf(y | se(y_se, sigma = TRUE) ~ me(zf, zf_se) + me(zb, zb_se)),
  "m1",   "complete", bf(y | se(y_se, sigma = TRUE) ~ me(zf, zf_se) + me(zb, zb_se)),
  "m2",   "complete", bf(y | se(y_se, sigma = TRUE) ~ me(zf, zf_se) + me(zb, zb_se) + zv),
  "m3",   "complete", bf(y | se(y_se, sigma = TRUE) ~ me(zf, zf_se) + me(zb, zb_se) + zv + zm))
# m0: consistency check (lake gets longer along the centreline -> larger area)
# m1: ice-front retreat and inlet migration; m2: + ice velocity; m3: + mass balance
term_names <- c(zfzf_se = "Ice-front retreat", zbzb_se = "Inlet migration (lake-level lowering)",
                zlzl_se = "Change in lake length", zv = "Ice velocity (log)", zm = "Mass balance")

fits <- list(); coefs <- list()
for (i in seq_len(nrow(specs))) {
  d <- if (specs$sample[i] == "all") d_all else d_comp
  key <- paste(specs$model[i], specs$sample[i], sep = "_")
  if (nrow(d) < 15) { message("Skipped ", key, ": only ", nrow(d), " segments"); next }
  # same formula as an earlier model (m1 on both samples): reuse the compiled model
  same <- Filter(function(g) identical(deparse(formula(g)$formula), deparse(specs$formula[[i]]$formula)), fits)
  f <- if (length(same)) update(same[[1]], newdata = d, recompile = FALSE, seed = MCMC$seed, refresh = 0) else
    brm(specs$formula[[i]], data = d, family = student(), prior = pri, save_pars = save_pars(latent = TRUE),
        iter = 4000, warmup = 1000, chains = 4, cores = 4, seed = MCMC$seed,
        control = list(adapt_delta = 0.99, max_treedepth = 12), refresh = 0)
  fits[[key]] <- f
  # Back-transform to % / yr of lake-area change per 1 SD of the predictor
  dr <- as_draws_df(f)
  bcols <- setdiff(grep("^b(sp)?_", names(dr), value = TRUE), "b_Intercept")
  np <- nuts_params(f)
  r2 <- tryCatch(median(bayes_R2(f, summary = FALSE)), error = function(e) NA_real_)
  y_sd <- sd(d$area_rate)
  coefs[[key]] <- bind_rows(lapply(bcols, function(b) {
    v <- dr[[b]] * y_sd
    tibble(model = specs$model[i], sample = specs$sample[i], n_segments = nrow(d),
           n_lakes = n_distinct(d$glacier_and_lake),
           term = term_names[sub("^bsp_me|^b_", "", b)],
           median = median(v), lower = quantile(v, 0.025), upper = quantile(v, 0.975),
           p_positive = mean(v > 0), bayes_r2 = r2,
           rhat_max = max(rhat(f), na.rm = TRUE),
           ess_bulk = posterior::ess_bulk(posterior::extract_variable_matrix(dr, b)),  # this coefficient only
           n_divergent = sum(np$Value[np$Parameter == "divergent__"]))
  }))
}
coef_tab <- bind_rows(coefs)
if (nrow(coef_tab) == 0) stop("No regression fitted (too few segments); segment table written.")
saveRDS(fits, file.path(DIRS$results, "migration_fits.RDS"))
write_csv(coef_tab, file.path(DIRS$results, "migration_regression.csv"))
print(coef_tab %>% select(model, sample, n_segments, term, median, lower, upper, p_positive, bayes_r2, rhat_max, ess_bulk),
      n = Inf, width = Inf)

# ---- 6. Figure ----------------------------------------------------------------------
# Extended Data Fig. 4 is drawn by 20_ed_migration_regression.R from
# migration_segments.RDS and migration_regression.csv.
