################################################################################
## 05_dependence.R
## Tests whether jokulhlaup size and frequency are dependent WITHIN lakes, after
## removing the long-term trends in both (otherwise common trends create a
## spurious correlation). Uses only events from DEP_START_YEAR onwards, when
## missed events (which would lengthen apparent intervals) are rare.
##
##  size      : residual of the pre-jokulhlaup area from the LINEAR area model of
##              each lake (standardised scale), for all lakes
##  frequency : relative refilling interval = time since the previous drainage
##              x expected annual rate lambda(t) of the selected ZIP model
##              (= 1 if the interval equals the expected one)
## Regression: Bayesian, Student-t likelihood, standard priors (as all other models
## of this study), one pooled model; results as posterior median, 95% credible
## interval, P(slope > 0) and Bayes R2. Per-lake Spearman correlations as a
## descriptive check. Figure (Extended Data Fig. 9): 24_ed_dependence.R.
## Run after 04_select_hazard.R.
################################################################################

source("00_config.R")
source(file.path(SCRIPT_DIR, "helpers.R"))
library(patchwork)

dat_all <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
winners <- readRDS(file.path(DIRS$results, "base", "winners.RDS"))

dep <- lapply(seq_len(nrow(winners)), function(i) {
  w <- winners[i, ]
  cm <- w[[paste0("count_model_", MAIN_COUNT_VARIANT)]]   # selected count model, main variant
  if (is.na(w$area_model) || is.na(cm)) return(NULL)
  site <- dat_all %>% filter(glacier_and_lake == w$glacier_and_lake) %>% arrange(Image_date_before_dec)
  pr <- prep_area_data(site)
  # Residuals from the LINEAR area model for all lakes (not the selected model): a
  # quadratic or breakpoint trend could partly follow phases of large jokulhlaups
  # and absorb some of the coupling we want to measure.
  fa <- load_fit(fit_path(DIRS$fits_area, w$glacier_and_lake, "linear"))
  if (is.null(fa)) return(NULL)
  fc <- load_fit(fit_path(DIRS$fits_count, w$glacier_and_lake, cm, paste0("__", MAIN_COUNT_VARIANT)))
  ep <- apply(posterior_epred(fa, newdata = as.data.frame(pr$dat)), 2, median)
  lam <- apply(posterior_linpred(fc, newdata = data.frame(x_scale = pr$dat$x_scale),
                                 dpar = "mu", transform = TRUE), 2, median)
  tibble(glacier_and_lake = w$glacier_and_lake,
         Major_RGI_Region = site$Major_RGI_Region[1],
         t_before = site$Image_date_before_dec,
         t_after  = site$Image_date_after_dec,
         t_prev_after = lag(site$Image_date_after_dec),
         t_prev_before = lag(site$Image_date_before_dec),
         area = site$Lake_area_before,
         resid = pr$dat$y_scale - ep,
         lambda = lam) %>%
    mutate(dt = t_before - t_prev_after,   # refilling interval [yr]
           rel_dt = dt * lambda)           # relative to the expected interval
}) %>% bind_rows()

d <- dep %>% filter(t_prev_before >= DEP_START_YEAR, dt > 0)
message(nrow(d), " event pairs from ", n_distinct(d$glacier_and_lake), " lakes since ", DEP_START_YEAR)

# ---- Bayesian regression (Student-t, standard priors, as all other models) ----------
# resid ~ Student-t(nu, mu, sigma); mu = intercept + slope * log(relative interval).
# One pooled model, no lake effects: both variables are already relative to each
# lake's own trend (residual from the lake's area model; interval relative to the
# lake's expected interval), so the slope describes the coupling within lakes.
# Priors: student_t(3, 0, 2.5) for intercept, slope and sigma; gamma(2, 0.1) for nu.
pri <- c(prior(student_t(3, 0, 2.5), class = "Intercept"), prior(student_t(3, 0, 2.5), class = "b"),
         prior(student_t(3, 0, 2.5), class = "sigma"), prior(gamma(2, 0.1), class = "nu"))
d <- d %>% mutate(lrel = log(rel_dt))
m_pool <- brm(bf(resid ~ lrel), data = d, family = student(), prior = pri,
              iter = MCMC$iter, warmup = MCMC$warmup, chains = MCMC$chains, cores = MCMC$chains,
              seed = MCMC$seed, control = CTRL_AREA, refresh = 0)

b <- as_draws_df(m_pool)$b_lrel
slope <- tibble(n_pairs = nrow(d), n_lakes = n_distinct(d$glacier_and_lake),
                slope = median(b), lower = quantile(b, 0.025), upper = quantile(b, 0.975),
                p_positive = mean(b > 0), rhat_max = max(rhat(m_pool), na.rm = TRUE))
# Share of the variance in lake size explained by the refilling interval (Bayes R2,
# Gelman et al. 2019, per posterior draw)
r2 <- quantile(bayes_R2(m_pool, summary = FALSE)[, 1], c(0.5, 0.025, 0.975))
# (unname + !!: inside mutate(), the new column "r2" would otherwise mask the vector r2)
slope <- slope %>% mutate(r2 = !!unname(r2[1]), r2_lo = !!unname(r2[2]), r2_hi = !!unname(r2[3]))
print(slope, width = Inf)
write_csv(slope, file.path(DIRS$results, "dependence_slope.csv"))

# Per-lake Spearman correlations (lakes with >= 5 pairs; descriptive, no tests)
per_lake <- d %>%
  group_by(glacier_and_lake, Major_RGI_Region) %>%
  filter(n() >= 5) %>%
  summarise(n = n(), rho = suppressWarnings(cor(resid, rel_dt, method = "spearman")), .groups = "drop")
message("Lakes with >= 5 pairs: ", nrow(per_lake), "; median rho = ", round(median(per_lake$rho, na.rm = TRUE), 2),
        "; rho > 0 in ", sum(per_lake$rho > 0, na.rm = TRUE))

saveRDS(list(pairs = d, per_lake = per_lake, m_pool = m_pool, slope = slope),
        file.path(DIRS$results, "dependence.RDS"))

# ---- Figure ----------------------------------------------------------------------------
# Extended Data Fig. 9 is drawn by 24_ed_dependence.R from dependence.RDS.
