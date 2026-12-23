################################################################################
## helpers.R -- functions shared by 02-05. Source after 00_config.R.
################################################################################

# ---- Data preparation ---------------------------------------------------------

# Calendar years of the count series of a lake (see HMA_YEARS_ONLY_EXTERNAL)
years_for_site <- function(site) {
  hma <- str_sub(site$glacier_and_lake[1], 1, 8) %in% HMA_PREFIX
  use_hma <- if (HMA_YEARS_ONLY_EXTERNAL) hma && any(site$external_area) else hma
  if (use_hma) YEARS_HMA else YEARS_DEFAULT
}

prep_area_data <- function(site) {
  site <- site %>% arrange(Image_date_before_dec)
  dat <- tibble(x = site$Image_date_before_dec,
                y = site$Lake_area_before,
                err = site$Lake_area_before_err)
  sc <- list(x_mean = mean(dat$x), x_sd = sd(dat$x),
             y_mean = mean(dat$y), y_sd = sd(dat$y),
             x_first = min(dat$x), x_last = max(dat$x))
  dat <- dat %>% mutate(x_scale   = (x - sc$x_mean) / sc$x_sd,
                        y_scale   = (y - sc$y_mean) / sc$y_sd,
                        err_scale = err / sc$y_sd)
  sc$x_first_scale <- min(dat$x_scale)
  sc$x_last_scale  <- max(dat$x_scale)
  sc$err_scale_med <- median(dat$err_scale)
  list(dat = dat, sc = sc)
}

prep_count_data <- function(site, sc, variant = "full") {
  yrs <- years_for_site(site)
  if (variant == "from_first") yrs <- yrs[yrs >= floor(sc$x_first)]
  ev <- tibble(x = floor(site$Image_date_before_dec)) %>% count(x, name = "y")
  tibble(x = yrs) %>%
    left_join(ev, by = "x") %>%
    mutate(y = replace_na(y, 0L),
           x_scale = (x - sc$x_mean) / sc$x_sd)
}

# newdata for area predictions (err_scale is required by se() but not used by epred)
area_newdata <- function(x_scale, sc) data.frame(x_scale = x_scale, err_scale = sc$err_scale_med)

# ---- Area models --------------------------------------------------------------

area_formula <- function(model, me = USE_AREA_ERROR) {
  lhs <- if (me) "y_scale | se(err_scale, sigma = TRUE)" else "y_scale"
  f <- function(rhs) as.formula(paste(lhs, "~", rhs))
  switch(model,
    linear       = bf(f("x_scale")),
    quadratic    = bf(f("x_scale + I(x_scale^2)")),
    pw_linear    = bf(f("y0 + bL * (x_scale - x0) * (x_scale <= x0) + bR * (x_scale - x0) * (x_scale > x0)"),
                      y0 ~ 1, bL ~ 1, bR ~ 1, x0 ~ 1, nl = TRUE),
    pw_lin_quad  = bf(f("y0 + bL * (x_scale - x0) * (x_scale <= x0) + aR * (x_scale - x0)^2 * (x_scale > x0)"),
                      y0 ~ 1, bL ~ 1, aR ~ 1, x0 ~ 1, nl = TRUE),
    pw_quad_lin  = bf(f("y0 + aL * (x_scale - x0)^2 * (x_scale <= x0) + bR * (x_scale - x0) * (x_scale > x0)"),
                      y0 ~ 1, aL ~ 1, bR ~ 1, x0 ~ 1, nl = TRUE),
    pw_quadratic = bf(f("y0 + aL * (x_scale - x0)^2 * (x_scale <= x0) + aR * (x_scale - x0)^2 * (x_scale > x0)"),
                      y0 ~ 1, aL ~ 1, aR ~ 1, x0 ~ 1, nl = TRUE))
}

# s scales the regression priors (prior sensitivity). The breakpoint prior,
# sigma and nu are kept fixed.
area_prior <- function(model, s = 1) {
  st <- sprintf("student_t(3, 0, %s)", 2.5 * s)
  common <- c(prior_string("student_t(3, 0, 2.5)", class = "sigma"),
              prior_string("gamma(2, 0.1)", class = "nu"))
  if (model %in% c("linear", "quadratic")) {
    return(c(prior_string(st, class = "Intercept"), prior_string(st, class = "b"), common))
  }
  nlp <- switch(model,
                pw_linear    = c("y0", "bL", "bR"),
                pw_lin_quad  = c("y0", "bL", "aR"),
                pw_quad_lin  = c("y0", "aL", "bR"),
                pw_quadratic = c("y0", "aL", "aR"))
  c(do.call(base::c, lapply(nlp, function(p) prior_string(st, nlpar = p))),
    prior_string("student_t(3, 0, 2.5)", nlpar = "x0", lb = -1.5, ub = 1.5),
    common)
}

# ---- Fitting with precompiled templates and a signature cache ----------------
# Speed-up: compiling a brms/Stan model takes ~1 min, sampling these small data
# sets only seconds. Each model type is therefore compiled ONCE in the main
# process (make_templates(), a brmsfit with chains = 0 saved to disk). Workers
# load these templates and refit them to new data with
# update(..., recompile = FALSE); reloo() also reuses the compiled model.
# (Compiling in parallel workers is slow and failed in tests.)
# A fit is stored with a signature (hash of data, model, priors and MCMC
# settings) and only refitted if this signature changes.

if (!exists(".TEMPLATES")) .TEMPLATES <- new.env()   # survives re-sourcing in a worker

template_file <- function(kind, model, s) {
  dir.create(file.path(REV_DIR, "templates"), showWarnings = FALSE)
  file.path(REV_DIR, "templates",
            paste0(kind, "__", model, "__s", s, if (kind == "area") paste0("__me", USE_AREA_ERROR), ".rds"))
}

# Run in the main process before the parallel loop.
make_templates <- function(kind, models, dat, scales = 1) {
  for (m in models) for (s in scales) {
    f <- template_file(kind, m, s)
    if (file.exists(f)) next
    message("Compiling template ", basename(f))
    tmpl <- if (kind == "area") {
      brm(area_formula(m), data = dat, family = student(), prior = area_prior(m, s), chains = 0)
    } else {
      brm(count_formula(m), data = dat, family = zero_inflated_poisson(), prior = count_prior(m, s), chains = 0)
    }
    saveRDS(tmpl, f)
  }
}

get_template <- function(kind, model, s) {
  key <- basename(template_file(kind, model, s))
  if (is.null(.TEMPLATES[[key]])) {
    f <- template_file(kind, model, s)
    if (!file.exists(f)) stop("Template ", key, " missing: run make_templates() first.")
    .TEMPLATES[[key]] <- readRDS(f)
  }
  .TEMPLATES[[key]]
}

fit_cached <- function(file, sig, fitfun) {
  f <- paste0(file, ".rds")
  if (file.exists(f)) {
    fit <- readRDS(f)
    if (identical(attr(fit, "sig"), sig)) return(fit)
  }
  fit <- fitfun()
  attr(fit, "sig") <- sig
  saveRDS(fit, f)
  fit
}

fit_area_model <- function(model, dat, file, s = 1) {
  sig <- rlang::hash(list(dat, model, s, USE_AREA_ERROR, MCMC, CTRL_AREA))
  fit_cached(file, sig, function() {
    tmpl <- get_template("area", model, s)
    fit <- update(tmpl, newdata = dat, recompile = FALSE,
                  iter = MCMC$iter, warmup = MCMC$warmup, chains = MCMC$chains,
                  cores = MCMC$cores, seed = MCMC$seed, control = CTRL_AREA,
                  refresh = 0)
    add_criterion(fit, "loo", reloo = TRUE)     # exact refits for Pareto k > 0.7
  })
}

# ---- Count models -------------------------------------------------------------

count_formula <- function(model) switch(model,
  zip_const = bf(y ~ x_scale, zi ~ 1),
  zip_trend = bf(y ~ x_scale, zi ~ x_scale))

count_prior <- function(model, s = 1) {
  p <- c(prior_string(sprintf("normal(0, %s)", 0.8 * s), class = "Intercept"),
         prior_string(sprintf("normal(0, %s)", 0.3 * s), class = "b"),
         prior_string(sprintf("normal(0, %s)", 1.5 * s), class = "Intercept", dpar = "zi"))
  if (model == "zip_trend")
    p <- c(p, prior_string(sprintf("normal(0, %s)", 0.5 * s), class = "b", dpar = "zi"))
  p
}

fit_count_model <- function(model, dat, file, s = 1) {
  sig <- rlang::hash(list(dat, model, s, MCMC, CTRL_COUNT))
  fit_cached(file, sig, function() {
    tmpl <- get_template("count", model, s)
    fit <- update(tmpl, newdata = dat, recompile = FALSE,
                  iter = MCMC$iter, warmup = MCMC$warmup, chains = MCMC$chains,
                  cores = MCMC$cores, seed = MCMC$seed, control = CTRL_COUNT,
                  refresh = 0)
    add_criterion(fit, "loo", reloo = TRUE)
  })
}

fit_path <- function(dir, lake, model, suffix = "") {
  file.path(dir, paste0(lake_file_id(lake), "__", model, suffix))
}
load_fit <- function(path) {
  f <- paste0(path, ".rds")
  if (file.exists(f)) readRDS(f) else NULL
}

# ---- Model selection (corrected rule) -----------------------------------------
# Rule "elpd4": among converged models (Rhat <= RHAT_MAX), all models whose elpd_loo
# is less than 4 below the best model are indistinguishable (Sivula et al. 2022);
# the first (simplest) of them in the preference order is selected.

model_table <- function(fits) {
  fits <- fits[!sapply(fits, is.null)]
  cmp <- loo_compare(lapply(fits, function(f) f$criteria$loo))
  tibble(model = rownames(cmp),
         elpd_diff = cmp[, "elpd_diff"], se_diff = cmp[, "se_diff"],
         elpd_loo = cmp[, "elpd_loo"],
         rhat_max = sapply(rownames(cmp), function(m) max(rhat(fits[[m]]), na.rm = TRUE)),
         n_divergent = sapply(rownames(cmp), function(m)
           sum(nuts_params(fits[[m]]) %>% filter(Parameter == "divergent__") %>% pull(Value))),
         n_high_k = sapply(rownames(cmp), function(m)
           sum(fits[[m]]$criteria$loo$diagnostics$pareto_k > 0.7)))
}

select_model <- function(fits, pref, rule = SELECTION_RULE) {
  fits <- fits[!sapply(fits, is.null)]
  ok <- names(fits)[sapply(fits, function(f) max(rhat(f), na.rm = TRUE) <= RHAT_MAX)]
  ok <- pref[pref %in% ok]
  if (length(ok) == 0) return(NA_character_)
  if (length(ok) == 1) return(ok)
  cmp <- loo_compare(lapply(fits[ok], function(f) f$criteria$loo))
  d <- abs(cmp[, "elpd_diff"])
  if (rule != "elpd4") stop("Unknown SELECTION_RULE: ", rule)
  indist <- rownames(cmp)[d < 4]
  pref[pref %in% indist][1]
}

# ---- Shape of the lake-area trajectory -------------------------------------------
# Question: how probable is it that a lake rose and then fell (peak) within its
# observed record? Instead of using only the selected model, the trend curves of
# all six area models are classified draw by draw, and the models are averaged
# with LOO weights:
#  1. For each model, SHAPE_NDRAWS posterior draws of the trend mu(t) are evaluated
#     on a grid between the first and last observation (original units, m2).
#  2. Each draw is classified (classify_curves): "peak" = maximum inside the record
#     and more than the tolerance above both ends; "trough" = minimum inside and more
#     than the tolerance below both ends; otherwise "growing", "declining" or
#     "stable" by the change from start to end. Tolerance = SHAPE_TOL_FACTOR x median
#     mapping error of the lake (smaller differences cannot be resolved). All six
#     models have at most one interior extremum, so the classes are exclusive.
#  3. Model weights w_m ~ prior_m x exp(elpd_loo_m) (pseudo-BMA). The prior gives
#     the monotonic (linear) and the non-linear model classes equal weight
#     (SHAPE_PRIOR_MONOTONIC), shared equally among the CONVERGED non-linear models.
#     Without this, the five non-linear models would get 5/6 of the weight whenever
#     the data cannot distinguish the models. Non-converged models (Rhat > RHAT_MAX)
#     are excluded; if the linear model is among them, all remaining models get
#     equal prior weight (flagged by linear_used = FALSE).
#  4. P(class) = sum_m w_m * P(class | m). In addition, SHAPE_NDRAWS draws of the
#     mixture are returned for the population-level analysis in 04.

SHAPE_CLASSES <- c("peak", "trough", "growing", "declining", "stable")

classify_curves <- function(mu, tol) {
  n <- ncol(mu); r <- seq_len(nrow(mu))
  imax <- max.col(mu, ties.method = "first"); imin <- max.col(-mu, ties.method = "first")
  a0 <- mu[, 1]; a1 <- mu[, n]; mx <- mu[cbind(r, imax)]; mn <- mu[cbind(r, imin)]
  peak   <- imax > 1 & imax < n & (mx - a0) > tol & (mx - a1) > tol
  trough <- imin > 1 & imin < n & (a0 - mn) > tol & (a1 - mn) > tol
  net <- a1 - a0
  ifelse(peak, 1L, ifelse(trough, 2L, ifelse(net > tol, 3L, ifelse(net < -tol, 4L, 5L))))
}

shape_probs <- function(fits, sc, dat, seed = MCMC$seed) {
  set.seed(seed)
  fits <- fits[!sapply(fits, is.null)]
  fits <- fits[sapply(fits, function(f) max(rhat(f), na.rm = TRUE) <= RHAT_MAX)]
  if (!length(fits)) return(NULL)
  xs  <- seq(sc$x_first_scale, sc$x_last_scale, length.out = SHAPE_GRID)
  tol <- SHAPE_TOL_FACTOR * median(dat$err)
  nl  <- setdiff(names(fits), "linear")
  prior <- if (!"linear" %in% names(fits) || !length(nl)) rep(1 / length(fits), length(fits)) else
    ifelse(names(fits) == "linear", SHAPE_PRIOR_MONOTONIC, (1 - SHAPE_PRIOR_MONOTONIC) / length(nl))
  elpd <- sapply(fits, function(f) f$criteria$loo$estimates["elpd_loo", "Estimate"])
  w <- prior * exp(elpd - max(elpd)); w <- w / sum(w)
  cls <- lapply(fits, function(f) {
    mu <- posterior_epred(f, newdata = area_newdata(xs, sc), ndraws = min(SHAPE_NDRAWS, ndraws(f))) *
      sc$y_sd + sc$y_mean
    classify_curves(mu, tol)
  })
  p_m <- sapply(cls, function(v) tabulate(v, 5) / length(v))           # 5 classes x models
  p <- as.numeric(p_m %*% w)
  m_s <- sample(names(fits), SHAPE_NDRAWS, replace = TRUE, prob = w)    # mixture draws
  mix <- integer(SHAPE_NDRAWS)
  for (m in unique(m_s)) { i <- which(m_s == m); mix[i] <- sample(cls[[m]], length(i), replace = TRUE) }
  wt <- setNames(rep(0, length(AREA_MODELS)), paste0("w_", AREA_MODELS)); wt[paste0("w_", names(w))] <- w
  list(probs = bind_cols(tibble(p_peak = p[1], p_trough = p[2], p_growing = p[3],
                                p_declining = p[4], p_stable = p[5], shape_tol_m2 = tol,
                                n_models = length(fits),                 # converged models used
                                linear_used = "linear" %in% names(fits)), # FALSE: prior not class-balanced
                         as_tibble(as.list(wt))),
       draws = mix)
}

# Population level: for each mixture draw, count lakes per shape class
# (lakes x draws matrix of class codes). theta = share of peaks among lakes with an
# interior extremum; under monotonic evolution with noise, spurious peaks and
# troughs are equally likely (theta ~ 0.5).
population_shapes <- function(D) {
  N <- sapply(1:5, function(k) colSums(D == k)); colnames(N) <- SHAPE_CLASSES
  theta <- N[, "peak"] / pmax(N[, "peak"] + N[, "trough"], 1)
  row <- function(name, v) tibble(quantity = name, median = median(v),
                                  lower = unname(quantile(v, .025)), upper = unname(quantile(v, .975)))
  bind_rows(
    map_dfr(SHAPE_CLASSES, ~ row(paste0("n_", .x), N[, .x])),
    map_dfr(SHAPE_CLASSES, ~ row(paste0("share_", .x), N[, .x] / nrow(D))),
    row("theta_peak_vs_trough", theta),
    tibble(quantity = "P(n_peak > n_trough)", median = mean(N[, "peak"] > N[, "trough"]),
           lower = NA_real_, upper = NA_real_)) %>%
    mutate(n_lakes = nrow(D))
}


# ---- Area summary (port of mag_freq_hazard.R, same column names) ---------------

area_summary <- function(fit, model, site, sc) {
  draws <- as_draws_matrix(fit)
  pn <- colnames(draws); nd <- nrow(draws)
  has_linear <- any(pn %in% c("b_x_scale", "b_bL_Intercept", "b_bR_Intercept"))
  has_quad   <- any(pn %in% c("b_Ix_scaleE2", "b_aL_Intercept", "b_aR_Intercept"))
  has_x0     <- "b_x0_Intercept" %in% pn
  b1 <- b2 <- NULL
  if (has_x0) {
    bp <- as.numeric(draws[, "b_x0_Intercept"])
  } else if (has_quad) {
    b1 <- as.numeric(draws[, "b_x_scale"]); b2 <- as.numeric(draws[, "b_Ix_scaleE2"])
    bp <- -b1 / (2 * b2)
  } else {
    bp <- rep(mean(c(sc$x_last_scale, sc$x_first_scale)), nd)
  }
  bp_med <- median(bp)

  y_pred <- posterior_epred(fit, newdata = area_newdata(c(bp_med, sc$x_first_scale, sc$x_last_scale), sc))
  y_pred <- y_pred * sc$y_sd + sc$y_mean
  yp <- tibble(bp_y = y_pred[, 1], y_first = y_pred[, 2], y_last = y_pred[, 3],
               chng_first_obs_to_bp = 100 * (bp_y - y_first) / y_first,
               chng_first_obs_to_last_obs = 100 * (y_last - y_first) / y_first,
               chng_bp_to_last_obs = 100 * (y_last - bp_y) / bp_y)
  yp_sum <- yp %>% summarise(across(starts_with("chng"),
                 list(q025 = ~quantile(.x, 0.025, na.rm = TRUE),
                      q50  = ~quantile(.x, 0.5,   na.rm = TRUE),
                      q975 = ~quantile(.x, 0.975, na.rm = TRUE)), .names = "{.col}_{.fn}"))

  g <- function(nm, alt) if (nm %in% pn) as.numeric(draws[, nm]) else if (alt %in% pn) as.numeric(draws[, alt]) else rep(0, nd)
  aL <- g("b_aL_Intercept", "b_Ix_scaleE2"); bL <- g("b_bL_Intercept", "b_x_scale")
  aR <- g("b_aR_Intercept", "b_Ix_scaleE2"); bR <- g("b_bR_Intercept", "b_x_scale")
  xL <- bp - 1; xR <- bp + 1
  if (!has_x0 && has_quad) {
    slope_L <- b1 + 2 * b2 * xL; slope_R <- b1 + 2 * b2 * xR
  } else {
    slope_L <- bL + 2 * aL * (xL - bp); slope_R <- bR + 2 * aR * (xR - bp)
  }
  q <- function(v, p) as.numeric(quantile(v, p))
  pre_l <- q(slope_L, .025); pre_u <- q(slope_L, .975)
  post_l <- q(slope_R, .025); post_u <- q(slope_R, .975)
  no_bp <- !has_x0 && !has_quad
  to_year <- function(v) v * sc$x_sd + sc$x_mean

  tibble(
    Major_RGI_Region = site$Major_RGI_Region[1],
    Mountain_range_Region = site$Mountain_range_Region[1],
    RGI_Glacier_Id = site$RGI_Glacier_Id[1], Lake = site$Lake[1],
    glacier_and_lake = site$glacier_and_lake[1],
    Longitude = as.numeric(site$Longitude[1]), Latitude = as.numeric(site$Latitude[1]),
    first_obs = sc$x_first, last_obs = sc$x_last,
    n_obs = nrow(site), external_area = any(site$external_area),
    best_model = model,
    has_bp = if_else(model == "linear", "no", "yes"),
    # NEW: quadratic turning point counts as breakpoint only if its median lies
    # within the observed record (otherwise the curve is monotonic in the data)
    bp_within_record = if (no_bp) NA else between(bp_med, sc$x_first_scale, sc$x_last_scale),
    bp_loc_median = if (no_bp) NA_real_ else to_year(bp_med),
    bp_loc_lower  = if (no_bp) NA_real_ else to_year(q(bp, .025)),
    bp_loc_upper  = if (no_bp) NA_real_ else to_year(q(bp, .975)),
    bp_area_median = q(yp$bp_y, .5), bp_area_lower = q(yp$bp_y, .025), bp_area_upper = q(yp$bp_y, .975),
    pre_slope_median = median(slope_L), pre_slope_lower = pre_l, pre_slope_upper = pre_u,
    pre_type = ifelse(any(aL != 0), "quadratic", "linear"),
    pre_credible = !between(0, pre_l, pre_u),
    post_slope_median = median(slope_R), post_slope_lower = post_l, post_slope_upper = post_u,
    post_type = ifelse(any(aR != 0), "quadratic", "linear"),
    post_credible = !between(0, post_l, post_u),
    area_mean = sc$y_mean, area_sd = sc$y_sd, x_mean = sc$x_mean, x_sd = sc$x_sd
  ) %>% bind_cols(yp_sum)
}

# Trend classes as in magnitude_plot.R.
#  strict = FALSE: old definition (every non-linear winner counts as breakpoint model)
#  strict = TRUE : a quadratic turning point outside the observed record is not a
#                  breakpoint; such lakes are classified by the change from the first
#                  to the last observation.
#  trend_class_sign     = old rule (only the signs of the median slopes)
#  trend_class_credible = both segment slopes must be credible for a reversal
classify_trends <- function(area_stats, strict = FALSE) {
  area_stats %>%
    mutate(
      demoted = strict & has_bp == "yes" & !(bp_within_record %in% TRUE),
      bp = has_bp == "yes" & !demoted,
      whole_cred = !(chng_first_obs_to_last_obs_q025 < 0 & chng_first_obs_to_last_obs_q975 > 0),
      pre_cred = if_else(demoted, whole_cred, pre_credible),
      pre_pos  = if_else(demoted, chng_first_obs_to_last_obs_q50 > 0, pre_slope_median > 0),
      post_pos = post_slope_median > 0,
      trend_class_sign = case_when(
        !bp & pre_cred & pre_pos  ~ "Consistently increasing",
        !bp & pre_cred & !pre_pos ~ "Consistently decreasing",
        !bp ~ "No trend",
        pre_pos & !post_pos ~ "Increase -> decrease",
        !pre_pos & post_pos ~ "Decrease -> increase",
        xor(pre_cred, post_credible) ~ "Trend emerges/disappears",
        TRUE ~ "Other breakpoint behaviour"),
      trend_class_credible = case_when(
        !bp & pre_cred & pre_pos  ~ "Consistently increasing",
        !bp & pre_cred & !pre_pos ~ "Consistently decreasing",
        !bp ~ "No trend",
        pre_cred & post_credible & pre_pos & !post_pos ~ "Increase -> decrease",
        pre_cred & post_credible & !pre_pos & post_pos ~ "Decrease -> increase",
        xor(pre_cred, post_credible) ~ "Trend emerges/disappears",
        TRUE ~ "Other breakpoint behaviour"),
      current_trend = case_when(
        bp & post_credible & post_pos  ~ "increasing",
        bp & post_credible & !post_pos ~ "decreasing",
        bp ~ "unchanged",
        pre_cred & pre_pos  ~ "increasing",
        pre_cred & !pre_pos ~ "decreasing",
        TRUE ~ "unchanged"))
}

# ---- Trend segments (07a-07e) ------------------------------------------------------
# One row per lake and trend segment of pre-jokulhlaup lake area: "full" or, with a
# breakpoint inside the record, "pre" and "post". trend = credible trend in that
# segment ("increase", "decrease", "unchanged"). Strict classification, i.e. the same
# segments and classes as Fig. 2.
trend_segments <- function(area_stats) {
  a <- classify_trends(area_stats, strict = TRUE)
  cls <- function(cred, pos) case_when(cred & pos ~ "increase", cred & !pos ~ "decrease", TRUE ~ "unchanged")
  keep <- function(d, segment, t0, t1, bp_year, trend)
    transmute(d, glacier_and_lake, RGI_Glacier_Id, Lake, segment = segment,
              t0 = {{ t0 }}, t1 = {{ t1 }}, bp_year = {{ bp_year }}, trend = {{ trend }})
  bind_rows(
    keep(filter(a, !bp), "full", first_obs, last_obs, NA_real_, cls(pre_cred, pre_pos)),
    keep(filter(a, bp), "pre",  first_obs, bp_loc_median, bp_loc_median, cls(pre_credible, pre_pos)),
    keep(filter(a, bp), "post", bp_loc_median, last_obs, bp_loc_median, cls(post_credible, post_pos))) %>%
    arrange(glacier_and_lake, t0)
}

# Trend class at times t (decimal years or years) of one lake; t <= breakpoint -> "pre"
trend_at <- function(seg, lake, t) {
  s <- seg[seg$glacier_and_lake == lake, ]
  if (nrow(s) == 0) return(rep(NA_character_, length(t)))
  if (nrow(s) == 1) return(rep(s$trend, length(t)))
  ifelse(t <= s$bp_year[1], s$trend[s$segment == "pre"], s$trend[s$segment == "post"])
}

# ---- Count summary (port of mag_freq_hazard.R) ---------------------------------

count_summary <- function(fit, model, site, sc, x_scale_full) {
  rate <- posterior_linpred(fit, newdata = data.frame(x_scale = 0), dpar = "mu", transform = TRUE)[, 1]
  pd <- as_draws_df(fit)
  pct <- (exp(pd$b_x_scale / sc$x_sd) - 1) * 100
  has_zi_trend <- "b_zi_x_scale" %in% variables(fit)
  if (has_zi_trend) {
    pi_s <- plogis(pd$b_zi_Intercept + pd$b_zi_x_scale * x_scale_full[1])
    pi_e <- plogis(pd$b_zi_Intercept + pd$b_zi_x_scale * x_scale_full[length(x_scale_full)])
  } else {
    pi_s <- pi_e <- plogis(pd$b_zi_Intercept)
  }
  q <- function(v, p) as.numeric(quantile(v, p))
  tibble(
    Major_RGI_Region = site$Major_RGI_Region[1],
    Mountain_range_Region = site$Mountain_range_Region[1],
    RGI_Glacier_Id = site$RGI_Glacier_Id[1], Lake = site$Lake[1],
    glacier_and_lake = site$glacier_and_lake[1],
    Longitude = as.numeric(site$Longitude[1]), Latitude = as.numeric(site$Latitude[1]),
    best_model = model,
    freq_at_xbar_median = median(rate), freq_at_xbar_lower = q(rate, .025), freq_at_xbar_upper = q(rate, .975),
    pct_change_median = median(pct), pct_change_lower = q(pct, .025), pct_change_upper = q(pct, .975),
    has_zi_trend = has_zi_trend,
    pi_start_median = median(pi_s), pi_start_lower = q(pi_s, .025), pi_start_upper = q(pi_s, .975),
    pi_end_median = median(pi_e), pi_end_lower = q(pi_e, .025), pi_end_upper = q(pi_e, .975))
}

# ---- Hazard ---------------------------------------------------------------------

hazard_lake <- function(fit_area, fit_count, site, dat, sc, p = 0.9, window = "observed") {
  yrs <- years_for_site(site)
  if (window == "observed") yrs <- yrs[yrs >= floor(sc$x_first) & yrs <= floor(sc$x_last)]
  xs <- (yrs - sc$x_mean) / sc$x_sd

  mu <- posterior_linpred(fit_area, newdata = area_newdata(xs, sc), transform = TRUE) * sc$y_sd + sc$y_mean
  pd <- as_draws_df(fit_area)
  sigma <- pd$sigma * sc$y_sd
  nu <- pd$nu
  A_star <- as.numeric(quantile(dat$y, p))
  p_cond <- 1 - pt((A_star - mu) / sigma, df = nu)   # draws x years; sigma/nu recycle by draw

  lambda <- posterior_linpred(fit_count, newdata = data.frame(x_scale = xs), dpar = "mu", transform = TRUE)
  nd <- min(nrow(mu), nrow(lambda))                  # same number of draws in practice
  p_large <- 1 - exp(-lambda[1:nd, ] * p_cond[1:nd, ])

  s <- function(m, f) apply(m, 2, f)
  tibble(
    glacier_and_lake = site$glacier_and_lake[1],
    Major_RGI_Region = site$Major_RGI_Region[1],
    Mountain_range_Region = site$Mountain_range_Region[1],
    RGI_Glacier_Id = site$RGI_Glacier_Id[1], Lake = site$Lake[1],
    Longitude = as.numeric(site$Longitude[1]), Latitude = as.numeric(site$Latitude[1]),
    year = yrs, p = p, A_star = A_star,
    first_obs = floor(sc$x_first), last_obs = floor(sc$x_last),
    p_large_median = s(p_large, median),
    p_large_lower  = s(p_large, function(v) quantile(v, .025)),
    p_large_upper  = s(p_large, function(v) quantile(v, .975)),
    p_cond_median  = s(p_cond, median),
    lambda_median  = s(lambda, median),
    area_median = s(mu, median),
    area_lower  = s(mu, function(v) quantile(v, .025)),
    area_upper  = s(mu, function(v) quantile(v, .975)))
}

# Peak hazard per lake, with flag for peaks at the edge of the record
hazard_peaks <- function(hz) {
  hz %>%
    group_by(glacier_and_lake, Major_RGI_Region) %>%
    filter(p_large_median == max(p_large_median, na.rm = TRUE)) %>%
    summarise(peak_year = min(year), peak_prob = max(p_large_median),
              peak_area = first(area_median), A_star = first(A_star),
              first_obs = first(first_obs), last_obs = first(last_obs),
              .groups = "drop") %>%
    mutate(peak_position = case_when(
             peak_year <= first_obs ~ "at or before record start",
             peak_year >= last_obs  ~ "at or after record end",
             TRUE ~ "within record"),
           decade = paste0(floor(peak_year / 10) * 10, "s"))
}

# Long format compatible with the old hazard_plot.R
hazard_long_compat <- function(hz) {
  hz %>% transmute(year, prob_type = "P(A > A[90]^'*')",
                   median = p_large_median, lower = p_large_lower, upper = p_large_upper,
                   Major_RGI_Region, Mountain_range_Region, RGI_Glacier_Id, Lake,
                   glacier_and_lake, Longitude, Latitude,
                   first_obs, last_obs, area_median, area_lower, area_upper)
}
