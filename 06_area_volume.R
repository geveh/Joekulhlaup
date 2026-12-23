################################################################################
## 06_area_volume.R
## How well does lake area predict flood volume V and peak discharge Qp?
## Compares two predictors for all ice-dammed lake jokulhlaups in the database:
##   A_pre : pre-jokulhlaup lake area
##   dA    : drained lake area (A_pre - A_post)
## Key question: is the scatter of log V and log Qp smaller with dA than with A_pre?
##
## Model: Bayesian log-log regression with Student-t likelihood (robust to single
## extreme events), as the lake-area models:
##   log10(y) ~ Student-t(nu, a + b log10(x), sigma)
## fitted on standardised variables with the standard priors of this study
## (student_t(3, 0, 2.5) for intercept, slope and sigma; gamma(2, 0.1) for nu) and
## back-transformed. The comparison uses only events with A_pre, dA and y all
## available ("paired"), so both predictors explain the SAME data:
##  - sigma : scale of the residual scatter of log10(y) (10^sigma = typical
##            multiplicative scatter, e.g. 10^0.3 = factor 2). With a Student-t
##            likelihood sigma is the scale of the bulk of the events; nu describes
##            how heavy the tails are (large nu -> normal; then sigma = SD).
##  - sigma ratio (drained / pre) from the posterior draws, P(sigma_dA < sigma_pre);
##  - difference in expected predictive accuracy (elpd_loo, dA - pre, with SE):
##    compares the two predictors on the same events including the tails;
##  - Bayes R2 (Gelman et al. 2019): per draw, variance of the fitted values /
##    (variance of the fitted values + residual variance).
## Values listed in BAD_VALUES (obvious errors in the database) are excluded.
## Events from the same lake are treated as independent; check: the same
## comparison with one point per lake (medians).
## Figure: identical axis ranges in all panels of a row; line and band = posterior
## median and 95% interval of the regression line; dotted = central 95% of the
## posterior predictive distribution (where single jokulhlaups are expected).
################################################################################

if (!exists("ED_TEST")) source("00_config.R")
library(patchwork)
# The eight regressions take a while (exact LOO refits). They are stored in
# results/area_volume_fits.RDS; set REFIT_AV <- TRUE (or delete the file) to refit,
# e.g. after the database changed. Otherwise the script only redraws the figure.
if (!exists("REFIT_AV")) REFIT_AV <- FALSE

ice <- readRDS(file.path(DIRS$data, "ice_events_all.RDS"))

col_V  <- "Mean_Flood_Volume_V0"
col_Q  <- "Peak_discharge_Qp"
# Uncertainty range of V and Qp as given in the database (V in 10^6 m3, Qp in m3/s)
cols <- c(V_min = "Min_V0", V_max = "Max_V0", Q_min = "Min_Qp", Q_max = "Max_Qp")
cols[!cols %in% names(ice)] <- NA_character_
message("Min/max columns used: ", paste(names(cols), cols, sep = " = ", collapse = "; "))

ev <- ice %>%
  transmute(glacier_and_lake, Continent = continent_of(Major_RGI_Region),
            A_pre = Lake_area_before, A_post = Lake_area_after,
            dA = Lake_area_before - Lake_area_after,
            V = as.numeric(.data[[col_V]]), Q = as.numeric(.data[[col_Q]]),
            V_min = if (!is.na(cols["V_min"])) as.numeric(.data[[cols["V_min"]]]) else NA_real_,
            V_max = if (!is.na(cols["V_max"])) as.numeric(.data[[cols["V_max"]]]) else NA_real_,
            Q_min = if (!is.na(cols["Q_min"])) as.numeric(.data[[cols["Q_min"]]]) else NA_real_,
            Q_max = if (!is.na(cols["Q_max"])) as.numeric(.data[[cols["Q_max"]]]) else NA_real_)

# Database entries excluded as obvious errors (sheet and row of the GLOF database);
# only the named variable is removed, the rest of the event is kept.
BAD_VALUES <- tribble(
  ~.sheet,                  ~.row, ~variable, ~reason,
  "RGI60_14_SouthAsiaWest", "52",  "V",       "V = 0.000113 x 10^6 m3 (113 m3) for a 0.4 km2 lake that drained completely")
for (i in seq_len(nrow(BAD_VALUES))) {
  hit <- ice$.sheet == BAD_VALUES$.sheet[i] & as.character(ice$.row) == BAD_VALUES$.row[i]
  if (!any(hit)) warning("Excluded entry not found: ", BAD_VALUES$.sheet[i], " row ", BAD_VALUES$.row[i])
  ev[[BAD_VALUES$variable[i]]][hit] <- NA_real_
}
message(nrow(BAD_VALUES), " database value(s) excluded as obvious errors (see BAD_VALUES)")

# Events with both predictors and the response y
paired <- function(y) ev %>% filter(A_pre > 0, dA > 0, .data[[y]] > 0)
lake_medians <- function(d, y) d %>% group_by(glacier_and_lake, Continent) %>%
  summarise(across(all_of(c("A_pre", "dA", y)), median), .groups = "drop")

# ---- 1. Bayesian log-log regressions (Student-t) ----------------------------------
pri <- c(prior(student_t(3, 0, 2.5), class = "Intercept"), prior(student_t(3, 0, 2.5), class = "b"),
         prior(student_t(3, 0, 2.5), class = "sigma"), prior(gamma(2, 0.1), class = "nu"))

q3 <- function(v) unname(quantile(v, c(0.5, 0.025, 0.975)))
fit_loglog <- function(d, x, y) {
  d <- d %>% filter(.data[[x]] > 0, .data[[y]] > 0)
  lx <- log10(d[[x]]); ly <- log10(d[[y]])
  mx <- mean(lx); sx <- sd(lx); my <- mean(ly); sy <- sd(ly)
  f <- update(tmpl, newdata = data.frame(xs = (lx - mx) / sx, ys = (ly - my) / sy), recompile = FALSE,
              iter = MCMC$iter, warmup = MCMC$warmup, chains = MCMC$chains, cores = MCMC$chains,
              seed = MCMC$seed, control = CTRL_AREA, refresh = 0)
  f <- add_criterion(f, "loo", reloo = TRUE)   # refit exactly for observations with Pareto k > 0.7
  dr <- as_draws_df(f)
  b <- dr$b_xs * sy / sx                              # slope in log10-log10 units
  a <- my + sy * dr$b_Intercept - b * mx              # intercept
  grid <- seq(min(lx), max(lx), length.out = 100)     # regression line for the figure
  line <- sapply(grid, function(g) a + b * g)
  # posterior predictive distribution: where single new jokulhlaups are expected
  # (includes the Student-t scatter sigma, nu), back-transformed to log10 units
  pp <- my + sy * posterior_predict(f, newdata = data.frame(xs = (grid - mx) / sx))
  qp <- function(p) 10^apply(pp, 2, quantile, p)
  list(loo = f$criteria$loo, rhat_max = max(rhat(f), na.rm = TRUE),
       n = nrow(d), n_lakes = n_distinct(d$glacier_and_lake),
       draws = tibble(slope = b, intercept = a, sigma = dr$sigma * sy, nu = dr$nu,
                      r2 = as.numeric(bayes_R2(f, summary = FALSE))),
       line = tibble(x = 10^grid, fit = 10^apply(line, 2, median),
                     lwr = 10^apply(line, 2, quantile, 0.025), upr = 10^apply(line, 2, quantile, 0.975),
                     pp95_lo = qp(0.025), pp95_hi = qp(0.975)))
}

levels_d <- list(events = function(y) paired(y), "lake medians" = function(y) lake_medians(paired(y), y))
fits_file <- file.path(DIRS$results, "area_volume_fits.RDS")
if (!REFIT_AV && file.exists(fits_file)) {
  res <- readRDS(fits_file)
  message("Regressions read from ", fits_file, " (REFIT_AV <- TRUE to refit)")
} else {
  tmpl_file <- file.path(REV_DIR, "templates", "area_volume_t.rds")
  if (!file.exists(tmpl_file)) {       # compile the Stan model once
    dir.create(dirname(tmpl_file), showWarnings = FALSE)
    saveRDS(brm(ys ~ xs, data = data.frame(xs = c(-1, 0, 1), ys = c(-1, 0, 1)), family = student(),
                prior = pri, chains = 0), tmpl_file)
  }
  tmpl <- readRDS(tmpl_file)
  res <- list()
  for (lev in names(levels_d)) for (y in c("V", "Q")) for (x in c("A_pre", "dA")) {
    res[[paste(lev, y, x, sep = "|")]] <- fit_loglog(levels_d[[lev]](y), x, y)
  }
  saveRDS(res, fits_file)
}

tab <- imap_dfr(res, function(r, key) {
  k <- strsplit(key, "|", fixed = TRUE)[[1]]
  dq <- lapply(r$draws, q3)
  tibble(level = k[1], y = k[2], x = k[3], n_events = r$n, n_lakes = r$n_lakes,
         slope = dq$slope[1], slope_lo = dq$slope[2], slope_hi = dq$slope[3],
         intercept = dq$intercept[1],
         sigma = dq$sigma[1], sigma_lo = dq$sigma[2], sigma_hi = dq$sigma[3],
         scatter_factor = 10^dq$sigma[1], nu = dq$nu[1],
         bayes_r2 = dq$r2[1], bayes_r2_lo = dq$r2[2], bayes_r2_hi = dq$r2[3],
         elpd_loo = r$loo$estimates["elpd_loo", "Estimate"],
         rhat_max = r$rhat_max)
})
write_csv(tab, file.path(DIRS$results, "area_volume_regressions.csv"))
print(tab, n = Inf, width = Inf)

# ---- 2. Comparison: A_pre vs dA on the same events ----------------------------------
cmp <- bind_rows(lapply(names(levels_d), function(lev) bind_rows(lapply(c("V", "Q"), function(y) {
  pre <- res[[paste(lev, y, "A_pre", sep = "|")]]; dA <- res[[paste(lev, y, "dA", sep = "|")]]
  ratio <- dA$draws$sigma / pre$draws$sigma
  lc <- loo_compare(list(pre = pre$loo, dA = dA$loo))
  d_elpd <- if (rownames(lc)[1] == "dA") -lc["pre", "elpd_diff"] else lc["dA", "elpd_diff"]   # dA - pre
  tibble(level = lev, y = y, n_events = pre$n, n_lakes = pre$n_lakes,
         sigma_pre = median(pre$draws$sigma), sigma_dA = median(dA$draws$sigma),
         ratio_sigma = q3(ratio)[1], ratio_sigma_lo = q3(ratio)[2], ratio_sigma_hi = q3(ratio)[3],
         p_dA_lower = mean(ratio < 1),
         delta_elpd_dA_minus_pre = d_elpd, delta_elpd_se = lc[2, "se_diff"],
         r2_pre = median(pre$draws$r2), r2_dA = median(dA$draws$r2))
}))))
write_csv(cmp, file.path(DIRS$results, "area_volume_variance.csv"))
message("\nPre-jokulhlaup area vs drained area (same events); delta elpd < 0 = drained area predicts worse")
print(cmp, width = Inf)

# ---- 3. Figure ----------------------------------------------------------------------
# Axis titles as markdown (superscripts via <sup>, see md_axes() in 00_config.R)
lab <- c(A_pre = "Pre-j\u00f6kulhlaup lake area [m<sup>2</sup>]",
         dA    = "Drained lake area (pre \u2212 post) [m<sup>2</sup>]",
         V     = "Flood volume [10<sup>6</sup> m<sup>3</sup>]",
         Q     = "Peak discharge [m<sup>3</sup> s<sup>\u22121</sup>]")

# Common ranges: x over both area predictors and both responses, y per response
x_lim <- range(unlist(lapply(c("V", "Q"), function(y) unlist(paired(y)[c("A_pre", "dA")]))))
y_lim <- lapply(c(V = "V", Q = "Q"), function(y) {
  d <- paired(y); range(c(d[[y]], d[[paste0(y, "_min")]], d[[paste0(y, "_max")]]), na.rm = TRUE)
})

panel <- function(x, y) {
  d <- paired(y)
  t <- tab %>% filter(x == !!x, y == !!y, level == "events")
  v <- cmp %>% filter(y == !!y, level == "events")
  ln <- res[[paste("events", y, x, sep = "|")]]$line
  # Statistics above the panel (posterior median [95% CI]); nu, the scatter factor
  # and P(sigma drained < sigma pre) are in the csv files and the caption only.
  txt <- sprintf("Slope %.2f [%.2f, %.2f]; Bayes R\u00b2 %.2f [%.2f, %.2f]\nn = %d j\u00f6kulhlaups (%d lakes)",
                 t$slope, t$slope_lo, t$slope_hi, t$bayes_r2, t$bayes_r2_lo, t$bayes_r2_hi, t$n_events, t$n_lakes)
  if (x == "dA") txt <- paste0(txt, sprintf("\n\u03c3 drained / \u03c3 pre-j\u00f6kulhlaup %.2f [%.2f, %.2f]; \u0394elpd %s \u00b1 %.0f",
                                            v$ratio_sigma, v$ratio_sigma_lo, v$ratio_sigma_hi,
                                            sub("^-", "\u2212", sprintf("%.0f", v$delta_elpd_dA_minus_pre)),
                                            v$delta_elpd_se))
  else txt <- paste0(txt, "\n ")      # same number of lines in all panels
  ymin <- paste0(y, "_min"); ymax <- paste0(y, "_max")
  ggplot(d, aes(.data[[x]], .data[[y]])) +
    geom_linerange(aes(ymin = .data[[ymin]], ymax = .data[[ymax]]),
                   colour = "grey85", linewidth = 0.2, na.rm = TRUE) +
    geom_ribbon(data = ln, aes(x = x, ymin = pp95_lo, ymax = pp95_hi), fill = NA, colour = "black",
                linetype = "dotted", linewidth = 0.3, inherit.aes = FALSE) +
    geom_ribbon(data = ln, aes(x = x, ymin = lwr, ymax = upr), fill = "grey75", alpha = 0.6, inherit.aes = FALSE) +
    geom_line(data = ln, aes(x = x, y = fit), colour = "black", linewidth = 0.5, inherit.aes = FALSE) +
    geom_point_continent() +
    scale_x_log10(limits = x_lim, oob = scales::oob_keep, breaks = scales::breaks_log(), labels = scales::label_log()) +
    scale_y_log10(limits = y_lim[[y]], oob = scales::oob_keep, breaks = scales::breaks_log(), labels = scales::label_log()) +
    scale_fill_continent() +
    labs(x = lab[[x]], y = lab[[y]], subtitle = txt) +   # statistics above the panel, not over the data
    theme_paper() + md_axes()
}

p <- (panel("A_pre", "V") + panel("dA", "V")) / (panel("A_pre", "Q") + panel("dA", "Q")) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom") & guide_continent()
save_fig(p, "area_vs_volume_discharge", width = 180, height = 170)
