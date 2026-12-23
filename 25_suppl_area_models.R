## =============================================================================
## Supplementary Figure 1: lake-area models for every lake (one A4 page per lake).
##   - six panels: mapped pre-jokulhlaup lake areas (with mapping error) and the
##     posterior median and 95% credible interval of the expected lake area of each
##     candidate model; the selected model is marked, non-converged models greyed;
##   - posterior density of the turning-point year (vertex of the quadratic model,
##     breakpoint of the piecewise models); panels labelled a-i;
##   - posterior probabilities of the trajectory shapes (model-averaged, as
##     Supplementary Table 1);
##   - model comparison table (LOO).
## Reads data/lakes_analysis.RDS (01), fits_area/ (02), results/base/winners.RDS,
## model_tables.RDS (04), results/shape_probabilities.csv (04),
## results/base/count_stats.RDS (regions). No model is fitted here.
## Output: figures/supplementary_figure_1.pdf (125 pages). Runtime: loads 6 fits per
## lake (roughly 10-30 min).
## =============================================================================
if (!exists("SF_TEST")) {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
}
suppressPackageStartupMessages({ library(patchwork); library(gridExtra) })

N_DRAWS <- 1000                       # posterior draws per model for the curves
MODEL_LABS <- c(linear = "Linear", quadratic = "Quadratic",
                pw_linear = "Linear \u2192 linear", pw_lin_quad = "Linear \u2192 quadratic",
                pw_quad_lin = "Quadratic \u2192 linear", pw_quadratic = "Quadratic \u2192 quadratic")
SHAPE_LABS <- c(p_peak = "Peak", p_trough = "Minimum", p_growing = "Growing",
                p_declining = "Declining", p_stable = "Stable")
COL_SEL <- "#0072B2"                  # selected model

# Access to the fits (replaced by mock functions in the local test)
if (!exists("SF_TEST")) epred_fun <- function(fit, nd) posterior_epred(fit, newdata = nd, ndraws = N_DRAWS)
# Turning point (scaled time): breakpoint x0 of the piecewise models, vertex
# -b1 / (2 b2) of the quadratic model (as in area_summary() of helpers.R)
if (!exists("SF_TEST")) x0_fun <- function(fit) {
  d <- as_draws_df(fit)
  if ("b_x0_Intercept" %in% names(d)) return(d$b_x0_Intercept)
  if ("b_Ix_scaleE2" %in% names(d)) return(-d$b_x_scale / (2 * d$b_Ix_scaleE2))
  NULL }
if (!exists("SF_TEST")) get_fit <- function(lake, m) load_fit(fit_path(DIRS$fits_area, lake, m))

dat_all <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
winners <- readRDS(file.path(DIRS$results, "base", "winners.RDS"))
mtab    <- readRDS(file.path(DIRS$results, "base", "model_tables.RDS"))
shapes  <- read_csv(file.path(DIRS$results, "shape_probabilities.csv"), show_col_types = FALSE)
regions <- readRDS(file.path(DIRS$results, "base", "count_stats.RDS")) %>%
  transmute(glacier_and_lake, region = as.character(continent_of(Major_RGI_Region)))
lakes <- winners %>% left_join(regions, by = "glacier_and_lake") %>%
  mutate(region = factor(region, levels = CONTINENT_LEVELS)) %>% arrange(region, glacier_and_lake)

t7 <- theme_paper() + theme(plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"),
                            plot.title = element_text(size = FIG_PT, face = "bold", hjust = 0),
                            plot.subtitle = element_text(size = FIG_PT, hjust = 0))
lab_km2 <- function(x) format(x, trim = TRUE, drop0trailing = TRUE)

page <- function(lk) {
  site <- dat_all %>% filter(glacier_and_lake == lk) %>% arrange(Image_date_before_dec)
  pr <- prep_area_data(site); sc <- pr$sc; dat <- pr$dat
  sel <- winners$area_model[winners$glacier_and_lake == lk]
  mt  <- mtab %>% filter(glacier_and_lake == lk)
  sh  <- shapes %>% filter(glacier_and_lake == lk)
  xs  <- seq(sc$x_first_scale, sc$x_last_scale, length.out = 100)
  obs <- dat %>% mutate(year = x, area = y / 1e6, lo = pmax(y - err, 0) / 1e6, hi = (y + err) / 1e6)

  curves <- list(); x0s <- list()
  for (m in AREA_MODELS) {
    f <- get_fit(lk, m); if (is.null(f)) next
    mu <- epred_fun(f, area_newdata(xs, sc)) * sc$y_sd + sc$y_mean
    curves[[m]] <- tibble(model = m, year = xs * sc$x_sd + sc$x_mean,
                          med = apply(mu, 2, median) / 1e6,
                          lo = apply(mu, 2, quantile, 0.025) / 1e6, hi = apply(mu, 2, quantile, 0.975) / 1e6)
    x0 <- x0_fun(f)
    if (!is.null(x0)) x0s[[m]] <- tibble(model = m, year = x0 * sc$x_sd + sc$x_mean)
    rm(f); gc(verbose = FALSE)
  }
  cv <- bind_rows(curves)
  y_rng <- range(c(obs$lo, obs$hi, cv$lo, cv$hi), na.rm = TRUE)

  panel <- function(m) {
    r <- mt %>% filter(model == m)
    conv <- nrow(r) && r$rhat_max <= RHAT_MAX
    col <- if (!conv) "grey60" else if (identical(m, sel)) COL_SEL else "black"
    ttl <- paste0(MODEL_LABS[[m]], if (identical(m, sel)) " (selected)" else "",
                  if (nrow(r) && !conv) " (not converged)" else "")
    sub <- if (nrow(r)) sprintf("\u0394elpd %s \u00b1 %.1f", sub("^-", "\u2212", sprintf("%.1f", r$elpd_diff)), r$se_diff) else "not fitted"
    p <- ggplot() +
      geom_linerange(data = obs, aes(year, ymin = lo, ymax = hi), colour = "grey55", linewidth = 0.25) +
      geom_point(data = obs, aes(year, area), size = 0.7)
    d <- filter(cv, model == m)
    if (nrow(d)) p <- p + geom_ribbon(data = d, aes(year, ymin = lo, ymax = hi), fill = col, alpha = 0.2) +
      geom_line(data = d, aes(year, med), colour = col, linewidth = 0.5)
    if (!is.null(x0s[[m]])) {
      tp <- median(x0s[[m]]$year)
      if (tp > sc$x_first && tp < sc$x_last)
        p <- p + geom_vline(xintercept = tp, linetype = "dashed", linewidth = 0.3, colour = col)
    }
    p + coord_cartesian(ylim = y_rng, xlim = c(sc$x_first, sc$x_last)) +
      scale_y_continuous(labels = lab_km2) +
      labs(title = ttl, subtitle = sub, x = NULL, y = "Lake area [km<sup>2</sup>]", tag = letters[match(m, AREA_MODELS)]) +
      t7 + md_axes()
  }
  pans <- lapply(AREA_MODELS, panel)

  # breakpoint densities (piecewise models), limited to the record
  bp <- bind_rows(x0s)
  p_bp <- if (nrow(bp)) {
    bp <- bp %>% filter(year >= sc$x_first, year <= sc$x_last) %>% mutate(model = factor(MODEL_LABS[model], levels = MODEL_LABS[2:6]))
    ggplot(bp, aes(year, colour = model)) + geom_density(linewidth = 0.4, adjust = 1.2) +
      scale_colour_viridis_d(end = 0.85, name = NULL, drop = FALSE) +
      coord_cartesian(xlim = c(sc$x_first, sc$x_last)) +
      labs(title = "Turning-point year (quadratic and piecewise models)", x = "Year", y = "Posterior density", tag = "g") +
      t7 + theme(legend.position = "right", legend.key.size = grid::unit(3, "mm"))
  } else plot_spacer()

  # shape probabilities
  shd <- tibble(shape = factor(SHAPE_LABS, levels = SHAPE_LABS),
                p = if (nrow(sh)) as.numeric(sh[1, names(SHAPE_LABS)]) else NA_real_)
  p_sh <- ggplot(shd, aes(shape, p)) + geom_col(fill = "grey50", width = 0.7) +
    geom_text(aes(label = sprintf("%.2f", p)), vjust = -0.3, family = FIG_FONT, size = FIG_PT / .pt) +
    scale_y_continuous(limits = c(0, 1.1), breaks = c(0, 0.5, 1)) +
    labs(title = "Probability of trajectory shape", x = NULL, y = "Probability", tag = "h") + t7

  # model table
  wcol <- paste0("w_", AREA_MODELS)
  w <- if (nrow(sh)) setNames(as.numeric(sh[1, wcol]), AREA_MODELS) else setNames(rep(NA, 6), AREA_MODELS)
  tb <- mt %>% mutate(order = match(model, AREA_MODELS)) %>% arrange(order) %>%
    transmute(Model = paste0(MODEL_LABS[model], ifelse(model == sel, " *", "")),
              d_elpd = sub("^-", "\u2212", sprintf("%.2f", elpd_diff)), SE = sprintf("%.2f", se_diff),
              Weight = sprintf("%.2f", w[model]), rhat = sprintf("%.3f", rhat_max),
              Divergent = n_divergent, khigh = n_high_k)
  names(tb) <- c("Model", "\u0394elpd", "SE", "Weight", "max. R-hat", "Divergent", "Pareto k > 0.7")
  tt <- ttheme_minimal(base_size = FIG_PT, base_family = FIG_FONT, padding = grid::unit(c(3, 1.5), "mm"),
                       core = list(fg_params = list(hjust = 1, x = 0.95)),
                       colhead = list(fg_params = list(fontface = "bold", hjust = 1, x = 0.95)))
  p_tb <- wrap_elements(full = tableGrob(tb, rows = NULL, theme = tt)) + labs(tag = "i")

  reg <- lakes$region[lakes$glacier_and_lake == lk]
  hdr <- sprintf("%s (%s); %d mapped pre-j\u00f6kulhlaup lake areas, %.0f\u2013%.0f; selected model: %s",
                 lk, reg, nrow(dat), floor(sc$x_first), floor(sc$x_last), MODEL_LABS[[sel]])
  (wrap_plots(pans, ncol = 3) / (p_bp | p_sh) / p_tb) +
    plot_layout(heights = c(2, 0.85, 0.5)) +
    plot_annotation(title = hdr, theme = theme(plot.title = element_text(family = FIG_FONT, size = 8, face = "bold")))
}

out <- file.path(DIRS$figures, "supplementary_figure_1.pdf")
cairo_pdf(out, width = 210 / 25.4, height = 297 / 25.4, onefile = TRUE, family = FIG_FONT)
for (i in if (exists("SF_N")) seq_len(SF_N) else seq_len(nrow(lakes))) {   # SF_N: test with the first lakes only
  lk <- lakes$glacier_and_lake[i]
  message(i, "/", nrow(lakes), ": ", lk)
  print(tryCatch(page(lk), error = function(e) {
    message("  failed: ", conditionMessage(e))
    ggplot() + annotate("text", x = 0, y = 0, label = paste(lk, "\nfailed:", conditionMessage(e))) + theme_void()
  }))
}
invisible(dev.off())
message("Written: ", out)
