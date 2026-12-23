## =============================================================================
## Supplementary Figure 3: jokulhlaup-rate models and hazard for every lake (one
## A4 page per lake), main analysis (counts from the first mapped jokulhlaup).
##   a, b  annual counts of mapped jokulhlaups and the annual jokulhlaup rate lambda
##         of the ZIP model with constant (a) and time-varying (b) zero inflation
##   c     zero-inflation probability pi of both models
##   d     hazard: annual probability of at least one jokulhlaup, exceedance
##         probability of a single jokulhlaup, and annual probability of at least
##         one large jokulhlaup (with 95% CI); peak marked
##   e     model comparison (LOO)
## Reads data/lakes_analysis.RDS (01), fits_count/ (03), results/base/winners.RDS,
## hazard.RDS, peaks.RDS, count_stats.RDS (04). No model is fitted here.
## Output: figures/supplementary_figure_3.pdf (125 pages).
## Test with SF_N <- 3 (first lakes only); rm(SF_N) for all lakes.
## =============================================================================
if (!exists("SF_TEST")) {
  source("00_config.R")
  source(file.path(SCRIPT_DIR, "helpers.R"))
}
suppressPackageStartupMessages({ library(patchwork); library(gridExtra) })

N_DRAWS <- 1000
CM_LABS <- c(zip_const = "Constant zero inflation", zip_trend = "Zero inflation changing with time")
COL_SEL <- "#0072B2"
JOK <- "j\u00f6kulhlaup"

if (!exists("SF_TEST")) get_cfit <- function(lake, m)
  load_fit(fit_path(DIRS$fits_count, lake, m, paste0("__", MAIN_COUNT_VARIANT)))
if (!exists("SF_TEST")) rate_fun <- function(fit, nd)
  posterior_linpred(fit, newdata = nd, dpar = "mu", transform = TRUE, ndraws = N_DRAWS)
if (!exists("SF_TEST")) zi_fun <- function(fit, nd)
  posterior_linpred(fit, newdata = nd, dpar = "zi", transform = TRUE, ndraws = N_DRAWS)
if (!exists("SF_TEST")) ctab_fun <- function(fits) model_table(fits)

dat_all <- readRDS(file.path(DIRS$data, "lakes_analysis.RDS"))
winners <- readRDS(file.path(DIRS$results, "base", "winners.RDS"))
hz      <- readRDS(file.path(DIRS$results, "base", "hazard.RDS"))
peaks   <- readRDS(file.path(DIRS$results, "base", "peaks.RDS"))
regions <- readRDS(file.path(DIRS$results, "base", "count_stats.RDS")) %>%
  transmute(glacier_and_lake, region = continent_of(Major_RGI_Region))
lakes <- winners %>% left_join(regions, by = "glacier_and_lake") %>% arrange(region, glacier_and_lake)
sel_col <- paste0("count_model_", MAIN_COUNT_VARIANT)

t7 <- theme_paper() + theme(plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"),
                            plot.title = element_text(size = FIG_PT, face = "bold", hjust = 0),
                            plot.subtitle = element_text(size = FIG_PT, hjust = 0))
qs <- function(m, p) apply(m, 2, quantile, p)
mns <- function(v, d = 2) sub("^-", "\u2212", sprintf(paste0("%.", d, "f"), v))

page <- function(lk) {
  site <- dat_all %>% filter(glacier_and_lake == lk) %>% arrange(Image_date_before_dec)
  pr <- prep_area_data(site)
  cd <- prep_count_data(site, pr$sc, MAIN_COUNT_VARIANT)
  sel <- lakes[[sel_col]][lakes$glacier_and_lake == lk]
  fits <- setNames(lapply(COUNT_MODELS, function(m) get_cfit(lk, m)), COUNT_MODELS)
  fits <- fits[!sapply(fits, is.null)]
  ct <- ctab_fun(fits)
  nd <- data.frame(x_scale = cd$x_scale)

  est <- list()
  for (m in names(fits)) {
    L <- rate_fun(fits[[m]], nd); Z <- zi_fun(fits[[m]], nd)
    est[[m]] <- tibble(model = m, year = cd$x,
                       lam = qs(L, 0.5), lam_lo = qs(L, 0.025), lam_hi = qs(L, 0.975),
                       pi = qs(Z, 0.5), pi_lo = qs(Z, 0.025), pi_hi = qs(Z, 0.975))
  }
  es <- bind_rows(est)
  y_max <- max(c(cd$y, es$lam_hi), na.rm = TRUE)

  rate_panel <- function(m, tag) {
    r <- ct %>% filter(model == m)
    conv <- nrow(r) && r$rhat_max <= RHAT_MAX
    col <- if (!conv) "grey60" else if (identical(m, sel)) COL_SEL else "black"
    d <- filter(es, model == m)
    ggplot() +
      { if (nrow(d)) list(geom_ribbon(data = d, aes(year, ymin = lam_lo, ymax = lam_hi), fill = col, alpha = 0.2),
                          geom_line(data = d, aes(year, lam), colour = col, linewidth = 0.5)) } +
      geom_point(data = cd, aes(x, y), size = 0.8) +
      coord_cartesian(ylim = c(0, y_max)) +
      labs(title = paste0(CM_LABS[[m]], if (identical(m, sel)) " (selected)" else "",
                          if (nrow(r) && !conv) " (not converged)" else ""),
           subtitle = if (nrow(r)) sprintf("\u0394elpd %s \u00b1 %.1f", mns(r$elpd_diff, 1), r$se_diff) else "not fitted",
           x = NULL, y = paste0("Mapped ", JOK, "s per year (points)<br>and annual rate (line)"), tag = tag) +
      t7 + md_axes()
  }
  p_a <- rate_panel("zip_const", "a"); p_b <- rate_panel("zip_trend", "b")

  pid <- es %>% mutate(model = factor(CM_LABS[model], levels = CM_LABS))
  p_c <- ggplot(pid, aes(year, pi, colour = model, fill = model)) +
    geom_ribbon(aes(ymin = pi_lo, ymax = pi_hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.5) +
    scale_colour_manual(values = c("grey20", "#E69F00"), name = NULL) +
    scale_fill_manual(values = c("grey20", "#E69F00"), name = NULL) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = "Zero-inflation probability \u03c0", x = "Year", y = "\u03c0", tag = "c") +
    t7 + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
               legend.background = element_blank(), legend.key.size = grid::unit(3, "mm"),
               legend.key.width = grid::unit(6, "mm"))

  h <- hz %>% filter(glacier_and_lake == lk) %>%
    mutate(p_j = 1 - exp(-lambda_median))
  pk <- peaks %>% filter(glacier_and_lake == lk)
  hl <- bind_rows(
    tibble(year = h$year, what = "At least one j\u00f6kulhlaup", med = h$p_j),
    tibble(year = h$year, what = "Single j\u00f6kulhlaup larger than A*", med = h$p_cond_median),
    tibble(year = h$year, what = "At least one large j\u00f6kulhlaup", med = h$p_large_median)) %>%
    mutate(what = factor(what, levels = unique(what)))
  HCOL <- c("grey55", "#E69F00", "#0072B2")
  p_d <- ggplot() +
    geom_ribbon(data = h, aes(year, ymin = p_large_lower, ymax = p_large_upper), fill = HCOL[3], alpha = 0.2) +
    geom_line(data = hl, aes(year, med, colour = what), linewidth = 0.5) +
    { if (nrow(pk)) geom_point(data = pk, aes(peak_year, peak_prob), shape = 25, size = 1.6,
                               fill = HCOL[3], colour = "black", stroke = 0.25) } +
    scale_colour_manual(values = setNames(HCOL, levels(hl$what)), name = NULL,
                        guide = guide_legend(override.aes = list(linewidth = 1))) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(title = sprintf("Hazard (A* = %s km\u00b2, 90th percentile of mapped areas)", sprintf("%.3g", h$A_star[1] / 1e6)),
         subtitle = if (nrow(pk)) sprintf("Peak: %d, probability %.2f (%s)", pk$peak_year, pk$peak_prob,
                                          c("within record" = "within the record", "at or before record start" = "at the start of the record",
                                            "at or after record end" = "at the end of the record")[[pk$peak_position]]) else NULL,
         x = "Year", y = "Annual probability", tag = "d") +
    t7 + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
               legend.background = element_blank(), legend.key.size = grid::unit(3, "mm"),
               legend.key.width = grid::unit(6, "mm"))

  tb <- ct %>% mutate(order = match(model, COUNT_MODELS)) %>% arrange(order) %>%
    transmute(Model = paste0(CM_LABS[model], ifelse(model == sel, " *", "")),
              d_elpd = mns(elpd_diff), SE = sprintf("%.2f", se_diff), rhat = sprintf("%.3f", rhat_max),
              Divergent = n_divergent, khigh = n_high_k)
  names(tb) <- c("Model", "\u0394elpd", "SE", "max. R-hat", "Divergent", "Pareto k > 0.7")
  tt <- ttheme_minimal(base_size = FIG_PT, base_family = FIG_FONT, padding = grid::unit(c(3, 1.5), "mm"),
                       core = list(fg_params = list(hjust = 1, x = 0.95)),
                       colhead = list(fg_params = list(fontface = "bold", hjust = 1, x = 0.95)))
  p_e <- wrap_elements(full = tableGrob(tb, rows = NULL, theme = tt)) + labs(tag = "e") +
    theme(plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"))

  hdr <- sprintf("%s (%s); %d mapped j\u00f6kulhlaups, counted %d\u2013%d; selected model: %s",
                 lk, lakes$region[lakes$glacier_and_lake == lk], nrow(site), min(cd$x), max(cd$x), CM_LABS[[sel]])
  ((p_a | p_b) / (p_c | p_d) / p_e) + plot_layout(heights = c(1, 1, 0.35)) +
    plot_annotation(title = hdr, theme = theme(plot.title = element_text(family = FIG_FONT, size = 8, face = "bold")))
}

out <- file.path(DIRS$figures, "supplementary_figure_3.pdf")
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
