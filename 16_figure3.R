################################################################################
## 16_figure3.R
##
## Assembles Figure 3 (180 mm wide) from the panels of the other scripts, with
## all panels of equal height:
##   row 1: a mass balance, b ice-dam retreat rate, c ice velocity   (07e)
##   row 2: d sketch (fig3d_sketch.svg), e gain vs loss, 3 facets     (07e)
##   row 3: f map of Lake No Lake (15), g ice-front retreat (14)
##
## Run first: 07e_gain_loss.R, 14_figure3g.R, 15_figure3f.R. Each of them stores
## its ggplot objects in figures/ (figure3_panels_abce.RDS, figure3_panel_g.RDS,
## figure3_panel_f.RDS), so this script only arranges them.
##
## Panel d: the sketch is read from SKETCH_FILE and embedded as a raster image
## (SKETCH_DPI) with the R package rsvg. If rsvg is missing, an empty box of the
## same size is drawn instead; paste the SVG there in Inkscape.
##
## Output: figures/figure3.pdf / .svg
## File is ASCII only.
################################################################################

source("00_config.R")
library(ggplot2)
library(patchwork)

SKETCH_FILE <- file.path(SCRIPT_DIR, "fig3d_sketch.svg")
SKETCH_DPI  <- 600
PANEL_H     <- 35     # height of every panel [mm]
FIG_W       <- 180    # figure width [mm]
F_W         <- PANEL_H * 113 / 40   # map f keeps its aspect (113 x 40 mm)
E_GAP       <- 2      # gap between the three facets of e [mm]

mm <- function(x) unit(x, "mm")

# ---- Panels -------------------------------------------------------------------------
abce <- readRDS(file.path(DIRS$figures, "figure3_panels_abce.RDS"))
p_f  <- readRDS(file.path(DIRS$figures, "figure3_panel_f.RDS"))
p_g  <- readRDS(file.path(DIRS$figures, "figure3_panel_g.RDS"))

MARGIN <- theme(plot.margin = margin(1, 1, 1, 1, unit = "mm"))
p_a <- abce$a + theme(aspect.ratio = NULL) + MARGIN + labs(tag = "a")
p_b <- abce$b + theme(aspect.ratio = NULL) + MARGIN + labs(tag = "b")
p_c <- abce$c + theme(aspect.ratio = NULL) + MARGIN + labs(tag = "c")
# e: three square facets of height PANEL_H (coord_equal is replaced by the fixed size)
p_e <- abce$e + coord_cartesian(xlim = abce$e$coordinates$limits$x,
                                ylim = abce$e$coordinates$limits$y) +
  theme(panel.spacing = mm(E_GAP)) + MARGIN + labs(tag = "e")
E_W <- 3 * PANEL_H + 2 * E_GAP
p_f <- p_f + MARGIN + labs(tag = "f")
p_g <- p_g + MARGIN + labs(tag = "g")

# d: sketch, left-aligned in its panel so that its frame is flush with a and f
sketch_grob <- if (file.exists(SKETCH_FILE) && requireNamespace("rsvg", quietly = TRUE)) {
  info <- rsvg::rsvg(SKETCH_FILE, width = 10)                 # only for the aspect ratio
  asp  <- dim(info)[1] / dim(info)[2]
  px_w <- round(PANEL_H / asp / 25.4 * SKETCH_DPI)
  grid::rasterGrob(rsvg::rsvg_nativeraster(SKETCH_FILE, width = px_w), interpolate = TRUE,
                   x = 0, hjust = 0, width = mm(PANEL_H / asp), height = mm(PANEL_H))
} else {
  message("Sketch not embedded (file or package rsvg missing): empty box for panel d")
  asp <- 1
  grid::rectGrob(x = 0, hjust = 0, width = mm(PANEL_H), height = mm(PANEL_H),
                 gp = grid::gpar(col = "grey50", fill = NA, lty = 2))
}
p_d <- ggplot() + annotation_custom(sketch_grob) + theme_void() + MARGIN + labs(tag = "d") +
  theme(plot.tag = element_text(family = FIG_FONT, size = FIG_PT, face = "bold"))

# ---- Widths: panel frames flush on the left and right, total FIG_W ----------------
# All sizes are measured in a temporary cairo device with the figure font, so that
# the text widths are the same as in the final PDF.
tmp <- tempfile(fileext = ".pdf")
cairo_pdf(tmp, width = FIG_W / 25.4, height = 8, family = FIG_FONT)
# Width of everything left / right of the panel area of a plot (axis, title, tag, margin)
deco <- function(p) {
  g  <- ggplotGrob(p)
  pc <- g$layout[grepl("^panel", g$layout$name), c("l", "r")]
  w  <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE)   # null units count as 0
  c(left = sum(w[seq_len(min(pc$l) - 1)]), right = sum(w[-seq_len(max(pc$r))]))
}
dec <- lapply(list(a = p_a, b = p_b, c = p_c, d = p_d, e = p_e, f = p_f, g = p_g), deco)

# same left offset for a, d, f and same right offset for c, e, g: pad the margins
L <- max(dec$a["left"], dec$d["left"], dec$f["left"])
R <- max(dec$c["right"], dec$e["right"], dec$g["right"])
pad <- function(p, d, side) {
  extra <- if (side == "left") L - d["left"] else R - d["right"]
  if (extra <= 0) return(p)
  m <- c(1, 1, 1, 1); m[if (side == "left") 4 else 2] <- 1 + extra
  p + theme(plot.margin = margin(m[1], m[2], m[3], m[4], unit = "mm"))
}
p_a <- pad(p_a, dec$a, "left"); p_d <- pad(p_d, dec$d, "left"); p_f <- pad(p_f, dec$f, "left")
p_c <- pad(p_c, dec$c, "right"); p_e <- pad(p_e, dec$e, "right"); p_g <- pad(p_g, dec$g, "right")
dec <- lapply(list(a = p_a, b = p_b, c = p_c, d = p_d, e = p_e, f = p_f, g = p_g), deco)
tot <- function(...) sum(sapply(list(...), sum))

ABC_W <- (FIG_W - tot(dec$a, dec$b, dec$c)) / 3            # a-c equally wide
D_W   <- FIG_W - tot(dec$d, dec$e) - E_W                    # d takes the rest of row 2
G_W   <- FIG_W - tot(dec$f, dec$g) - F_W                    # g takes the rest of row 3

# ---- Layout: fixed panel sizes, so that all panels are PANEL_H high ----------------
# Each row is built, its real width measured, and the free panel width corrected so
# that the row is exactly FIG_W wide (patchwork adds a little space of its own). The
# rows are then stacked as grobs (a nested patchwork would add an extra left column).
# All of this runs inside the open graphics device, because the markdown labels
# (ggtext) are laid out with the font metrics of that device.
row_width <- function(r) sum(grid::convertWidth(patchwork::patchworkGrob(r)$widths, "mm", valueOnly = TRUE))
make_row1 <- function(w) (p_a | p_b | p_c) + plot_layout(widths = mm(rep(w, 3)), heights = mm(PANEL_H))
make_row2 <- function(w) (p_d | p_e) + plot_layout(widths = mm(c(w, E_W)), heights = mm(PANEL_H))
make_row3 <- function(w) (p_f | p_g) + plot_layout(widths = mm(c(F_W, w)), heights = mm(PANEL_H))
build_fig <- function() {
  w1 <- ABC_W + (FIG_W - row_width(make_row1(ABC_W))) / 3
  w2 <- D_W   + (FIG_W - row_width(make_row2(D_W)))
  w3 <- G_W   + (FIG_W - row_width(make_row3(G_W)))
  rows  <- lapply(list(make_row1(w1), make_row2(w2), make_row3(w3)), patchwork::patchworkGrob)
  row_h <- sapply(rows, function(g) sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
  fig <- gtable::gtable(widths = mm(FIG_W), heights = mm(row_h))
  for (i in 1:3) fig <- gtable::gtable_add_grob(fig, rows[[i]], t = i, l = 1)
  list(fig = fig, h = sum(row_h), w = c(w1, w2, w3))
}

# 1. size: build once in the temporary device
b <- build_fig(); dev.off()
FIG_H <- b$h

# 2. draw into the real devices (PDF and SVG), building the rows again in each
out <- file.path(DIRS$figures, "figure3")
cairo_pdf(paste0(out, ".pdf"), width = FIG_W / 25.4, height = FIG_H / 25.4, family = FIG_FONT,
          symbolfamily = grDevices::cairoSymbolFont(FIG_FONT, usePUA = FALSE))
grid::grid.newpage(); grid::grid.draw(build_fig()$fig); dev.off()
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(paste0(out, ".svg"), width = FIG_W / 25.4, height = FIG_H / 25.4,
                   fix_text_size = FALSE, system_fonts = list(sans = FIG_FONT))
  grid::grid.newpage(); grid::grid.draw(build_fig()$fig); dev.off()
}
stopifnot(all(b$w > 20))
message(sprintf("Figure 3: %d x %.0f mm; panels %d mm high; a-c %.1f, d %.1f, e %.1f, f %.1f, g %.1f mm wide; left offset %.1f mm",
                FIG_W, FIG_H, PANEL_H, b$w[1], b$w[2], E_W, F_W, b$w[3], L))
