# --- X05_Morphospace_Ridges_Use_Realm -----------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

contours_all <- readRDS("output/realm_contours_overlap.rds")      # 02b
scores_long  <- readRDS("output/pca_scores_long_use_realm.rds")   # 02a

## --- (a) Parameters ----------------------------------------------------------

use_order <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")
eco_order <- c("World", names(eco_palette))
axes_PC12 <- c("PC1", "PC2")

FIG_WIDTH_MM  <- 183
FIG_HEIGHT_MM <- 150
MARGIN_MM     <- 2
SPACING_MM    <- 4
LEFT_PAD_MM   <- 4.5   # extra room left of the realm labels for the trait labels

TITLE_PT <- 8
STRIP_PT <- 7
TEXT_PT  <- 6

MS_YLIM <- c(-12.8, 8)

MS_POS <- list(
  y_ticks       = seq(-5, 5, 2.5),
  x_ticks       = c(-5, 0, 5),
  y_tick_x      = -4.4,
  x_tick_y      = -7.3,
  x_title_x     = 0,
  x_title_y     = -8.1,
  axis_x        = -6.2,
  axis_y        = -8.9,
  arrow_y_end   = 5.9,
  arrow_x_end   = 7.4,
  title_x       = -4.1,
  title_y       = 5,
  top_label_y   = 4.3,
  right_label_x = 4.7,
  label_gap     = 0.5
)

MS_STYLE <- list(
  fill_alpha        = 0.10,
  contour_linewidth = 0.3,
  arrow_linewidth   = 0.6,
  arrow_head_mm     = 1.6,
  arrow_col         = "#C9BFA2",
  label_col         = "#6B5E42",
  tick_col          = "grey30",
  title_pt          = STRIP_PT,
  tick_pt           = 5,
  label_pt          = TEXT_PT
)

TRAIT_LABELS <- list(
  top    = "Upward-oriented mouth\nLarge eyes\nLateral pectoral fins",
  bottom = "Downward-oriented\nmouth\nSmall eyes\nVentral pectoral fins",
  left   = "Small body mass\nSmall mouth\nLarge head",
  right  = "Large body mass\nLarge mouth\nSmall head"
)

theme_fig <- theme(
  plot.title          = element_text(size = TITLE_PT, face = "bold", margin = margin(b = 1, unit = "mm")),
  plot.title.position = "plot",
  plot.margin         = margin(t = 1, r = 0, b = 1, l = 0, unit = "mm"),
  panel.spacing       = unit(SPACING_MM, "mm")
)

fig_annotation <- plot_annotation(
  theme = theme(plot.margin = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm"))
)

# --- Core ---------------------------------------------------------------------

# Projection on PC1 and PC2 of the morphospace core shared by all realms (as in 02d)
core_obj   <- compute_morphospace_core(contours_all, "PC1PC2", use_order, names(eco_palette))
core_bands <- core_axis_intervals(core_obj$core)

# --- Figure -------------------------------------------------------------------

## --- (a) PC score distribution -----------------------------------------------

p_ridges <- make_ridges(
  scores_long$df_long    %>% filter(axis %in% axes_PC12),
  scores_long$world_long %>% filter(axis %in% axes_PC12),
  axes_PC12, eco_order, use_order, eco_palette,
  base_size = TEXT_PT, ridge_linewidth = 0.25, world_linewidth = 0.4,
  core_bands = core_bands
) +
  labs(title = "b  PCA distribution for each use per realm") +
  theme_fig +
  theme(
    axis.text    = element_text(size = TEXT_PT, colour = "grey20"),
    axis.text.y.left = element_text(margin = margin(l = LEFT_PAD_MM, r = 0.8, unit = "mm")),
    axis.title.x = element_text(size = STRIP_PT),
    strip.text.y = element_text(size = STRIP_PT, face = "bold")
  )

x_range <- ggplot_build(p_ridges)$layout$panel_params[[1]]$x.range

## --- (b) Morphospace ---------------------------------------------------------

build_morphospace <- function(label_x) {
  plot_morphospace_row(
    contours_all, "PC1PC2", use_order, eco_order, eco_palette,
    xlim = x_range, ylim = MS_YLIM, pos = MS_POS, style = MS_STYLE,
    trait_labels = TRAIT_LABELS, label_x = label_x
  ) +
    labs(title = "a  Morphospace per human uses for each realm") +
    theme_fig
}

## --- (c) Layout --------------------------------------------------------------

# First pass: measure the shared panel area so that the morphospace is drawn 1:1
# and the trait labels start at the left edge of the figure.
area <- measure_panel_area(
  build_morphospace(x_range[1]) / p_ridges + fig_annotation,
  FIG_WIDTH_MM, FIG_HEIGHT_MM
)

n_use       <- length(use_order)
panel_mm    <- (area$width_mm - (n_use - 1) * SPACING_MM) / n_use
mm_per_unit <- panel_mm / diff(x_range)

p_morpho <- build_morphospace(x_range[1] - (area$left_mm - MARGIN_MM) / mm_per_unit)

p_ridges <- p_ridges +
  theme(
    strip.text.x = element_text(
      size = STRIP_PT, face = "bold", hjust = 0,
      margin = margin(t = 1, b = 1.5, l = (MS_POS$title_x - x_range[1]) * mm_per_unit, unit = "mm")
    )
  )

fig <- p_morpho / p_ridges +
  plot_layout(heights = unit(c(diff(MS_YLIM) * mm_per_unit, 1), c("mm", "null"))) +
  fig_annotation

# --- Save ---------------------------------------------------------------------

out_dir <- "figures/X05_Morphospace_Ridges_Use_Realm"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "Morphospace_Ridges_Use_Realm.pdf"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", bg = "white")
ggsave(file.path(out_dir, "Morphospace_Ridges_Use_Realm.png"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", dpi = 300, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
