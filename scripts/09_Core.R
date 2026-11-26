# --- 09_Core ------------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

contours_all  <- readRDS("output/contours.rds")
pc_scores     <- readRDS("output/pc_scores_long.rds")
pc_mean_null  <- readRDS("output/pc_mean_null.rds")
core_tpd      <- readRDS("output/core_tpd.rds")

## --- Parameters --------------------------------------------------------------

FIGURES <- tribble(
  ~pc_set,   ~PCs,       ~name,
  "PC1PC2",  c(1, 2),    "Fig4",
  "PC3PC4",  c(3, 4),    "FigS3"
)

CORE_4D_QUANT <- CORE_QUANT

TITLE_A <- "A  Morphological common core of each human use across biogeographical realms"
TITLE_B <- "B  Morphological spectra of each human use across biogeographical realms"

MARGIN_MM    <- 2
SPACING_MM   <- 3
TITLE_ROW_MM <- 6
RIDGE_H_MM   <- 95
LEGEND_MM    <- 18

CORE_STYLE <- list(
  core_fill           = "grey30",
  core_col            = "grey15",
  core_linewidth      = 0.3,
  non_core_alpha      = 0.08,
  non_core_line_alpha = 0.6,
  non_core_linewidth  = 0.2
)

RIDGE_STYLE <- list(
  ridge_linewidth = 0.2,
  world_linewidth = 0.25,
  zero_col        = "black",
  zero_linewidth  = 0.5,
  zero_linetype   = "solid",
  tri_size        = 0.8,
  tri_dx          = 0.3,
  tri_nudge       = 0.25,
  tri_stroke      = 0.2,
  tri_col         = "grey20"
)

theme_morpho <- theme_classic(base_size = TEXT_PT) +
  theme(
    plot.title          = element_text(size = TEXT_PT + 1, face = "bold", margin = margin(b = 1, unit = "mm")),
    plot.title.position = "panel",
    plot.margin         = margin(t = 0, r = SPACING_MM, b = SPACING_MM, l = 0, unit = "mm"),
    axis.line           = element_line(colour = "grey40", linewidth = 0.25),
    axis.ticks          = element_line(colour = "grey40", linewidth = 0.25),
    axis.ticks.length   = unit(0.8, "mm"),
    axis.text           = element_text(size = TICK_PT, colour = "grey30"),
    axis.title          = element_text(size = TEXT_PT, colour = "grey30"),
    legend.position     = "none"
  )

theme_ridges <- theme(
  plot.margin        = margin(t = 0, r = SPACING_MM, b = 0, l = 0, unit = "mm"),
  panel.grid.major.x = element_blank(),
  panel.spacing      = unit(SPACING_MM, "mm"),
  strip.text.x       = element_blank(),
  strip.text.y       = element_text(size = TEXT_PT + 1, face = "bold", margin = margin(l = 3, unit = "mm")),
  axis.text.y        = element_blank(),
  axis.text.x        = element_text(size = TICK_PT, colour = "grey30"),
  axis.title.x       = element_text(size = TEXT_PT, colour = "grey30")
)

# --- 4D core test -------------------------------------------------------------

core_4d <- core_tpd %>%
  filter(abs(Quantile - CORE_4D_QUANT) < 1e-9)

core_4d_labels <- setNames(core_stats_label(core_4d$Observed, core_4d$SES, core_4d$Pval),
                           as.character(core_4d$Usage))

mean_flags <- pc_mean_null %>%
  filter(Realm %in% REALMS, Direction %in% c("Higher than random", "Lower than random")) %>%
  transmute(Usage = as.character(Usage), Realm = as.character(Realm), Axis = as.character(Axis),
            tri_shape = if_else(Direction == "Higher than random", 24L, 25L))

# --- Core per use -------------------------------------------------------------

core_analysis <- function(pc_set, PCs, name) {
  axes <- paste0("PC", PCs)

  ## --- Core ------------------------------------------------------------------

  core_obj <- compute_morphospace_core(contours_all, pc_set)

  ## --- Figure ----------------------------------------------------------------

  lims <- get_centered_limits(contours_all %>% filter(Realm %in% REALMS), pc_set)

  panels_a <- purrr::imap(USAGES, function(u, i) {
    plot_morphospace_core(core_obj, u, lims, CORE_STYLE) +
      annotation_custom(grid::textGrob(
        parse(text = core_4d_labels[[u]]),
        x = unit(0.03, "npc"), y = unit(1, "npc") - unit(0:1, "lines"), hjust = 0, vjust = 1,
        gp = grid::gpar(fontsize = TICK_PT, lineheight = 1, col = "grey20")
      )) +
      labs(title = u, x = axes[1], y = if (i == 1) axes[2] else NULL) +
      theme_morpho
  })

  panels_b <- purrr::imap(USAGES, function(u, i) {
    plot_core_ridges(pc_scores$realm, pc_scores$world, u, axes, lims, mean_flags, RIDGE_STYLE) +
      labs(x = "PC score") +
      theme_ridges +
      if (i < length(USAGES)) theme(strip.text.y = element_blank()) else theme()
  })

  design <- "
  AAAAA
  BCDEF
  GGGGG
  HIJK#
  "

  build_fig <- function(panel_w_mm = NULL) {
    layout <- if (is.null(panel_w_mm)) {
      plot_layout(design = design, widths = unit(c(1, 1, 1, 1, LEGEND_MM), c(rep("null", 4), "mm")))
    } else {
      plot_layout(
        design  = design,
        widths  = unit(c(rep(panel_w_mm, 4), LEGEND_MM), "mm"),
        heights = unit(c(TITLE_ROW_MM, panel_w_mm * diff(lims$ylim) / diff(lims$xlim),
                         TITLE_ROW_MM, RIDGE_H_MM), "mm")
      )
    }
    wrap_plots(c(list(panel_title(TITLE_A)), panels_a, list(plot_realm_legend(CORE_STYLE)),
                 list(panel_title(TITLE_B)), panels_b)) +
      layout +
      plot_annotation(theme = theme(plot.margin = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm")))
  }

  panel_w_mm <- (FIG_WIDTH_MM - measure_fixed_extent(build_fig(), FIG_WIDTH_MM)$width_mm) / 4
  fig        <- build_fig(panel_w_mm)
  save_figure(fig, name, FIG_WIDTH_MM, measure_fixed_extent(fig, FIG_WIDTH_MM)$height_mm)
}

purrr::pwalk(FIGURES, core_analysis)

# --- Session ------------------------------------------------------------------

sessionInfo()
