# --- 02d_Fig_Morphospace_Core_Realm -------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

contours_all <- readRDS("output/realm_contours_overlap.rds")   # 02b

## --- (a) Parameters ----------------------------------------------------------

use_order   <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")
realm_order <- names(eco_palette)
PC_SET      <- "PC1PC2"

FIG_WIDTH_MM <- 183
MARGIN_MM    <- 2
SPACING_MM   <- 4

TITLE_PT <- 8
TEXT_PT  <- 6
TICK_PT  <- 5

CORE_STYLE <- list(
  core_fill          = "grey30",
  core_col           = "grey15",
  core_linewidth     = 0.3,
  non_core_alpha      = 0.08,
  non_core_line_alpha = 0.6,
  non_core_linewidth  = 0.2
)

theme_fig <- theme_classic(base_size = TEXT_PT) +
  theme(
    plot.title          = element_text(size = TITLE_PT, face = "bold", margin = margin(b = 0.5, unit = "mm")),
    plot.subtitle       = element_text(size = TEXT_PT, colour = "grey20", margin = margin(b = 1.5, unit = "mm")),
    plot.title.position = "plot",
    plot.margin         = margin(t = 0, r = SPACING_MM, b = SPACING_MM, l = 0, unit = "mm"),
    axis.line           = element_line(colour = "grey40", linewidth = 0.25),
    axis.ticks          = element_line(colour = "grey40", linewidth = 0.25),
    axis.ticks.length   = unit(0.8, "mm"),
    axis.text           = element_text(size = TICK_PT, colour = "grey30"),
    axis.title          = element_text(size = TEXT_PT, colour = "grey30"),
    legend.position     = "none"
  )

fig_annotation <- plot_annotation(
  theme = theme(plot.margin = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm"))
)

# --- Core ---------------------------------------------------------------------

# Core = morphospace (95% contour) shared by all realms for a given use;
# non-core = part of each realm's morphospace outside that core.
core_obj <- compute_morphospace_core(contours_all, PC_SET, use_order, realm_order)

core_use <- core_obj$use %>%
  mutate(Usage = factor(Usage, levels = use_order)) %>%
  arrange(Usage)

core_use_realm <- core_obj$realm %>%
  mutate(
    Usage = factor(Usage, levels = use_order),
    Realm = factor(Realm, levels = realm_order)
  ) %>%
  arrange(Usage, Realm)

print(core_use)

# --- Figure -------------------------------------------------------------------

## --- (a) Panels --------------------------------------------------------------

lims <- get_shared_limits(contours_all %>% filter(Ecoregion %in% realm_order), PC_SET)

panels <- purrr::imap(use_order, function(u, i) {
  pct <- core_use$pct_core[core_use$Usage == u]

  plot_morphospace_core(core_obj, u, eco_palette, lims, CORE_STYLE) +
    labs(
      title    = paste0(letters[i], "  ", u),
      subtitle = sprintf("Core: %.1f%%", pct),
      x        = if (i > 2) "PC1" else NULL,
      y        = if (i %% 2 == 1) "PC2" else NULL
    ) +
    theme_fig
})

## --- (b) Layout --------------------------------------------------------------

# First pass: fixed extent (titles, axes, margins) to size the panels 1:1
build_fig <- function(panel_w_mm = NULL) {
  layout <- if (is.null(panel_w_mm)) {
    plot_layout(ncol = 2)
  } else {
    plot_layout(
      ncol    = 2,
      widths  = unit(panel_w_mm, "mm"),
      heights = unit(panel_w_mm * diff(lims$ylim) / diff(lims$xlim), "mm")
    )
  }
  wrap_plots(panels) + layout + fig_annotation
}

panel_w_mm <- (FIG_WIDTH_MM - measure_fixed_extent(build_fig(), FIG_WIDTH_MM)$width_mm) / 2

fig <- build_fig(panel_w_mm)

FIG_HEIGHT_MM <- measure_fixed_extent(fig, FIG_WIDTH_MM)$height_mm

# --- Save ---------------------------------------------------------------------

saveRDS(core_use, "output/morphospace_core_use.rds")
saveRDS(core_use_realm, "output/morphospace_core_use_realm.rds")
readr::write_csv(core_use, "output/morphospace_core_use.csv")
readr::write_csv(core_use_realm, "output/morphospace_core_use_realm.csv")

out_dir <- "figures/02d_Fig_Morphospace_Core_Realm"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "Fig_Morphospace_Core_Realm.pdf"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", bg = "white")
ggsave(file.path(out_dir, "Fig_Morphospace_Core_Realm.png"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", dpi = 300, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
