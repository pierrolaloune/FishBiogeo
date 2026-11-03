# --- 09_Core ------------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

contours_all       <- readRDS("output/realm_contours_overlap.rds")   # 06
pca_trait          <- flip_pc1(readRDS("dataPrepared/pca_trait.rds"))   # PC1 flipped as in 06
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Traits   <- as.data.frame(readRDS("dataPrepared/FishMORPH_Traits.rds"))
core_tpd           <- readRDS("output/core_tpd.rds")                # 08 (4D core null model)
scores_long        <- readRDS("output/pca_scores_long_use_realm.rds")   # 07
mean_pc_null       <- readr::read_csv("output/mean_PC_null_model.csv", show_col_types = FALSE)   # 07

## --- (a) Parameters ----------------------------------------------------------

use_order   <- c("Fisheries", "Aquarium", "Aquaculture", "Game fish")
realm_order <- names(eco_palette)
PC_SET      <- "PC1PC2"
PC_AXES     <- c(1, 2)   # axes of PC_SET
AXIS_LABS   <- paste0("PC", PC_AXES)

CORE_4D_SPACE <- "4D (PC1-PC4)"
CORE_4D_QUANT <- 0.95   # quantile of the 4D test shown under the morphospaces

TITLE_A <- "a  Morphological common core of each human use across biogeographical realms"
TITLE_B <- "b  Morphological spectra of each human use across biogeographical realms"

FIG_WIDTH_MM  <- 183
MARGIN_MM     <- 2
SPACING_MM    <- 3
TITLE_ROW_MM  <- 6
RIDGE_H_MM    <- 95
LEGEND_MM     <- 18

TITLE_PT <- 8
STATS_PT <- 6.5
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

RIDGE_STYLE <- list(
  ridge_linewidth = 0.2,
  world_linewidth = 0.25,
  band_fill       = "grey75",
  band_alpha      = 0.55,
  zero_col        = "black",
  zero_linewidth  = 0.5,
  zero_linetype   = "solid",
  tri_size        = 0.8,
  tri_dx          = 0.3,    # PC units right of the ridge end
  tri_nudge       = 0.25,   # above the realm baseline
  tri_stroke      = 0.2,
  tri_col         = "grey20"
)

theme_morpho <- theme_classic(base_size = TEXT_PT) +
  theme(
    plot.title          = element_text(size = TEXT_PT + 1, face = "bold", margin = margin(b = 1, unit = "mm")),
    plot.title.position = "panel",
    plot.caption        = element_text(size = STATS_PT, colour = "grey10", hjust = 0.5,
                                       lineheight = 1.1, margin = margin(t = 1.5, unit = "mm")),
    plot.caption.position = "panel",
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

# --- Species in the core ------------------------------------------------------

## --- (a) Used species --------------------------------------------------------

# Same species pool as the 06 contours: native and extant in the realm
species_realm <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(Native_Exotic == "native", Status_extinct == "null", Ecoregion %in% realm_order) %>%
  distinct(Species, Realm = Ecoregion)

scores_xy <- pca_trait$pca_object$scores[, PC_AXES]

used_points <- pca_trait$uses %>%
  tibble::rownames_to_column("Species") %>%
  select(Species, all_of(use_order)) %>%
  pivot_longer(-Species, names_to = "Usage", values_to = "used") %>%
  filter(used == 1, Species %in% species_realm$Species, Species %in% rownames(scores_xy)) %>%
  transmute(Usage, Species, x = scores_xy[Species, 1], y = scores_xy[Species, 2]) %>%
  flag_in_core(core_obj$core_sf)

## --- (b) Table ---------------------------------------------------------------

species_realms <- species_realm %>%
  mutate(Realm = factor(Realm, levels = realm_order)) %>%
  arrange(Realm) %>%
  group_by(Species) %>%
  summarise(Realm = paste(Realm, collapse = ", "), .groups = "drop")

family_lookup <- FishMorph_Traits %>%
  transmute(
    Species = str_squish(str_replace_all(Genus.species, "\\.", " ")),
    Family  = as.character(Family)
  ) %>%
  distinct(Species, .keep_all = TRUE)

# One row per species in the core of at least one use (1 = in the core of this use)
core_species <- used_points %>%
  filter(in_core) %>%
  transmute(Species, Usage = factor(Usage, levels = use_order), in_core = 1L) %>%
  pivot_wider(names_from = Usage, values_from = in_core, names_expand = TRUE) %>%
  left_join(species_realms, by = "Species") %>%
  left_join(family_lookup, by = "Species") %>%
  arrange(Realm, Family, Species) %>%
  select(Species, Family, Realm, all_of(use_order))

## --- (c) Counts per realm ----------------------------------------------------

core_use_realm <- core_use_realm %>%
  left_join(
    used_points %>%
      inner_join(species_realm, by = "Species", relationship = "many-to-many") %>%
      group_by(
        Usage = factor(Usage, levels = use_order),
        Realm = factor(Realm, levels = realm_order)
      ) %>%
      summarise(n_sp_core = sum(in_core), .groups = "drop"),
    by = c("Usage", "Realm")
  ) %>%
  mutate(pct_sp_core = 100 * n_sp_core / n_used)

print(core_species %>% summarise(n_species = n(), across(all_of(use_order), ~ sum(.x, na.rm = TRUE))))
print(core_use_realm %>% select(Usage, Realm, n_used, n_sp_core, pct_sp_core), n = Inf)

# --- 4D core null model (08) -------------------------------------------------

## --- (a) Threshold sensitivity table -----------------------------------------

core_4d <- core_tpd %>%
  filter(Space == CORE_4D_SPACE) %>%
  mutate(Usage = factor(Usage, levels = use_order)) %>%
  arrange(Quantile, Usage)

core_4d_table <- core_4d %>%
  transmute(
    Threshold               = sprintf("%.0f%%", 100 * Quantile),
    Use                     = as.character(Usage),
    `Observed (%)`          = sprintf("%.2f", Observed),
    `Expected (%) [95% CI]` = sprintf("%.2f [%.2f, %.2f]", MeanRd, CI025Rd, CI975Rd),
    SES                     = if_else(is.finite(SES), sprintf("%.1f", SES), NA_character_),
    P                       = fmt_p(Pval)
  )

print(core_4d_table, n = Inf, width = Inf)

## --- (b) Labels --------------------------------------------------------------

core_4d_labels <- core_4d %>%
  filter(abs(Quantile - CORE_4D_QUANT) < 1e-9) %>%
  mutate(label = core_stats_label(Observed, SES, Pval)) %>%
  { setNames(.$label, as.character(.$Usage)) }

# --- Mean PC scores null model (07) ------------------------------------------

mean_pc <- mean_pc_null %>%
  filter(Axis %in% AXIS_LABS) %>%
  mutate(
    Use   = factor(Use, levels = use_order),
    Realm = factor(Realm, levels = c(realm_order, "World")),
    Axis  = factor(Axis, levels = AXIS_LABS)
  ) %>%
  arrange(Axis, Use, Realm) %>%
  mutate(across(c(Use, Realm, Axis), as.character))

mean_pc_table <- mean_pc %>%
  transmute(
    Axis, Use, Realm,
    n                         = `n used`,
    `Observed mean`           = sprintf("%.2f", `Mean observed`),
    `Expected mean [95% CI]`  = sprintf("%.2f [%.2f, %.2f]", `Mean null`, `Null CI 2.5%`, `Null CI 97.5%`),
    SES                       = if_else(is.finite(SES), sprintf("%.1f", SES), NA_character_),
    P                         = as.character(P)
  )

print(mean_pc_table, n = Inf, width = Inf)

# Realms whose mean differs from the null model: triangle on the ridges
mean_pc_flags <- mean_pc %>%
  filter(Realm %in% realm_order, Direction %in% c("Higher than expected", "Lower than expected")) %>%
  transmute(
    use       = Use,
    realm     = Realm,
    axis      = Axis,
    mean      = `Mean observed`,
    tri_shape = if_else(Direction == "Higher than expected", 24L, 25L)
  )

# --- Figure -------------------------------------------------------------------

## --- (a) Morphospaces --------------------------------------------------------

lims <- get_centered_limits(contours_all %>% filter(Ecoregion %in% realm_order), PC_SET)

panels_a <- purrr::imap(use_order, function(u, i) {
  plot_morphospace_core(core_obj, u, eco_palette, lims, CORE_STYLE) +
    annotate(
      "text", x = lims$xlim[1] + 0.03 * diff(lims$xlim), y = lims$ylim[2], label = core_4d_labels[[u]],
      hjust = 0, vjust = 1, size = TICK_PT / .pt, lineheight = 1, colour = "grey20"
    ) +
    labs(
      title   = u,
      x       = AXIS_LABS[1],
      y       = if (i == 1) AXIS_LABS[2] else NULL
    ) +
    theme_morpho
})

## --- (b) Ridges --------------------------------------------------------------

eco_order <- c("World", realm_order)

panels_b <- purrr::imap(use_order, function(u, i) {
  plot_core_ridges_use(
    scores_long$df_long, scores_long$world_long, u, AXIS_LABS, eco_order,
    eco_palette, lims, core_bands = NULL, mean_pc_flags, RIDGE_STYLE, base_size = TEXT_PT
  ) +
    labs(x = "PC score") +
    theme_ridges +
    if (i < length(use_order)) theme(strip.text.y = element_blank()) else theme()
})

legend_a <- plot_realm_legend(eco_palette, CORE_STYLE, text_pt = TEXT_PT)

## --- (c) Layout --------------------------------------------------------------

title_row <- function(txt) {
  wrap_elements(full = grid::textGrob(
    txt, x = 0, hjust = 0,
    gp = grid::gpar(fontsize = TITLE_PT, fontface = "bold")
  ))
}

design <- "
AAAAA
BCDEF
GGGGG
HIJK#
"

# First pass: fixed extent (axes, captions, margins, legend) to size the panels 1:1
build_fig <- function(panel_w_mm = NULL) {
  layout <- if (is.null(panel_w_mm)) {
    plot_layout(
      design = design,
      widths = unit(c(1, 1, 1, 1, LEGEND_MM), c(rep("null", 4), "mm"))
    )
  } else {
    plot_layout(
      design  = design,
      widths  = unit(c(rep(panel_w_mm, 4), LEGEND_MM), "mm"),
      heights = unit(c(TITLE_ROW_MM, panel_w_mm * diff(lims$ylim) / diff(lims$xlim),
                       TITLE_ROW_MM, RIDGE_H_MM), "mm")
    )
  }
  wrap_plots(c(list(title_row(TITLE_A)), panels_a, list(legend_a), list(title_row(TITLE_B)), panels_b)) +
    layout + fig_annotation
}

panel_w_mm <- (FIG_WIDTH_MM - measure_fixed_extent(build_fig(), FIG_WIDTH_MM)$width_mm) / 4

fig <- build_fig(panel_w_mm)

FIG_HEIGHT_MM <- measure_fixed_extent(fig, FIG_WIDTH_MM)$height_mm

# --- Save ---------------------------------------------------------------------

saveRDS(core_use, "output/morphospace_core_use.rds")
saveRDS(core_use_realm, "output/morphospace_core_use_realm.rds")
readr::write_csv(core_use, "output/morphospace_core_use.csv")
readr::write_csv(core_use_realm, "output/morphospace_core_use_realm.csv")
saveRDS(core_species, "output/morphospace_core_species.rds")
readr::write_csv(core_species, "output/morphospace_core_species.csv", na = "")
readr::write_csv(core_4d_table, "output/morphospace_core_4D_threshold.csv", na = "")
readr::write_csv(mean_pc_table, "output/morphospace_mean_PC_SES_PC1PC2.csv", na = "")

out_dir <- "figures/Fig2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "Fig_Morphospace_Core_Realm.pdf"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", bg = "white")
ggsave(file.path(out_dir, "Fig_Morphospace_Core_Realm.png"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", dpi = 300, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
