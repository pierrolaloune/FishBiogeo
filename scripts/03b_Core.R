# --- 03b_Core -----------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

contours_all       <- readRDS("output/realm_contours_overlap.rds")   # 03a
pca_trait          <- flip_pc1(readRDS("dataPrepared/pca_trait.rds"))   # PC1 flipped as in 03a
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Traits   <- as.data.frame(readRDS("dataPrepared/FishMORPH_Traits.rds"))

## --- (a) Parameters ----------------------------------------------------------

use_order   <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")
realm_order <- names(eco_palette)
PC_SET      <- "PC1PC2"
PC_AXES     <- c(1, 2)   # axes of PC_SET

# Null model: contour settings as in 03a
N_DIVISIONS     <- 200
BUILD_THRESHOLD <- 0.999
QUANT_LEVEL     <- 0.95
N_REPS_CORE     <- 999L
SEED_CORE       <- 123L
CORE_NULL_FILE  <- "output/morphospace_core_null_B999.rds"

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

# --- Species in the core ------------------------------------------------------

## --- (a) Used species --------------------------------------------------------

# Same species pool as the 03a contours: native and extant in the realm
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

# --- Null model ---------------------------------------------------------------

## --- (a) Random cores --------------------------------------------------------

# In each realm, the n species used for a use are drawn at random among all native
# species of that realm (used or not); contours and core are rebuilt as in 03a.
if (!file.exists(CORE_NULL_FILE)) {
  realms_core <- as.character(unique(core_use_realm$Realm))

  pca_realm <- purrr::map(setNames(realms_core, realms_core), function(r) {
    subset_pca_to_ecoregion(flip_pc1(read_pca_eco(r)), r, rename(species_realm, Ecoregion = Realm))
  })

  n_used_use <- core_use_realm %>%
    { split(setNames(.$n_used, as.character(.$Realm)), .$Usage) }

  core_null <- run_null_core(
    pca_realm, n_used_use, PC_AXES,
    B           = N_REPS_CORE,
    seed        = SEED_CORE,
    n_divisions = N_DIVISIONS,
    threshold   = BUILD_THRESHOLD,
    quant_level = QUANT_LEVEL
  )
  saveRDS(core_null, CORE_NULL_FILE)
}

core_null <- readRDS(CORE_NULL_FILE)

## --- (b) SES -----------------------------------------------------------------

core_use_null <- core_use %>%
  left_join(core_null %>% mutate(Usage = factor(Usage, levels = use_order)), by = "Usage") %>%
  mutate(
    stats           = purrr::map2(pct_core, null_vals, perm_stats),
    null_mean_core  = purrr::map_dbl(stats, "MeanRd"),
    null_CI025_core = purrr::map_dbl(stats, "CI025Rd"),
    null_CI975_core = purrr::map_dbl(stats, "CI975Rd"),
    SES_core        = purrr::map_dbl(stats, "SES"),
    P_core          = purrr::map_dbl(stats, "Pval"),
    Nreps           = purrr::map_int(stats, "Nreps")
  ) %>%
  select(-null_vals, -stats) %>%
  mutate(
    Padj_core = null_padj(P_core),
    dir_core  = null_direction(SES_core, Padj_core)
  )

## --- (c) Table ---------------------------------------------------------------

core_null_table <- core_use_null %>%
  transmute(
    Use             = as.character(Usage),
    `Observed (%)`  = round(pct_core, 1),
    `Null mean (%)` = round(null_mean_core, 1),
    `Null 95% CI`   = sprintf("%.1f - %.1f", null_CI025_core, null_CI975_core),
    SES             = round(SES_core, 2),
    P               = fmt_p(P_core),
    `P (BH)`        = fmt_p(Padj_core),
    Direction       = dir_core
  )

print(core_null_table)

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
saveRDS(core_species, "output/morphospace_core_species.rds")
readr::write_csv(core_species, "output/morphospace_core_species.csv", na = "")
saveRDS(core_use_null, "output/morphospace_core_null.rds")
readr::write_csv(core_null_table, "output/morphospace_core_null_table.csv", na = "")

out_dir <- "figures/Fig2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "Fig_Morphospace_Core_Realm.pdf"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", bg = "white")
ggsave(file.path(out_dir, "Fig_Morphospace_Core_Realm.png"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", dpi = 300, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
