# --- X04_Unique_Cells_Funspace_Realm ------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- readRDS("dataPrepared/pca_trait.rds")
pca_trait$uses <- pca_trait$uses %>% select(-Bait)
tpd_trait <- readRDS("dataPrepared/tpd_trait.rds")

pca_trait <- flip_pc1(pca_trait)
tpd_trait$data$evaluation_grid$Comp.1 <- -tpd_trait$data$evaluation_grid$Comp.1

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds") %>%
  select(-Bait)

## --- (a) Parameters ----------------------------------------------------------

realm_order <- c(
  "Afrotropic",
  "Australasia",
  "Indo-Malay",
  "Nearctic",
  "Neotropic",
  "Palearctic"
)
usage_order <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish", "All uses")

PCs     <- c(1, 2)
PC_COLS <- c("Comp.1", "Comp.2")

N_DIVISIONS       <- 200
BUILD_THRESHOLD   <- 0.999
MIN_CELLS_FOR_KDE <- 5

pad_frac  <- 0.06
center_x0 <- TRUE
center_y0 <- FALSE

magma      <- paletteer::paletteer_c("viridis::magma", 256)
tpd_colors <- c(magma[256], magma[130])

out_dir <- "figures/X04_Unique_Cells_Funspace_Realm"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## --- (b) Filter --------------------------------------------------------------

GloBasinFish_filtered <- GloBasinFish_clean %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    !is.na(Ecoregion), Ecoregion != "",
    !is.na(Species), Species != ""
  )

usage_long <- as.data.frame(pca_trait$uses) %>%
  rownames_to_column("Species") %>%
  pivot_longer(-Species, names_to = "Usage", values_to = "used") %>%
  filter(used == 1)

eco_usage <- GloBasinFish_filtered %>%
  distinct(Ecoregion, Species) %>%
  inner_join(usage_long, by = "Species") %>%
  filter(Species %in% names(tpd_trait$TPDs))

## --- (c) Shared grid ---------------------------------------------------------

lims <- get_global_limits_from_pca_trait(
  pca_trait, PCs,
  pad_frac = pad_frac,
  center_x0 = center_x0,
  center_y0 = center_y0
)
lims  <- make_square_limits(lims, center_x0 = center_x0)
ticks <- get_pretty_ticks(lims, n = 5)
trait_ranges_shared <- list(lims$xlim, lims$ylim)

# --- Unique cells -------------------------------------------------------------

fs_store     <- list()
summary_list <- list()

sp_scores <- pca_trait$pca_object$scores
eval_grid <- tpd_trait$data$evaluation_grid

for (u in usage_order) {

  message("Usage: ", u)
  fs_store[[u]] <- list()

  realms_present <- eco_usage %>%
    filter(Usage == u) %>%
    pull(Ecoregion) %>% unique() %>% intersect(realm_order)

  realm_species <- purrr::map(realms_present, function(n) {
    eco_usage %>% filter(Usage == u, Ecoregion == n) %>% pull(Species) %>% unique()
  })
  names(realm_species) <- realms_present

  realm_cells <- purrr::map(realm_species, fric_and_cells, tpd_trait = tpd_trait)
  names(realm_cells) <- realms_present

  for (n in realm_order) {

    if (!n %in% realms_present) {
      fs_store[[u]][[n]] <- NULL
      next
    }

    sp_n         <- realm_species[[n]]
    cells_n      <- realm_cells[[n]]$cells
    cells_other  <- unique(unlist(purrr::map(realm_cells[setdiff(realms_present, n)], "cells")))
    cells_unique <- setdiff(cells_n, cells_other)

    fs_unique <- build_funspace_from_points(
      cells_to_pc_coords(cells_unique, eval_grid, PC_COLS), trait_ranges_shared, PCs,
      N_DIVISIONS, BUILD_THRESHOLD, MIN_CELLS_FOR_KDE
    )
    fs_full <- build_funspace_from_points(
      cells_to_pc_coords(cells_n, eval_grid, PC_COLS), trait_ranges_shared, PCs,
      N_DIVISIONS, BUILD_THRESHOLD, MIN_CELLS_FOR_KDE
    )

    sp_in_scores <- intersect(sp_n, rownames(sp_scores))
    points_xy <- if (length(sp_in_scores) > 0) sp_scores[sp_in_scores, PCs, drop = FALSE] else NULL

    fs_store[[u]][[n]] <- list(
      fs_unique = fs_unique,
      fs_full   = fs_full,
      points_xy = points_xy
    )

    summary_list[[length(summary_list) + 1]] <- tibble::tibble(
      Usage          = u,
      Realm          = n,
      n_species      = length(sp_n),
      n_cells_realm  = length(cells_n),
      n_cells_unique = length(cells_unique),
      FRic_realm     = length(cells_n) * tpd_trait$data$cell_volume,
      FRic_unique    = length(cells_unique) * tpd_trait$data$cell_volume,
      funspace_built = !is.null(fs_unique)
    )
  }
}

unique_cells_summary <- bind_rows(summary_list) %>%
  mutate(
    Usage = factor(Usage, levels = usage_order),
    Realm = factor(Realm, levels = realm_order)
  ) %>%
  arrange(Usage, Realm)

# --- Save ---------------------------------------------------------------------

saveRDS(fs_store, "output/unique_cells_funspace_store.rds")
saveRDS(unique_cells_summary, "output/unique_cells_pc1pc2_summary.rds")
write.csv(unique_cells_summary, "output/unique_cells_pc1pc2_summary.csv", row.names = FALSE)

grDevices::png(file.path(out_dir, "UniqueCells_Morphospace_Grid_PC1PC2.png"),
               width = 2200, height = 2600, res = 200)
op <- graphics::par(mar = c(0.6, 1.6, 1.4, 0.4), oma = c(2.2, 2.6, 1.6, 0.6))
draw_unique_cells_grid(fs_store, realm_order, usage_order, eco_palette, lims, ticks, tpd_colors)
graphics::par(op)
grDevices::dev.off()

grDevices::pdf(file.path(out_dir, "UniqueCells_Morphospace_Grid_PC1PC2.pdf"), width = 11, height = 13)
op <- graphics::par(mar = c(0.6, 1.6, 1.4, 0.4), oma = c(2.2, 2.6, 1.6, 0.6))
draw_unique_cells_grid(fs_store, realm_order, usage_order, eco_palette, lims, ticks, tpd_colors)
graphics::par(op)
grDevices::dev.off()

# --- Session ------------------------------------------------------------------

sessionInfo()
