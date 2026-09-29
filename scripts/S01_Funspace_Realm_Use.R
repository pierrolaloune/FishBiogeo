# --- S01_Funspace_Realm_Use ---------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- readRDS("dataPrepared/pca_trait.rds")
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")

## --- (a) Parameters ----------------------------------------------------------

usage_cols <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish", "All uses")
eco_order  <- c("Neotropic", "Afrotropic", "Indo-Malay", "Australasia", "Nearctic", "Palearctic")

pc_sets <- list(
  PC1PC2 = c(1, 2),
  PC3PC4 = c(3, 4)
)

pnt_alpha <- 0.25
pad_frac  <- 0.06
n_ticks   <- 5
center_x0 <- TRUE
center_y0 <- FALSE

magma         <- paletteer::paletteer_c("viridis::magma", 256)
tpd_colors    <- c(magma[256], magma[130])
pnt_col_fixed <- grDevices::adjustcolor(magma[1], alpha.f = pnt_alpha)

out_dir <- "figures/S01_Funspace_Realm_Use"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## --- (b) Filter --------------------------------------------------------------

eco_species_all <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(
    !is.na(Ecoregion),
    Ecoregion != "",
    Native_Exotic == "native",
    Status_extinct == "null"
  ) %>%
  distinct(Ecoregion, Species)

ecoregions <- eco_order[eco_order %in% unique(eco_species_all$Ecoregion)]

# --- Figure + Save ------------------------------------------------------------

for (pc_set_name in names(pc_sets)) {
  PCs <- pc_sets[[pc_set_name]]

  lims_global <- get_global_limits_from_pca_trait(
    pca_trait, PCs,
    pad_frac = pad_frac,
    center_x0 = center_x0,
    center_y0 = center_y0
  )
  lims_global  <- make_square_limits(lims_global, center_x0 = center_x0)
  ticks_global <- get_pretty_ticks(lims_global, n = n_ticks)

  grDevices::pdf(file.path(out_dir, paste0("FS_All_panel_", pc_set_name, ".pdf")), width = 10, height = 12)
  op <- graphics::par(mar = c(1.6, 3.6, 1.6, 0.4), oma = c(2.2, 3.2, 2.2, 0.6))
  draw_all_realms_funspace(pca_trait, eco_species_all, ecoregions, usage_cols, PCs,
                           lims_global, ticks_global, tpd_colors, pnt_col_fixed)
  graphics::par(op)
  grDevices::dev.off()

  grDevices::png(file.path(out_dir, paste0("FS_All_panel_", pc_set_name, ".png")),
                 width = 2000, height = 2400, res = 200)
  op <- graphics::par(mar = c(1.6, 3.6, 1.6, 0.4), oma = c(2.2, 3.2, 2.2, 0.6))
  draw_all_realms_funspace(pca_trait, eco_species_all, ecoregions, usage_cols, PCs,
                           lims_global, ticks_global, tpd_colors, pnt_col_fixed)
  graphics::par(op)
  grDevices::dev.off()
}

# --- Session ------------------------------------------------------------------

sessionInfo()
