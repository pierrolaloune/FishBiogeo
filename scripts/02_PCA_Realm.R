# --- 02_PCA_Realm -------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait          <- readRDS("dataPrepared/pca_trait.rds")
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")

## --- (a) Parameters ----------------------------------------------------------

ecoregions <- unique(GloBasinFish_clean$Ecoregion)
ecoregions <- ecoregions[ecoregions != ""]

# --- PCA subsets by realm -----------------------------------------------------

pca_by_realm <- purrr::map(ecoregions, create_pca_ecoregion,
                           pca_trait = pca_trait, fish_df = GloBasinFish_clean)
names(pca_by_realm) <- ecoregions

# --- Save ---------------------------------------------------------------------

for (ecoregion in ecoregions) {
  saveRDS(pca_by_realm[[ecoregion]], file = paste0("output/pca_", ecoregion, ".rds"))
}

# --- Session ------------------------------------------------------------------

sessionInfo()
