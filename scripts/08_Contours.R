# --- 08_Contours --------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
pca_trait     <- flip_pc1(readRDS("dataPrepared/pca_trait.rds"))

## --- Parameters --------------------------------------------------------------

PC_SETS         <- list(PC1PC2 = c(1, 2), PC3PC4 = c(3, 4))
N_DIVISIONS     <- 200
BUILD_THRESHOLD <- 0.999
QUANT_LEVEL     <- CORE_QUANT

# --- Contours -----------------------------------------------------------------

pca_by_realm <- lapply(setNames(REALMS, REALMS), function(r) {
  subset_pca_to_species(pca_trait, species_realm$Species[species_realm$Realm == r])
})

runs <- tidyr::expand_grid(PCset = names(PC_SETS), Usage = USAGES, Realm = REALMS)

contours <- purrr::pmap(runs, function(PCset, Usage, Realm) {
  message("Contour: ", PCset, " | ", Usage, " | ", Realm)
  built <- build_funspace_with_n(pca_by_realm[[Realm]], usage = Usage, PCs = PC_SETS[[PCset]],
                                 n_divisions = N_DIVISIONS, threshold = BUILD_THRESHOLD)
  extract_contour_df(built$fs, quant_level = QUANT_LEVEL)
})

contours_all <- purrr::map2_dfr(contours, seq_len(nrow(runs)), function(ctr, i) {
  if (is.null(ctr)) return(NULL)
  ctr %>% mutate(runs[i, ])
})

# --- Save ---------------------------------------------------------------------

saveRDS(contours_all, "output/contours.rds")

# --- Session ------------------------------------------------------------------

sessionInfo()
