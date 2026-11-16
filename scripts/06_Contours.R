# --- 06_Contours --------------------------------------------------------------

# 95% density contours of the species used in each realm, for each use, on the
# PC1-PC2 and PC3-PC4 planes (funspace). Read by script 09 (Fig. 3, fig. S1).

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
pca_trait     <- flip_pc1(readRDS("dataPrepared/pca_trait.rds"))

## --- (a) Parameters ----------------------------------------------------------

PC_SETS         <- list(PC1PC2 = c(1, 2), PC3PC4 = c(3, 4))
N_DIVISIONS     <- 200
BUILD_THRESHOLD <- 0.999
QUANT_LEVEL     <- 0.95
LOW_N_THRESHOLD <- 10

# --- Contours -----------------------------------------------------------------

pca_by_realm <- lapply(setNames(REALMS, REALMS), function(r) {
  subset_pca_to_species(pca_trait, species_realm$Species[species_realm$Realm == r])
})

runs <- tidyr::expand_grid(PCset = names(PC_SETS), Usage = USAGES, Realm = REALMS)

contours <- purrr::pmap(runs, function(PCset, Usage, Realm) {
  message("Contour: ", PCset, " | ", Usage, " | ", Realm)
  built <- build_funspace_with_n(pca_by_realm[[Realm]], usage = Usage, PCs = PC_SETS[[PCset]],
                                 n_divisions = N_DIVISIONS, threshold = BUILD_THRESHOLD)
  list(n_used = built$n_used, contour = extract_contour_df(built$fs, quant_level = QUANT_LEVEL))
})

n_summary <- runs %>%
  mutate(
    n_used        = purrr::map_int(contours, "n_used"),
    contour_drawn = !purrr::map_lgl(contours, ~ is.null(.x$contour)),
    low_n_flag    = n_used < LOW_N_THRESHOLD
  )

contours_all <- purrr::map2_dfr(contours, seq_len(nrow(runs)), function(ctr, i) {
  if (is.null(ctr$contour)) return(NULL)
  ctr$contour %>% mutate(runs[i, ], n_used = ctr$n_used, low_n_flag = ctr$n_used < LOW_N_THRESHOLD)
})

# --- Figures (extra) ----------------------------------------------------------

for (pc_set in names(PC_SETS)) {
  save_figure(plot_contours(contours_all, pc_set, PC_SETS[[pc_set]]),
              paste0("Contours_", pc_set), 457, 107, dir = "figures/Extra")
}

# --- Save ---------------------------------------------------------------------

saveRDS(contours_all, "output/contours.rds")
write_csv(n_summary, "output/contours_n_summary.csv")

# --- Session ------------------------------------------------------------------

sessionInfo()
