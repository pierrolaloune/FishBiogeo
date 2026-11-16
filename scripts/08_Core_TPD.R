# --- 08_Core_TPD --------------------------------------------------------------

# Common core of each use in the four-dimensional morphospace: cells inside the
# 90, 95 and 99% quantiles of the TPD of the used species of all six realms, as
# % of their union. Null model: the TPDs are permuted among the species used
# worldwide for the use, the species x realm table being fixed (same richness
# per realm, same species shared between realms). The null model is long: its
# results are saved and read back on later runs. Read by script 09.

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
tpd_trait     <- readRDS("dataPrepared/tpd_trait.rds")
pca_trait     <- readRDS("dataPrepared/pca_trait.rds")

## --- (a) Parameters ----------------------------------------------------------

QUANTS      <- c(q90 = 0.90, q95 = 0.95, q99 = 0.99)
SPACE_NAMES <- c(c4 = "4D (PC1-PC4)", c2 = "2D (PC1-PC2)")
NULL_FILE   <- sprintf("output/null_core_tpd_B%d.rds", N_REPS)

## --- (b) Used species of each realm ------------------------------------------

used <- lapply(setNames(USAGES, USAGES), function(u) {
  lapply(setNames(REALMS, REALMS), function(r) {
    species_realm$Species[species_realm$Realm == r & species_realm[[u]] == 1]
  })
})

# --- PCA variance -------------------------------------------------------------

sdev <- pca_trait$pca_object$sdev

pca_variance <- tibble(
  Axis          = paste0("PC", seq_along(sdev)),
  pct_var       = 100 * sdev^2 / sum(sdev^2),
  pct_var_cumul = cumsum(pct_var)
)

print(pca_variance)

# --- Core ---------------------------------------------------------------------

sp_cells <- tpd_species_cells(tpd_trait)

core_obs <- lapply(used, function(sp_r) tpd_core_pct(lapply(sp_r, tpd_realm_hdr, sp_cells = sp_cells,
                                                            quants = QUANTS)))

# --- Null model ---------------------------------------------------------------

if (!file.exists(NULL_FILE)) {
  saveRDS(null_core_tpd(used, sp_cells, QUANTS), NULL_FILE)
}

core_null <- readRDS(NULL_FILE)

core_tpd <- purrr::map_dfr(USAGES, function(u) {
  purrr::map_dfr(names(core_obs[[u]]), function(k) {
    perm_stats(core_obs[[u]][[k]], core_null[[u]][, k]) %>%
      mutate(
        Usage         = u,
        Space         = SPACE_NAMES[[sub(" .*", "", k)]],
        Quantile      = QUANTS[[sub(".* ", "", k)]],
        pct_null_zero = 100 * mean(core_null[[u]][, k] == 0),
        .before = 1
      )
  })
}) %>%
  mutate(Direction = null_direction(Pval),
         Usage     = factor(Usage, levels = USAGES),
         Space     = factor(Space, levels = SPACE_NAMES)) %>%
  arrange(Space, Quantile, Usage)

# --- Tables -------------------------------------------------------------------

# Sensitivity of the 4D core to the quantile threshold (supplementary table of Fig. 3)
table_core <- core_tpd %>%
  filter(Space == SPACE_NAMES[["c4"]]) %>%
  arrange(Quantile, Usage) %>%
  transmute(
    Threshold               = sprintf("%.0f%%", 100 * Quantile),
    Usage                   = as.character(Usage),
    `Observed (%)`          = sprintf("%.2f", Observed),
    `Expected (%) [95% CI]` = sprintf("%.2f [%.2f, %.2f]", MeanRd, CI025Rd, CI975Rd),
    SES                     = if_else(is.finite(SES), sprintf("%.1f", SES), NA_character_),
    P                       = fmt_p(Pval)
  )

print(table_core, n = Inf, width = Inf)

# --- Save ---------------------------------------------------------------------

saveRDS(core_tpd, "output/core_tpd.rds")
write_csv(core_tpd,     "output/core_tpd.csv", na = "")
write_csv(table_core,   "output/Table_core_thresholds.csv", na = "")
write_csv(pca_variance, "output/pca_variance.csv")

# --- Session ------------------------------------------------------------------

sessionInfo()
