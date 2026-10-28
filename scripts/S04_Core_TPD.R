# --- S04_Core_TPD -------------------------------------------------------------

# Robustness of the morphospace core (03b): core rebuilt from the 4D TPDs
# (PC1-PC4) and from their PC1 x PC2 projection, at the 90, 95 and 99% quantiles.

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

tpd_trait          <- readRDS("dataPrepared/tpd_trait.rds")
pca_trait          <- readRDS("dataPrepared/pca_trait.rds")
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")

## --- (a) Parameters ----------------------------------------------------------

use_order   <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")
realm_order <- names(eco_palette)

QUANTS      <- c(q90 = 0.90, q95 = 0.95, q99 = 0.99)
SPACE_NAMES <- c(c4 = "4D (PC1-PC4)", c2 = "2D (PC1-PC2)")
N_REPS_CORE <- 999L
SEED_CORE   <- 123L
CORE_NULL_FILE <- sprintf("output/S04_core_tpd_null_B%d.rds", N_REPS_CORE)

## --- (b) Filter --------------------------------------------------------------

# Same species pool as 03b: native and extant in the realm, with a TPD
species_realm <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(Native_Exotic == "native", Status_extinct == "null", Ecoregion %in% realm_order) %>%
  distinct(Species, Realm = Ecoregion) %>%
  filter(Species %in% names(tpd_trait$TPDs), Species %in% rownames(pca_trait$uses))

pool <- split(species_realm$Species, species_realm$Realm)[realm_order]

used <- purrr::map(setNames(use_order, use_order), function(u) {
  purrr::map(pool, ~ .x[pca_trait$uses[.x, u] %in% 1])
})

n_used <- purrr::map(used, lengths)

# --- PCA variance -------------------------------------------------------------

sdev <- pca_trait$pca_object$sdev

pca_variance <- tibble(
  Axis           = paste0("PC", seq_along(sdev)),
  pct_var        = 100 * sdev^2 / sum(sdev^2),
  pct_var_cumul  = cumsum(pct_var)
)

print(pca_variance)

# --- Core ---------------------------------------------------------------------

sp_cells <- tpd_species_cells(tpd_trait)

# Core = cells inside the quantile of the TPDc of all six realms, as % of their union
core_obs <- purrr::map(used, ~ tpd_core_pct(purrr::map(.x, tpd_realm_hdr,
                                                        sp_cells = sp_cells, quants = QUANTS)))

# --- Null model ---------------------------------------------------------------

## --- (a) Random cores --------------------------------------------------------

# In each realm, the n species used for a use are drawn at random among all native
# species of that realm (used or not); TPDc, quantiles and core are rebuilt.
if (!file.exists(CORE_NULL_FILE)) {
  core_null <- run_null_core_tpd(pool, n_used, sp_cells, QUANTS,
                                 B = N_REPS_CORE, seed = SEED_CORE)
  saveRDS(core_null, CORE_NULL_FILE)
}

core_null <- readRDS(CORE_NULL_FILE)

## --- (b) SES -----------------------------------------------------------------

core_tpd <- purrr::map_dfr(use_order, function(u) {
  purrr::map_dfr(names(core_obs[[u]]), function(k) {
    null_vals <- core_null[[u]][, k]
    perm_stats(core_obs[[u]][[k]], null_vals) %>%
      mutate(
        Usage          = u,
        Space          = SPACE_NAMES[[sub(" .*", "", k)]],
        Quantile       = QUANTS[[sub(".* ", "", k)]],
        pct_null_zero  = 100 * mean(null_vals == 0),
        .before = 1
      )
  })
}) %>%
  # BH family: the four uses, per space and quantile
  group_by(Space, Quantile) %>%
  mutate(
    Padj = null_padj(Pval),
    Dir  = null_direction(SES, Padj)
  ) %>%
  ungroup() %>%
  mutate(
    Usage = factor(Usage, levels = use_order),
    Space = factor(Space, levels = SPACE_NAMES)
  ) %>%
  arrange(Space, Quantile, Usage)

## --- (c) Table ---------------------------------------------------------------

# SES is not reported: in 4D most random cores are empty and the null sd is ~0
core_tpd_table <- core_tpd %>%
  transmute(
    Space,
    Quantile               = sprintf("%.0f%%", 100 * Quantile),
    Use                    = as.character(Usage),
    `Observed (%)`         = round(Observed, 2),
    `Null mean (%)`        = round(MeanRd, 2),
    `Null 95% CI`          = sprintf("%.2f - %.2f", CI025Rd, CI975Rd),
    `Empty null cores (%)` = round(pct_null_zero, 1),
    P                      = fmt_p(Pval),
    `P (BH)`               = fmt_p(Padj),
    Direction              = Dir
  )

print(core_tpd_table, n = Inf, width = Inf)

# --- Save ---------------------------------------------------------------------

saveRDS(core_tpd, "output/S04_core_tpd.rds")
readr::write_csv(core_tpd_table, "output/S04_core_tpd_table.csv", na = "")
readr::write_csv(pca_variance, "output/S04_pca_variance.csv")

# --- Session ------------------------------------------------------------------

sessionInfo()
