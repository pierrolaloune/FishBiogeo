# --- 05_FD_Metrics ------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- readRDS("dataPrepared/pca_trait.rds")
pca_trait$uses <- pca_trait$uses %>%
  select(-Bait)

tpd_traits <- readRDS("dataPrepared/tpd_trait.rds")

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds") %>%
  select(-Bait)

## --- (a) Parameters ----------------------------------------------------------

realm_order <- c("Neotropic", "Afrotropic", "Indo-Malay", "Australasia",
                 "Nearctic", "Palearctic")
usage_order <- c("All uses", "Game fish", "Aquarium", "Aquaculture",
                 "Fisheries")

B_REPS    <- 999
SEED      <- 123
FRED_FILE <- sprintf("output/SES_FRed_B%d.rds", B_REPS)

## --- (b) Filter --------------------------------------------------------------

GloBasinFish_filtered <- GloBasinFish_clean %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    !is.na(Ecoregion),
    Ecoregion != "",
    !is.na(Species),
    Species != ""
  )

# --- TPDc per realm -----------------------------------------------------------

TPD_by_eco <- TPD_by_ecoregion(
  fish_df = GloBasinFish_filtered,
  global_TPDsp = tpd_traits,
  ecoregion_col = "Ecoregion",
  species_col = "Species",
  min_species = 10
)

community_mats_by_eco <- function_matrice_EU(
  fish_df = GloBasinFish_filtered,
  uses_df = pca_trait$uses,
  ecoregion_col = "Ecoregion",
  species_col = "Species"
)

TPDc_by_eco <- compute_TPDc_by_eco(
  TPD_by_eco = TPD_by_eco,
  community_mats_by_eco = community_mats_by_eco
)

# --- FRed ---------------------------------------------------------------------

if (!file.exists(FRED_FILE)) {
  ses_FRed_raw <- run_null_FRed_all_realms(
    TPD_by_eco = TPD_by_eco,
    TPDc_by_eco = TPDc_by_eco,
    B = B_REPS,
    keep_row = "All",
    seed = SEED
  ) %>%
    filter(usage != "All")
  saveRDS(ses_FRed_raw, FRED_FILE)
}

ses_FRed <- readRDS(FRED_FILE) %>%
  select(Realm = realm, Usage = usage, FRed = redundancy, FRed_SES = SES, FRed_p = Pval)

# --- FRic, FEve, FDiv ---------------------------------------------------------

FD_obs <- FD_by_realm(TPDc_by_eco) %>%
  group_by(Realm) %>%
  mutate(FRic_pct = 100 * FRic / FRic[Usage == "All"]) %>%
  ungroup() %>%
  left_join(fric_pct_global(TPDc_by_eco), by = c("Realm", "Usage")) %>%
  left_join(richness_by_realm(TPDc_by_eco), by = c("Realm", "Usage"))

## --- (a) FRic null model -----------------------------------------------------

FRic_null <- run_null_FRic_by_realm(TPDc_by_eco, tpd_traits, B = B_REPS, seed = SEED)

# --- Final table --------------------------------------------------------------

final_table <- FD_obs %>%
  filter(Usage != "All") %>%
  left_join(FRic_null %>% select(Realm, Usage, n, FRic_SES, FRic_p),
            by = c("Realm", "Usage")) %>%
  left_join(ses_FRed, by = c("Realm", "Usage")) %>%
  mutate(
    Realm = factor(Realm, levels = realm_order),
    Usage = factor(Usage, levels = usage_order)
  ) %>%
  # BH family: one per metric, the four uses together, "All uses" apart
  group_by(fdr_family = Usage == "All uses") %>%
  mutate(
    FRic_padj = null_padj(FRic_p),
    FRed_padj = null_padj(FRed_p)
  ) %>%
  ungroup() %>%
  arrange(Realm, Usage) %>%
  select(Realm, Usage, n,
         FRic, FRic_pct, FRic_pct_glob, FRic_SES, FRic_p, FRic_padj,
         FEve, FDiv,
         FRed, FRed_SES, FRed_p, FRed_padj)

print(final_table, n = Inf, width = Inf)

# --- Save ---------------------------------------------------------------------

saveRDS(final_table, "output/Table_Functional_metrics_SES.rds")
readr::write_csv(final_table, "output/Table_Functional_metrics_SES.csv", na = "")
readr::write_csv(FD_obs, "output/FD_obs_realm_use.csv", na = "")

# --- Session ------------------------------------------------------------------

sessionInfo()
