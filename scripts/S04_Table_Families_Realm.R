# --- S04_Table_Families_Realm -------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait          <- readRDS("dataPrepared/pca_trait.rds")
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Traits   <- as.data.frame(readRDS("dataPrepared/FishMORPH_Traits.rds"))

## --- (a) Parameters ----------------------------------------------------------

use_order <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")

realm_order <- c(
  "Afrotropic",
  "Australasia",
  "Indo-Malay",
  "Nearctic",
  "Neotropic",
  "Palearctic"
)

TOP_N_FAM <- 5L

dir.create("output", showWarnings = FALSE, recursive = TRUE)

## --- (b) Filter --------------------------------------------------------------

trait_species <- rownames(pca_trait$traits_scores)

family_lookup <- FishMorph_Traits %>%
  transmute(
    Species = str_squish(str_replace_all(Genus.species, "\\.", " ")),
    Family
  ) %>%
  filter(!is.na(Family), Family != "") %>%
  distinct(Species, .keep_all = TRUE)

sp_realm <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    Ecoregion %in% realm_order,
    !is.na(Species), Species != ""
  ) %>%
  distinct(Realm = Ecoregion, Species) %>%
  filter(Species %in% trait_species) %>%
  inner_join(family_lookup, by = "Species")

uses_flags <- pca_trait$uses %>%
  tibble::rownames_to_column("Species") %>%
  select(Species, all_of(use_order)) %>%
  pivot_longer(-Species, names_to = "Use", values_to = "used") %>%
  filter(used == 1) %>%
  mutate(Use = factor(Use, levels = use_order)) %>%
  select(Species, Use)

# --- Family composition by realm ----------------------------------------------

family_by_realm <- sp_realm %>%
  distinct(Realm, Species, Family) %>%
  count(Realm, Family, name = "n_species") %>%
  group_by(Realm) %>%
  mutate(
    n_realm     = sum(n_species),
    pct_species = 100 * n_species / n_realm,
    rank        = rank(-n_species, ties.method = "min")
  ) %>%
  arrange(Family, .by_group = TRUE) %>%
  slice_max(n_species, n = TOP_N_FAM, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(Realm = factor(Realm, levels = realm_order)) %>%
  arrange(Realm, rank)

family_by_realm_table <- family_by_realm %>%
  transmute(
    Realm        = as.character(Realm),
    Rank         = rank,
    Family       = Family,
    `n species`  = n_species,
    `n realm`    = n_realm,
    `% of realm` = round(pct_species, 2)
  )

print(family_by_realm_table, n = Inf)

# --- Family composition by realm x use ----------------------------------------

sp_realm_use <- sp_realm %>%
  distinct(Realm, Species, Family) %>%
  inner_join(uses_flags, by = "Species")

family_by_realm_use <- sp_realm_use %>%
  count(Realm, Use, Family, name = "n_species") %>%
  group_by(Realm, Use) %>%
  mutate(
    n_used      = sum(n_species),
    pct_species = 100 * n_species / n_used,
    rank        = rank(-n_species, ties.method = "min")
  ) %>%
  arrange(Family, .by_group = TRUE) %>%
  slice_max(n_species, n = TOP_N_FAM, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    Realm = factor(Realm, levels = realm_order),
    Use   = factor(Use, levels = use_order)
  ) %>%
  arrange(Realm, Use, rank)

family_by_realm_use_table <- family_by_realm_use %>%
  transmute(
    Realm             = as.character(Realm),
    Use               = as.character(Use),
    Rank              = rank,
    Family            = Family,
    `n species`       = n_species,
    `n used in realm` = n_used,
    `% of used`       = round(pct_species, 2)
  )

print(family_by_realm_use_table, n = Inf)

print(as.data.frame(family_by_realm_table %>% filter(Rank == 1)), row.names = FALSE)
print(as.data.frame(family_by_realm_use_table %>% filter(Rank == 1)), row.names = FALSE)

# --- Save ---------------------------------------------------------------------

readr::write_csv(family_by_realm_table,
                 "output/Supplementary_Table_Families_byRealm.csv", na = "")
readr::write_csv(family_by_realm_use_table,
                 "output/Supplementary_Table_Families_byRealm_byUse.csv", na = "")

saveRDS(family_by_realm_table,     "output/Supplementary_Table_Families_byRealm.rds")
saveRDS(family_by_realm_use_table, "output/Supplementary_Table_Families_byRealm_byUse.rds")

# --- Session ------------------------------------------------------------------

sessionInfo()
