# --- 02_Data_Tables -----------------------------------------------------------

# Description of the data set (supplementary tables): number of basins, species
# and used species per realm, and the species excluded at each filtering step,
# starting from the raw occurrence database.

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

occurrences <- read.csv("dataPrepared/GloBasinFish.csv", sep = ";", header = TRUE)

traits <- read.table("dataPrepared/TraitFishImputed.txt", header = TRUE, sep = "",
                     stringsAsFactors = FALSE, check.names = FALSE)

pca_trait <- readRDS("dataPrepared/pca_trait.rds")

## --- (a) Parameters ----------------------------------------------------------

TRAITS      <- c("es", "ep", "ms", "mp", "elo", "wid", "pp", "ps", "cs", "svl", "bm")
USAGES_ALL  <- c(USAGES, "All uses")   # "All uses" includes the species used only as bait
POOL_LABEL  <- "All species"

## --- (b) Raw occurrences -----------------------------------------------------

trait_complete <- traits %>%
  rownames_to_column("Species") %>%
  drop_na(all_of(TRAITS)) %>%
  pull(Species) %>%
  str_squish() %>%
  str_to_lower()

uses_tbl <- pca_trait$uses %>%
  rownames_to_column("Species") %>%
  transmute(sp_key = str_to_lower(str_squish(Species)), across(all_of(USAGES_ALL), as.integer)) %>%
  distinct(sp_key, .keep_all = TRUE)

raw_occ <- occurrences %>%
  transmute(
    Basin   = X1.Basin.Name,
    Species = str_squish(str_replace_all(X6.Fishbase.Valid.Species.Name, "\\.", " ")),
    Realm   = if_else(Ecoregion == "Oceania", "Australasia", Ecoregion),
    Realm   = if_else(is.na(Realm) | Realm == "", NA_character_, Realm),
    sp_key  = str_to_lower(Species),
    is_named   = !is.na(Species) & Species != "",
    has_traits = sp_key %in% trait_complete,
    is_native  = str_to_lower(str_squish(X3.Native.Exotic.Status)) == "native",
    is_extant  = Status.ext == "null",
    has_realm  = !is.na(Realm)
  ) %>%
  left_join(uses_tbl, by = "sp_key") %>%
  mutate(has_use_info = sp_key %in% uses_tbl$sp_key,
         across(all_of(USAGES_ALL), ~ replace_na(.x, 0L)))

analysis_set <- raw_occ %>%
  filter(is_named, has_traits, is_native, is_extant, has_realm)

n_species_raw <- n_distinct(raw_occ$Species[raw_occ$is_named])

# --- Basins, species and used species per realm -------------------------------

realm_summary <- bind_rows(
  analysis_set,
  analysis_set %>% mutate(Realm = "Global")
) %>%
  group_by(Realm = factor(Realm, levels = c(REALMS, "Global"))) %>%
  summarise(
    Basins         = n_distinct(Basin),
    `Used species` = n_distinct(Species[`All uses` == 1L]),
    Species        = n_distinct(Species),
    .groups = "drop"
  ) %>%
  relocate(Species, .before = `Used species`)

print(realm_summary)

# --- Filtering cascade --------------------------------------------------------

cascade_keep <- with(raw_occ, list(
  "None (raw database)"           = rep(TRUE, nrow(raw_occ)),
  "Valid species name"            = is_named,
  "Complete morphological traits" = is_named & has_traits,
  "Native occurrences only"       = is_named & has_traits & is_native,
  "Extant species only"           = is_named & has_traits & is_native & is_extant,
  "Realm assigned"                = is_named & has_traits & is_native & is_extant & has_realm
))

filtering_cascade <- tibble(
  Step            = seq_along(cascade_keep) - 1L,
  Filter_added    = names(cascade_keep),
  N_records       = purrr::map_int(cascade_keep, sum),
  N_species       = purrr::map_int(cascade_keep, ~ n_distinct(raw_occ$Species[.x & raw_occ$is_named])),
  N_species_realm = purrr::map_int(cascade_keep, function(k) {
    raw_occ %>% filter(k, is_named, has_realm) %>% distinct(Species, Realm) %>% nrow()
  })
) %>%
  mutate(
    N_species_excluded_at_step = lag(N_species) - N_species,
    N_species_excluded_cumul   = n_species_raw - N_species,
    Pct_of_original            = round(100 * N_species / n_species_raw, 1),
    .after = N_species
  )

# --- Species per realm and use ------------------------------------------------

pairs_status <- raw_occ %>%
  filter(is_named, has_realm) %>%
  select(Species, Realm, all_of(USAGES_ALL)) %>%
  distinct() %>%
  left_join(analysis_set %>% distinct(Species, Realm) %>% mutate(retained = TRUE),
            by = c("Species", "Realm")) %>%
  mutate(retained = replace_na(retained, FALSE))

use_realm_long <- purrr::map_dfr(c(POOL_LABEL, USAGES_ALL), function(u) {
  sub <- if (u == POOL_LABEL) pairs_status else pairs_status %>% filter(.data[[u]] == 1L)

  bind_rows(sub, sub %>% mutate(Realm = "Global")) %>%
    group_by(Realm) %>%
    summarise(N_original = n_distinct(Species), N_retained = n_distinct(Species[retained]),
              .groups = "drop") %>%
    mutate(Usage = u, .before = 1)
}) %>%
  mutate(
    N_excluded           = N_original - N_retained,
    Pct_of_original_cell = round(100 * N_retained / N_original, 1),
    Usage = factor(Usage, levels = c(POOL_LABEL, USAGES_ALL)),
    Realm = factor(Realm, levels = c(REALMS, "Global"))
  ) %>%
  arrange(Usage, Realm)

use_realm_n <- to_wide(use_realm_long, "N_retained")

# --- Exclusion reasons --------------------------------------------------------

exclusion_reasons <- raw_occ %>%
  filter(is_named, has_realm) %>%
  group_by(Species, Realm) %>%
  summarise(
    any_traits        = any(has_traits),
    any_native        = any(is_native),
    any_native_extant = any(is_native & is_extant),
    .groups = "drop"
  ) %>%
  mutate(Reason = case_when(
    !any_traits        ~ "Incomplete morphological traits",
    !any_native        ~ "Non-native occurrences only",
    !any_native_extant ~ "Extinct",
    TRUE               ~ "Retained"
  )) %>%
  filter(Reason != "Retained") %>%
  count(Realm, Reason) %>%
  pivot_wider(names_from = Reason, values_from = n, values_fill = 0L) %>%
  mutate(Realm = factor(Realm, levels = REALMS)) %>%
  arrange(Realm) %>%
  mutate(Total_excluded = rowSums(across(where(is.numeric))))

# --- Coverage of use information ----------------------------------------------

n_sp <- function(keep) n_distinct(raw_occ$Species[raw_occ$is_named & keep])

use_coverage <- tribble(
  ~Quantity,                                                   ~Value,
  "Species in the raw database",                               n_species_raw,
  "Species with human-use information available",              n_sp(raw_occ$has_use_info),
  "Species without human-use information (counted as unused)", n_sp(!raw_occ$has_use_info),
  "Species in the final analysis set",                         n_distinct(analysis_set$Species),
  "Species in the analysis set with at least one use",         n_distinct(analysis_set$Species[analysis_set$`All uses` == 1L]),
  "Species excluded by the whole cascade",                     n_species_raw - n_distinct(analysis_set$Species),
  "Species excluded only for the lack of a realm",
  n_distinct(setdiff(raw_occ$Species[with(raw_occ, is_named & has_traits & is_native & is_extant & !has_realm)],
                     analysis_set$Species))
) %>%
  mutate(Value = as.integer(Value), Pct_of_original = round(100 * Value / n_species_raw, 1))

print(filtering_cascade, n = Inf)
print(use_realm_n, n = Inf, width = Inf)
print(exclusion_reasons, n = Inf, width = Inf)
print(use_coverage, n = Inf)

# --- Save ---------------------------------------------------------------------

dir.create("output", showWarnings = FALSE)

write_csv(realm_summary,     "output/Table_realm_summary.csv")
write_csv(filtering_cascade, "output/Table_data_filtering_cascade.csv")
write_csv(exclusion_reasons, "output/Table_data_exclusion_reasons.csv")
write_csv(use_realm_n,       "output/Table_data_species_by_realm_usage.csv")
write_csv(use_realm_long,    "output/data_species_by_realm_usage_long.csv")
write_csv(use_coverage,      "output/data_use_coverage.csv")

# --- Session ------------------------------------------------------------------

sessionInfo()
