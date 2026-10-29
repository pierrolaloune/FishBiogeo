# --- 15_Species_Table ---------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

GloBasinFish <- read.csv(
  "dataPrepared/GloBasinFish.csv",
  sep = ";",
  header = TRUE
)

TraitFishImputed <- read.table(
  file = "dataPrepared/TraitFishImputed.txt",
  header = TRUE,
  sep = "",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

pca_trait <- readRDS("dataPrepared/pca_trait.rds")

## --- (a) Parameters ----------------------------------------------------------

target_traits <- c("es", "ep", "ms", "mp", "elo", "wid",
                   "pp", "ps", "cs", "svl", "bm")

realm_order <- c("Neotropic", "Afrotropic", "Indo-Malay", "Australasia",
                 "Nearctic", "Palearctic")

use_cols   <- c("Fisheries", "Aquaculture", "Aquarium", "game_fish", "all_uses")
use_labels <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish", "All uses")

POOL_LABEL <- "All species"

## --- (b) Raw occurrences -----------------------------------------------------

raw_occ <- GloBasinFish %>%
  transmute(
    Basin          = X1.Basin.Name,
    Native_Exotic  = X3.Native.Exotic.Status,
    Species        = str_squish(str_replace_all(X6.Fishbase.Valid.Species.Name, "\\.", " ")),
    Status_extinct = Status.ext,
    Ecoregion      = Ecoregion
  ) %>%
  mutate(
    sp_key = str_to_lower(Species),
    Realm = if_else(Ecoregion == "Australasia" | Ecoregion == "Oceania",
                    "Australasia", Ecoregion),
    Realm = if_else(is.na(Realm) | Realm == "", NA_character_, Realm),
    is_named   = !is.na(Species) & Species != "",
    is_native  = str_to_lower(str_squish(Native_Exotic)) == "native",
    is_extant  = Status_extinct == "null",
    has_realm  = !is.na(Realm)
  )

## --- (c) Trait completeness --------------------------------------------------

traits_tbl <- TraitFishImputed %>%
  as.data.frame() %>%
  rownames_to_column(var = "Species") %>%
  mutate(sp_key = str_to_lower(str_squish(Species)))

trait_complete_keys <- traits_tbl %>%
  tidyr::drop_na(all_of(target_traits)) %>%
  pull(sp_key) %>%
  unique()

raw_occ <- raw_occ %>%
  mutate(has_traits = sp_key %in% trait_complete_keys)

## --- (d) Human uses ----------------------------------------------------------

uses_tbl <- pca_trait$uses %>%
  as.data.frame() %>%
  rownames_to_column(var = "Species") %>%
  rename(game_fish = `Game fish`, all_uses = `All uses`) %>%
  mutate(
    sp_key = str_to_lower(str_squish(Species)),
    across(all_of(use_cols), ~ as.integer(.x))
  ) %>%
  select(sp_key, all_of(use_cols)) %>%
  distinct(sp_key, .keep_all = TRUE)

raw_occ <- raw_occ %>%
  left_join(uses_tbl, by = "sp_key") %>%
  mutate(has_use_info = sp_key %in% uses_tbl$sp_key) %>%
  mutate(across(all_of(use_cols), ~ tidyr::replace_na(.x, 0L)))

# --- Filtering cascade --------------------------------------------------------

cascade_keep <- list(
  "None (raw database)"           = rep(TRUE, nrow(raw_occ)),
  "Valid species name"            = raw_occ$is_named,
  "Complete morphological traits" = raw_occ$is_named & raw_occ$has_traits,
  "Native occurrences only"       = raw_occ$is_named & raw_occ$has_traits &
                                    raw_occ$is_native,
  "Extant species only"           = raw_occ$is_named & raw_occ$has_traits &
                                    raw_occ$is_native & raw_occ$is_extant,
  "Realm assigned"                = raw_occ$is_named & raw_occ$has_traits &
                                    raw_occ$is_native & raw_occ$is_extant &
                                    raw_occ$has_realm
)

n_species_raw <- n_distinct(raw_occ$Species[raw_occ$is_named])

filtering_cascade <- tibble::tibble(
  Step          = seq_along(cascade_keep) - 1L,
  Filter_added  = names(cascade_keep),
  N_records     = purrr::map_int(cascade_keep, sum),
  N_species     = purrr::map_int(
    cascade_keep,
    ~ n_distinct(raw_occ$Species[.x & raw_occ$is_named])
  ),
  N_species_realm = purrr::map_int(cascade_keep, function(k) {
    raw_occ %>%
      filter(k, is_named, has_realm) %>%
      distinct(Species, Realm) %>%
      nrow()
  })
) %>%
  mutate(
    N_species_excluded_at_step = dplyr::lag(N_species) - N_species,
    N_species_excluded_cumul   = n_species_raw - N_species,
    Pct_of_original            = round(100 * N_species / n_species_raw, 1)
  ) %>%
  relocate(N_species_excluded_at_step, N_species_excluded_cumul,
           Pct_of_original, N_species_realm, .after = N_species)

# --- Species x realm pairs ----------------------------------------------------

pairs_original <- raw_occ %>%
  filter(is_named, has_realm) %>%
  distinct(Species, Realm, !!!rlang::syms(use_cols))

analysis_set <- raw_occ %>%
  filter(is_named, has_traits, is_native, is_extant, has_realm)

pairs_retained <- analysis_set %>%
  distinct(Species, Realm)

pairs_status <- pairs_original %>%
  left_join(pairs_retained %>% mutate(retained = TRUE),
            by = c("Species", "Realm")) %>%
  mutate(retained = tidyr::replace_na(retained, FALSE))

# --- Use x realm table --------------------------------------------------------

use_lookup <- tibble::tibble(
  Usage   = c(POOL_LABEL, use_labels),
  use_col = c(POOL_LABEL, use_cols)
)

use_realm_long <- purrr::pmap_dfr(use_lookup, function(Usage, use_col) {
  sub <- count_cell(pairs_status, use_col, POOL_LABEL)

  per_realm <- sub %>%
    group_by(Realm) %>%
    summarise(
      N_original = n_distinct(Species),
      N_retained = n_distinct(Species[retained]),
      .groups = "drop"
    )

  global <- tibble::tibble(
    Realm      = "Global",
    N_original = n_distinct(sub$Species),
    N_retained = n_distinct(sub$Species[sub$retained])
  )

  bind_rows(per_realm, global) %>%
    mutate(Usage = Usage, .before = 1)
})

realm_pool_original <- pairs_status %>%
  group_by(Realm) %>%
  summarise(Pool_original = n_distinct(Species), .groups = "drop") %>%
  bind_rows(tibble::tibble(Realm = "Global",
                           Pool_original = n_distinct(pairs_status$Species)))

use_realm_long <- use_realm_long %>%
  left_join(realm_pool_original, by = "Realm") %>%
  mutate(
    N_excluded            = N_original - N_retained,
    Pct_of_original_cell  = round(100 * N_retained / N_original, 1),
    Pct_of_original_realm = round(100 * N_retained / Pool_original, 1),
    Pct_of_original_total = round(100 * N_retained / n_species_raw, 1),
    Usage = factor(Usage, levels = c(POOL_LABEL, use_labels)),
    Realm = factor(Realm, levels = c(realm_order, "Global"))
  ) %>%
  arrange(Usage, Realm) %>%
  select(Usage, Realm, N_original, N_retained, N_excluded,
         Pct_of_original_cell, Pct_of_original_realm, Pct_of_original_total,
         Pool_original)

use_realm_n        <- to_wide(use_realm_long, "N_retained")
use_realm_pct      <- to_wide(use_realm_long, "Pct_of_original_cell")
use_realm_excluded <- to_wide(use_realm_long, "N_excluded")

# --- Exclusion reasons --------------------------------------------------------

pair_reason <- raw_occ %>%
  filter(is_named, has_realm) %>%
  group_by(Species, Realm) %>%
  summarise(
    any_traits        = any(has_traits),
    any_native        = any(is_native),
    any_native_extant = any(is_native & is_extant),
    .groups = "drop"
  ) %>%
  mutate(
    Reason = case_when(
      !any_traits        ~ "Incomplete morphological traits",
      !any_native        ~ "Non-native occurrences only",
      !any_native_extant ~ "Extinct",
      TRUE               ~ "Retained"
    )
  )

n_species_no_realm <- raw_occ %>%
  filter(is_named, has_traits, is_native, is_extant, !has_realm) %>%
  filter(!Species %in% analysis_set$Species) %>%
  summarise(n = n_distinct(Species)) %>%
  pull(n)

exclusion_reasons <- pair_reason %>%
  filter(Reason != "Retained") %>%
  count(Realm, Reason, name = "N_species_realm_pairs") %>%
  tidyr::pivot_wider(names_from = Reason, values_from = N_species_realm_pairs,
                     values_fill = 0L) %>%
  mutate(Realm = factor(Realm, levels = realm_order)) %>%
  arrange(Realm) %>%
  mutate(Total_excluded = rowSums(across(where(is.numeric))))

# --- Coverage of use information ----------------------------------------------

use_coverage <- tibble::tribble(
  ~Quantity, ~Value,
  "Species in the raw database",
  n_species_raw,
  "Species with human-use information available",
  n_distinct(raw_occ$Species[raw_occ$is_named & raw_occ$has_use_info]),
  "Species without human-use information (counted as unused)",
  n_distinct(raw_occ$Species[raw_occ$is_named & !raw_occ$has_use_info]),
  "Species in the final analysis set",
  n_distinct(analysis_set$Species),
  "Species in the analysis set with at least one use",
  n_distinct(analysis_set$Species[analysis_set$all_uses == 1L]),
  "Species excluded by the whole cascade",
  n_species_raw - n_distinct(analysis_set$Species),
  "Species excluded only for the lack of a realm",
  as.integer(n_species_no_realm)
) %>%
  mutate(
    Value = as.integer(Value),
    Pct_of_original = round(100 * Value / n_species_raw, 1)
  )

print(filtering_cascade, n = Inf)
print(use_realm_n, n = Inf, width = Inf)
print(use_realm_pct, n = Inf, width = Inf)
print(use_realm_excluded, n = Inf, width = Inf)
print(exclusion_reasons, n = Inf, width = Inf)
print(use_coverage, n = Inf)

# --- Save ---------------------------------------------------------------------

dir.create("output", showWarnings = FALSE, recursive = TRUE)

write.csv(filtering_cascade,  "output/Table_S03_filtering_cascade.csv",  row.names = FALSE)
write.csv(use_realm_long,     "output/Table_S03_use_realm_long.csv",     row.names = FALSE)
write.csv(use_realm_n,        "output/Table_S03_use_realm_n.csv",        row.names = FALSE)
write.csv(use_realm_pct,      "output/Table_S03_use_realm_pct.csv",      row.names = FALSE)
write.csv(use_realm_excluded, "output/Table_S03_use_realm_excluded.csv", row.names = FALSE)
write.csv(exclusion_reasons,  "output/Table_S03_exclusion_reasons.csv",  row.names = FALSE)
write.csv(use_coverage,       "output/Table_S03_use_coverage.csv",       row.names = FALSE)

# --- Session ------------------------------------------------------------------

sessionInfo()
