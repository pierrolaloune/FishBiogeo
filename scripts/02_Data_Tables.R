# --- 02_Data_Tables -----------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

occurrences <- read.csv("dataPrepared/GloBasinFish.csv", sep = ";", header = TRUE)

traits <- read.table("dataPrepared/TraitFishImputed.txt", header = TRUE, sep = "",
                     stringsAsFactors = FALSE, check.names = FALSE)

pca_trait <- readRDS("dataPrepared/pca_trait.rds")

## --- Parameters --------------------------------------------------------------

TRAITS      <- c("es", "ep", "ms", "mp", "elo", "wid", "pp", "ps", "cs", "svl", "bm")
USAGES_ALL  <- c(USAGES, "All uses")
POOL_LABEL  <- "All species"

## --- Raw occurrences ---------------------------------------------------------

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
  mutate(across(all_of(USAGES_ALL), ~ replace_na(.x, 0L)))

analysis_set <- raw_occ %>%
  filter(is_named, has_traits, is_native, is_extant, has_realm)

# --- Basins and species per realm ---------------------------------------------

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
    summarise(N_retained = n_distinct(Species[retained]), .groups = "drop") %>%
    mutate(Usage = u, .before = 1)
}) %>%
  mutate(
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

print(exclusion_reasons, n = Inf, width = Inf)
print(use_realm_n, n = Inf, width = Inf)

# --- Save ---------------------------------------------------------------------

dir.create("output", showWarnings = FALSE)

write_csv(realm_summary,     "output/TableS1_realm_summary.csv")
write_csv(exclusion_reasons, "output/TableS7a_data_exclusion_reasons.csv")
write_csv(use_realm_n,       "output/TableS7b_species_by_realm_usage.csv")

# --- Session ------------------------------------------------------------------

sessionInfo()
