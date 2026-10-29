# --- 14_Body_Size -------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")

## --- (a) Parameters ----------------------------------------------------------

realm_order <- c("Neotropic", "Afrotropic", "Indo-Malay", "Australasia",
                 "Nearctic", "Palearctic")
use_cols    <- c("All uses" = "all_uses", "Fisheries" = "Fisheries",
                 "Aquaculture" = "Aquaculture", "Aquarium" = "Aquarium",
                 "Game fish" = "game_fish")
size_traits <- c("Maximum body length" = "svl", "Maximum body mass" = "bm")

## --- (b) Filter --------------------------------------------------------------

species_realm <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    Ecoregion %in% realm_order
  ) %>%
  distinct(Ecoregion, Species, .keep_all = TRUE) %>%
  select(realm = Ecoregion, Species, all_of(unname(size_traits)),
         all_of(unname(use_cols)))

species_world <- species_realm %>%
  distinct(Species, .keep_all = TRUE) %>%
  mutate(realm = "World")

# --- Body size: used vs regional pool -----------------------------------------

# z = (mean used - mean pool) / SD pool; pool = all native species of the realm
body_size_z <- bind_rows(species_world, species_realm) %>%
  pivot_longer(all_of(unname(size_traits)), names_to = "trait_col", values_to = "value") %>%
  pivot_longer(all_of(unname(use_cols)), names_to = "use_col", values_to = "used") %>%
  group_by(trait_col, realm, use_col) %>%
  summarise(
    n_pool  = n(),
    mu_pool = mean(value),
    sd_pool = sd(value),
    n_used  = sum(used %in% 1),
    mu_used = mean(value[used %in% 1]),
    z       = (mu_used - mu_pool) / sd_pool,
    .groups = "drop"
  ) %>%
  mutate(
    trait = factor(names(size_traits)[match(trait_col, size_traits)], levels = names(size_traits)),
    use   = factor(names(use_cols)[match(use_col, use_cols)], levels = names(use_cols)),
    realm = factor(realm, levels = c("World", realm_order))
  ) %>%
  select(trait, use, realm, n_pool, n_used, mu_pool, sd_pool, mu_used, z) %>%
  arrange(trait, use, realm)

# Mean and range of z across the six realms
body_size_z_summary <- body_size_z %>%
  filter(realm != "World") %>%
  group_by(trait, use) %>%
  summarise(
    z_mean = mean(z),
    z_min  = min(z),
    z_max  = max(z),
    .groups = "drop"
  ) %>%
  left_join(
    body_size_z %>% filter(realm == "World") %>% select(trait, use, z_world = z),
    by = c("trait", "use")
  )

print(body_size_z_summary, n = Inf)

# Realm x use table of z for the maximum body mass
body_size_z_wide <- body_size_z %>%
  filter(trait == "Maximum body mass") %>%
  select(realm, use, z) %>%
  pivot_wider(names_from = use, values_from = z)

print(body_size_z_wide)

# --- Save ---------------------------------------------------------------------

readr::write_csv(body_size_z,         "output/body_size_z_use_realm.csv", na = "")
readr::write_csv(body_size_z_summary, "output/body_size_z_summary.csv", na = "")
readr::write_csv(body_size_z_wide,    "output/body_size_z_bm_wide.csv", na = "")

# --- Session ------------------------------------------------------------------

sessionInfo()
