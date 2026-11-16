# --- 13_Body_Size -------------------------------------------------------------

# Maximum body length and mass of the used species against all native species
# of their realm, in standard deviation units: z = (mean used - mean pool) / SD pool.

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()

## --- (a) Parameters ----------------------------------------------------------

USAGES_ALL  <- c("All uses", USAGES)
SIZE_TRAITS <- c("Maximum body length" = "svl", "Maximum body mass" = "bm")

# --- Body size: used vs regional pool -----------------------------------------

body_size_z <- bind_rows(
  species_realm %>% distinct(Species, .keep_all = TRUE) %>% mutate(Realm = "World"),
  species_realm
) %>%
  select(Realm, Species, all_of(unname(SIZE_TRAITS)), all_of(USAGES_ALL)) %>%
  pivot_longer(all_of(unname(SIZE_TRAITS)), names_to = "trait_col", values_to = "value") %>%
  pivot_longer(all_of(USAGES_ALL), names_to = "Usage", values_to = "used") %>%
  group_by(trait_col, Realm, Usage) %>%
  summarise(
    n_pool  = n(),
    mu_pool = mean(value),
    sd_pool = sd(value),
    n_used  = sum(used == 1),
    mu_used = mean(value[used == 1]),
    z       = (mu_used - mu_pool) / sd_pool,
    .groups = "drop"
  ) %>%
  mutate(
    Trait = factor(names(SIZE_TRAITS)[match(trait_col, SIZE_TRAITS)], levels = names(SIZE_TRAITS)),
    Usage = factor(Usage, levels = USAGES_ALL),
    Realm = factor(Realm, levels = c("World", REALMS))
  ) %>%
  select(Trait, Usage, Realm, n_pool, n_used, mu_pool, sd_pool, mu_used, z) %>%
  arrange(Trait, Usage, Realm)

# Mean and range of z across the six realms
body_size_summary <- body_size_z %>%
  filter(Realm != "World") %>%
  group_by(Trait, Usage) %>%
  summarise(z_mean = mean(z), z_min = min(z), z_max = max(z), .groups = "drop") %>%
  left_join(body_size_z %>% filter(Realm == "World") %>% select(Trait, Usage, z_world = z),
            by = c("Trait", "Usage"))

print(body_size_summary, n = Inf)

# Realm x use table of z for the maximum body mass
body_mass_z_wide <- body_size_z %>%
  filter(Trait == "Maximum body mass") %>%
  select(Realm, Usage, z) %>%
  pivot_wider(names_from = Usage, values_from = z)

# --- Save ---------------------------------------------------------------------

write_csv(body_size_z,       "output/body_size_z.csv", na = "")
write_csv(body_size_summary, "output/body_size_z_summary.csv", na = "")
write_csv(body_mass_z_wide,  "output/body_mass_z_wide.csv", na = "")

# --- Session ------------------------------------------------------------------

sessionInfo()
