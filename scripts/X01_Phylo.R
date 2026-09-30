# --- X01_Phylo ----------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Phylo    <- readRDS("dataPrepared/FishMORPH_Phylogeny.rds")
FishMorph_Traits   <- readRDS("dataPrepared/FishMORPH_Traits.rds")

## --- (a) Parameters ----------------------------------------------------------

realm_order   <- c("Neotropic", "Afrotropic", "Indo-Malay", "Australasia", "Nearctic", "Palearctic")
use_cols      <- c("Fisheries", "Aquaculture", "Aquarium", "game_fish", "all_uses")
use_labels    <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish", "All uses")
usage_col_map <- setNames(c("Fisheries", "Aquaculture", "Aquarium", "Game_fish", "All_uses"), use_labels)

eco_palette <- eco_palette[realm_order]

min_group_n <- 5

## --- (b) Filter --------------------------------------------------------------

GloBasinFish_filtered <- GloBasinFish_clean %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    !is.na(Ecoregion), Ecoregion != "",
    !is.na(Species), Species != ""
  )

species_realm_long <- GloBasinFish_filtered %>%
  distinct(Species, Ecoregion) %>%
  filter(Ecoregion %in% realm_order) %>%
  rename(Realm = Ecoregion)

species_realm_dot <- species_realm_long %>%
  mutate(Species_dot = str_replace_all(Species, "[[:space:]]+", ".")) %>%
  distinct(Species_dot, Realm)

species_primary_realm <- GloBasinFish_filtered %>%
  filter(Ecoregion %in% realm_order) %>%
  count(Species, Ecoregion, name = "n") %>%
  group_by(Species) %>%
  slice_max(order_by = n, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(Species, PrimaryRealm = Ecoregion)

sp_uses <- GloBasinFish_filtered %>%
  distinct(across(c(Species, all_of(use_cols))))

species_master <- species_primary_realm %>%
  inner_join(sp_uses, by = "Species") %>%
  rename(Game_fish = game_fish, All_uses = all_uses) %>%
  mutate(n_uses = Fisheries + Aquaculture + Aquarium + Game_fish) %>%
  filter(n_uses > 0 | All_uses == 1) %>%
  mutate(Species_dot = str_replace_all(Species, "[[:space:]]+", ".")) %>%
  left_join(
    FishMorph_Traits %>% select(Genus.species, Order, Family),
    by = c("Species_dot" = "Genus.species")
  ) %>%
  mutate(PrimaryRealm = factor(PrimaryRealm, levels = realm_order)) %>%
  arrange(PrimaryRealm, Family, Species) %>%
  relocate(Species, Species_dot, PrimaryRealm, Order, Family,
           Fisheries, Aquaculture, Aquarium, Game_fish, All_uses, n_uses)

# --- Top-10 families per use --------------------------------------------------

family_usage_top10 <- purrr::map2_dfr(
  usage_col_map, names(usage_col_map),
  ~ build_family_usage_table(species_master, species_realm_long, realm_order, .x, .y)
)

family_usage_top10_list <- split(family_usage_top10, family_usage_top10$Usage)
print(family_usage_top10_list[["Aquarium"]], n = 100)

# --- Figure -------------------------------------------------------------------

use_trees_data <- purrr::map(usage_col_map, build_use_tree_data,
                             species_master = species_master,
                             species_realm_dot = species_realm_dot,
                             phylo = FishMorph_Phylo,
                             realm_order = realm_order)
names(use_trees_data) <- use_labels

tree_plots <- list()
for (usage_label in use_labels) {
  use_data <- use_trees_data[[usage_label]]
  if (is.null(use_data)) next
  tree_plots[[usage_label]] <- build_tree_gg(use_data, realm_order, eco_palette,
                                             min_n = min_group_n, grp_col = "Family")
}

print(tree_plots[["Fisheries"]])

# --- Save ---------------------------------------------------------------------

write.csv(family_usage_top10, "output/family_usage_top10.csv")

# --- Session ------------------------------------------------------------------

sessionInfo()
