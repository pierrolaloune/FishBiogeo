# --- 03d_Unique_Species_Phylo_Realm -------------------------------------------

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

category_order         <- c("endemic", "near-endemic", "restricted", "widespread", "cosmopolitan")
species_category_order <- c("endemic", "restricted", "widespread", "cosmopolitan")

category_palette <- c(
  "endemic"      = "#7B2D26",
  "near-endemic" = "#C1502E",
  "restricted"   = "#D9A441",
  "widespread"   = "#4C8577",
  "cosmopolitan" = "#2B5876"
)

min_order_n <- 5

## --- (b) Filter --------------------------------------------------------------

GloBasinFish_filtered <- GloBasinFish_clean %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    !is.na(Ecoregion), Ecoregion != "",
    !is.na(Species), Species != ""
  )

## --- (c) Species x realm membership ------------------------------------------

species_realm_long <- GloBasinFish_filtered %>%
  distinct(Species, Ecoregion) %>%
  filter(Ecoregion %in% realm_order) %>%
  rename(Realm = Ecoregion)

species_realm_dot <- species_realm_long %>%
  mutate(Species_dot = str_replace_all(Species, "[[:space:]]+", ".")) %>%
  distinct(Species_dot, Realm)

## --- (d) Primary realm per species -------------------------------------------

species_primary_realm <- GloBasinFish_filtered %>%
  filter(Ecoregion %in% realm_order) %>%
  count(Species, Ecoregion, name = "n") %>%
  group_by(Species) %>%
  slice_max(order_by = n, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(Species, PrimaryRealm = Ecoregion)

sp_uses <- GloBasinFish_filtered %>%
  distinct(across(c(Species, all_of(use_cols))))

## --- (e) Species master table ------------------------------------------------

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

# --- Species counts per realm x use -------------------------------------------

species_count_by_realm_usage <- purrr::map_dfr(seq_along(use_cols), function(i) {
  col <- use_cols[i]
  lab <- use_labels[i]

  n_use_total <- GloBasinFish_filtered %>%
    distinct(Species, .data[[col]]) %>%
    filter(.data[[col]] == 1) %>%
    nrow()

  purrr::map_dfr(realm_order, function(r) {
    n_sp_r <- GloBasinFish_filtered %>%
      filter(Ecoregion == r, .data[[col]] == 1) %>%
      distinct(Species) %>%
      nrow()

    tibble::tibble(
      Realm               = r,
      Usage               = lab,
      n_sp_realm          = n_sp_r,
      n_sp_global         = n_use_total,
      pct_realm_of_global = round(100 * n_sp_r / n_use_total, 1)
    )
  })
}) %>%
  mutate(Realm = factor(Realm, levels = realm_order), Usage = factor(Usage, levels = use_labels)) %>%
  arrange(Usage, Realm)

# --- Family endemism per use --------------------------------------------------

## --- (a) Families ------------------------------------------------------------

family_endemism <- purrr::map2_dfr(
  usage_col_map, names(usage_col_map),
  ~ classify_family_endemism(species_master, species_realm_long, .x, .y)
) %>%
  mutate(Usage = factor(Usage, levels = use_labels)) %>%
  arrange(Usage, desc(n_species))

endemism_summary <- family_endemism %>%
  mutate(category = factor(category, levels = category_order)) %>%
  group_by(Usage) %>%
  mutate(n_fam_usage = dplyr::n()) %>%
  group_by(Usage, category, .drop = FALSE) %>%
  summarise(
    n_families   = dplyr::n(),
    pct_families = round(100 * dplyr::n() / dplyr::first(n_fam_usage), 1),
    pct_species  = round(sum(pct_of_pool), 1),
    .groups = "drop"
  ) %>%
  arrange(Usage, category)

## --- (b) Species -------------------------------------------------------------

species_endemism <- purrr::map2_dfr(
  usage_col_map, names(usage_col_map),
  ~ classify_species_endemism(species_master, species_realm_long, .x, .y)
) %>%
  mutate(Usage = factor(Usage, levels = use_labels)) %>%
  arrange(Usage, desc(n_realms))

species_endemism_summary <- species_endemism %>%
  mutate(category = factor(category, levels = species_category_order)) %>%
  group_by(Usage, category, .drop = FALSE) %>%
  summarise(n_species = dplyr::n(), .groups = "drop") %>%
  group_by(Usage) %>%
  mutate(pct_of_pool = round(100 * n_species / sum(n_species), 1)) %>%
  ungroup() %>%
  arrange(Usage, category)

## --- (c) Verification --------------------------------------------------------

print(species_endemism_summary, n = 50)

species_endemism_summary %>%
  group_by(Usage) %>%
  summarise(total_pct = round(sum(pct_of_pool), 1), .groups = "drop") %>%
  print(n = 50)

family_endemism %>%
  filter(category == "cosmopolitan") %>%
  arrange(Usage, desc(n_species)) %>%
  select(Usage, Family, Order, n_species, pct_of_pool, dominant_realm, pct_dominant_realm) %>%
  print(n = 50)

family_endemism %>%
  filter(category == "endemic") %>%
  group_by(Usage) %>%
  slice_max(order_by = n_species, n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(Usage, desc(n_species)) %>%
  select(Usage, Family, Order, n_species, dominant_realm) %>%
  print(n = 50)

# --- Figure -------------------------------------------------------------------

## --- (a) Endemism summary ----------------------------------------------------

endemism_bar_df <- species_endemism_summary %>%
  mutate(
    Usage    = factor(Usage, levels = rev(use_labels)),
    category = factor(category, levels = category_order)
  ) %>%
  group_by(Usage) %>%
  arrange(desc(category), .by_group = TRUE) %>%
  mutate(
    x_end = cumsum(pct_of_pool),
    x_mid = x_end - pct_of_pool / 2
  ) %>%
  ungroup()

lab_df <- endemism_bar_df %>% filter(pct_of_pool >= 5)

endemism_summary_gg <- ggplot(endemism_bar_df, aes(x = pct_of_pool, y = Usage, fill = category)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.3) +
  geom_text(
    data = lab_df,
    aes(x = x_mid, label = paste0(round(pct_of_pool), "%")),
    colour = "white", fontface = "bold", size = 3.2
  ) +
  scale_fill_manual(values = category_palette, labels = str_to_sentence,
                    guide = guide_legend(title = NULL, nrow = 1)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.01))) +
  labs(x = "% of species pool", y = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y        = element_text(face = "bold"),
    legend.position    = "bottom"
  )

print(endemism_summary_gg)

## --- (b) Phylogeny and families per use --------------------------------------

use_trees_data <- purrr::map(usage_col_map, build_use_tree_data,
                             species_master = species_master,
                             species_realm_dot = species_realm_dot,
                             phylo = FishMorph_Phylo,
                             realm_order = realm_order)
names(use_trees_data) <- use_labels

tree_plots <- list()
bar_plots  <- list()

for (usage_label in use_labels) {
  use_data <- use_trees_data[[usage_label]]
  if (is.null(use_data)) next

  tree_plots[[usage_label]] <- build_tree_gg(use_data, realm_order, eco_palette,
                                             min_n = min_order_n, grp_col = "Order")

  bar_plots[[usage_label]] <- build_bar_gg(
    species_master %>% filter(.data[[usage_col_map[[usage_label]]]] == 1),
    species_realm_long, realm_order, eco_palette,
    grp = "Family"
  )
}

print(tree_plots[["Fisheries"]])
print(bar_plots[["Fisheries"]])

# --- Save ---------------------------------------------------------------------

saveRDS(species_master, "output/species_by_realm_usage.rds")
write.csv(species_master, "output/species_by_realm_usage.csv", row.names = FALSE)

saveRDS(species_realm_long, "output/species_realm_membership.rds")
write.csv(species_realm_long, "output/species_realm_membership.csv", row.names = FALSE)

saveRDS(species_count_by_realm_usage, "output/species_count_by_realm_usage.rds")
write.csv(species_count_by_realm_usage, "output/species_count_by_realm_usage.csv", row.names = FALSE)

saveRDS(family_endemism, "output/family_endemism.rds")
write.csv(family_endemism, "output/family_endemism.csv", row.names = FALSE)

saveRDS(endemism_summary, "output/endemism_summary.rds")
write.csv(endemism_summary, "output/endemism_summary.csv", row.names = FALSE)

saveRDS(species_endemism, "output/species_endemism.rds")
write.csv(species_endemism, "output/species_endemism.csv", row.names = FALSE)

saveRDS(species_endemism_summary, "output/species_endemism_summary.rds")
write.csv(species_endemism_summary, "output/species_endemism_summary.csv", row.names = FALSE)

out_dir <- "figures/03d_Unique_Species_Phylo_Realm"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "Endemism_summary_bars.png"), endemism_summary_gg,
       width = 9, height = 5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Endemism_summary_bars.pdf"), endemism_summary_gg,
       width = 9, height = 5, bg = "white")

for (usage_label in names(tree_plots)) {
  u_id <- gsub("[^A-Za-z0-9]+", "_", usage_label)

  ggsave(file.path(out_dir, paste0("Phylo_species_by_use_", u_id, ".png")),
         tree_plots[[usage_label]], width = 10, height = 11, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0("Phylo_species_by_use_", u_id, ".pdf")),
         tree_plots[[usage_label]], width = 10, height = 11, bg = "white")

  ggsave(file.path(out_dir, paste0("Barplot_Families_by_use_", u_id, ".png")),
         bar_plots[[usage_label]], width = 9, height = 7, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0("Barplot_Families_by_use_", u_id, ".pdf")),
         bar_plots[[usage_label]], width = 9, height = 7, bg = "white")
}

# --- Session ------------------------------------------------------------------

sessionInfo()
