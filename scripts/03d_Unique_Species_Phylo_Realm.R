# --- 03d_Unique_Species_Phylo_Realm -------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Traits   <- readRDS("dataPrepared/FishMORPH_Traits.rds")
phylopic_manifest  <- read.csv("dataPrepared/phylopic_manifest.csv", stringsAsFactors = FALSE)

## --- (a) Parameters ----------------------------------------------------------

realm_order   <- c("Neotropic", "Afrotropic", "Indo-Malay", "Australasia", "Nearctic", "Palearctic")
use_cols      <- c("Fisheries", "Aquaculture", "Aquarium", "game_fish", "all_uses")
use_labels    <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish", "All uses")
usage_col_map <- setNames(c("Fisheries", "Aquaculture", "Aquarium", "Game_fish", "All_uses"), use_labels)

eco_palette <- eco_palette[realm_order]

category_order         <- c("endemic", "near-endemic", "restricted", "widespread", "cosmopolitan")
species_category_order <- c("endemic", "restricted", "widespread", "cosmopolitan")

fig_uses  <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")
top_n     <- 10
sil_cache <- "dataPrepared/phylopic_silhouettes.rds"

fig_w <- 16
fig_h <- 12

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

# --- Top families per use -----------------------------------------------------

top_families_use <- purrr::map2_dfr(
  usage_col_map[fig_uses], fig_uses,
  ~ build_family_usage_table(species_master, species_realm_long, realm_order, .x, .y, top_n = top_n)
)

missing_fam <- setdiff(top_families_use$Family, phylopic_manifest$Family)
if (length(missing_fam) > 0L) {
  stop("Add these families to dataPrepared/phylopic_manifest.csv: ",
       paste(missing_fam, collapse = ", "))
}

# --- Figure -------------------------------------------------------------------

## --- (a) Silhouettes ---------------------------------------------------------

sil_img <- fetch_phylopic_cache(phylopic_manifest, sil_cache)

sil_grobs <- purrr::map2(
  phylopic_manifest$uuid, phylopic_manifest$flip,
  ~ silhouette_grob(sil_img[[.x]], flip = .y, col = "black", just = "left")
) %>%
  setNames(phylopic_manifest$Family)

phylopic_credits <- phylopic_manifest %>%
  filter(Family %in% top_families_use$Family) %>%
  mutate(url = paste0("https://www.phylopic.org/images/", uuid)) %>%
  select(Family, level, taxon_used, attribution, license, url)

## --- (b) Families per use ----------------------------------------------------

bar_plots <- purrr::map2(
  setNames(fig_uses, fig_uses), paste0(letters[seq_along(fig_uses)], ") ", fig_uses),
  ~ build_bar_gg(
    species_master %>% filter(.data[[usage_col_map[[.x]]]] == 1),
    species_realm_long, realm_order, eco_palette,
    grp = "Family", top_n = top_n, sil_grobs = sil_grobs
  ) +
    labs(title = .y) +
    theme(
      plot.title          = element_text(face = "bold", size = 18),
      plot.title.position = "plot"
    )
)

## --- (c) Legend --------------------------------------------------------------

last_use <- fig_uses[length(fig_uses)]

bar_plots[[last_use]] <- bar_plots[[last_use]] +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE)) +
  theme(
    legend.position        = "inside",
    legend.position.inside = c(1, 0),
    legend.justification   = c(1, 0),
    legend.title           = element_blank(),
    legend.text            = element_text(size = 9),
    legend.key.size        = unit(3.5, "mm"),
    legend.background      = element_rect(fill = "white", colour = NA)
  )

## --- (d) Composite -----------------------------------------------------------

families_by_use_gg <- wrap_plots(bar_plots, ncol = 2)

print(families_by_use_gg)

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

write.csv(top_families_use, "output/top10_families_by_use.csv", row.names = FALSE)
write.csv(phylopic_credits, "output/phylopic_credits_families_by_use.csv", row.names = FALSE)

out_dir <- "figures/03d_Unique_Species_Phylo_Realm"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "Families_by_use.png"), families_by_use_gg,
       width = fig_w, height = fig_h, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Families_by_use.pdf"), families_by_use_gg,
       width = fig_w, height = fig_h, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
