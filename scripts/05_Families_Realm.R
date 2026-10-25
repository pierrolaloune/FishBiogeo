# --- 05_Families_Realm --------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Traits   <- readRDS("dataPrepared/FishMORPH_Traits.rds")
phylopic_manifest  <- read.csv("dataPrepared/phylopic_manifest.csv", stringsAsFactors = FALSE)

## --- (a) Parameters ----------------------------------------------------------

realm_order <- c("Neotropic", "Afrotropic", "Indo-Malay", "Australasia", "Nearctic", "Palearctic")
min_sp      <- 10    # families kept: >= 10 used species in the realm ...
min_pct     <- 3     # ... and > 3% of the used species of the realm
n_null      <- 999

# Families removed from a realm on expert advice (not a main used family there)
expert_exclusions <- tribble(
  ~Realm,       ~Family,
  "Palearctic", "Gobiidae"
)
seed_null   <- 123

sil_cache   <- "dataPrepared/phylopic_silhouettes.rds"

crs_map     <- "+proj=robin +lon_0=0 +datum=WGS84 +units=m +no_defs"
realms_file <- "dataPrepared/realms_dissolved.rds"
map_lon     <- c(-140, 171)   # map extent (longitudes at the equator): empty Pacific cropped
map_lat     <- c(-57, 82)

FIG_WIDTH_MM <- 183
MARGIN_MM    <- 2
MAP_ALPHA    <- 0.3   # the map is illustrative: faded behind the panels

TITLE_PT <- 8
TEXT_PT  <- 6
TICK_PT  <- 5

# Positions within a panel, in mm
BAR_POS <- list(
  header_h  = 4.5,
  pad       = 1,
  row_h     = 4.5,   # height of one family row
  sil_w     = 8,
  sil_h     = 3.6,
  label_x   = 10,
  bar_x     = 30,
  bar_max   = 26,    # length of the longest bar
  bar_h     = 2,
  value_gap = 0.8,
  value_w   = 13
)

# Top-left corner of each panel, in mm from the bottom-left corner of the map
panel_pos <- tribble(
  ~Realm,        ~left,  ~top,
  "Nearctic",      4,     84,
  "Palearctic",   76,     85,
  "Indo-Malay",  125,     58,
  "Neotropic",     8,     48,
  "Afrotropic",   66,     43,
  "Australasia", 128,     20
)

## --- (b) Filter --------------------------------------------------------------

GloBasinFish_filtered <- GloBasinFish_clean %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    !is.na(Ecoregion), Ecoregion != "",
    !is.na(Species), Species != ""
  )

species_realm_all <- GloBasinFish_filtered %>%
  filter(Ecoregion %in% realm_order) %>%
  mutate(
    n_uses = Fisheries + Aquaculture + Aquarium + game_fish,
    used   = coalesce(n_uses > 0 | all_uses == 1, FALSE)
  ) %>%
  distinct(Species, Realm = Ecoregion, used) %>%
  mutate(Species_dot = str_replace_all(Species, "[[:space:]]+", ".")) %>%
  left_join(
    FishMorph_Traits %>%
      transmute(Genus.species, Order = as.character(Order), Family = as.character(Family)),
    by = c("Species_dot" = "Genus.species")
  )

species_realm_used <- species_realm_all %>%
  filter(used) %>%
  select(-used)

# --- Top families per realm ---------------------------------------------------

top_families <- top_families_by_realm(species_realm_used, min_sp = min_sp, min_pct = min_pct) %>%
  anti_join(expert_exclusions, by = c("Realm", "Family")) %>%
  group_by(Realm) %>%
  mutate(rank = rank(rank, ties.method = "first")) %>%
  ungroup() %>%
  left_join(phylopic_manifest %>% select(Family, level, taxon_used), by = "Family") %>%
  mutate(Realm = factor(Realm, levels = realm_order)) %>%
  arrange(Realm, rank, Family)

missing_fam <- setdiff(top_families$Family, phylopic_manifest$Family)
if (length(missing_fam) > 0L) {
  stop("Add these families to dataPrepared/phylopic_manifest.csv: ",
       paste(missing_fam, collapse = ", "))
}

# --- Endemic families per realm -----------------------------------------------

## --- (a) Observed ------------------------------------------------------------

endemic_families <- bind_rows(
  endemic_families_by_realm(species_realm_used, realm_order) %>% mutate(Pool = "Used"),
  endemic_families_by_realm(species_realm_all,  realm_order) %>% mutate(Pool = "All")
)

endemic_families_table <- endemic_families %>%
  pivot_wider(
    id_cols     = Realm,
    names_from  = Pool,
    values_from = c(n_families, n_endemic, pct_endemic),
    names_glue  = "{Pool}_{.value}"
  ) %>%
  transmute(
    Realm                        = as.character(Realm),
    `n families (used)`          = Used_n_families,
    `n endemic (used)`           = Used_n_endemic,
    `% endemic (used)`           = round(Used_pct_endemic, 1),
    `n families (used + unused)` = All_n_families,
    `n endemic (used + unused)`  = All_n_endemic,
    `% endemic (used + unused)`  = round(All_pct_endemic, 1),
    `Difference (pp)`            = round(Used_pct_endemic - All_pct_endemic, 1)
  )

## --- (b) Null model ----------------------------------------------------------

n_used_sp <- species_realm_used %>%
  filter(!is.na(Family), Family != "") %>%
  distinct(Species) %>%
  nrow()

endemic_null <- null_endemic_families(species_realm_all, n_used_sp, realm_order,
                                      n_null = n_null, seed = seed_null)

endemic_null_stats <- endemic_families %>%
  filter(Pool == "Used") %>%
  select(Realm, pct_endemic) %>%
  left_join(
    endemic_null %>% group_by(Realm) %>% summarise(rand = list(pct_endemic), .groups = "drop"),
    by = "Realm"
  ) %>%
  mutate(stats = purrr::map2(pct_endemic, rand, perm_stats)) %>%
  select(Realm, stats) %>%
  unnest(stats) %>%
  # BH family: the six realms, "All realms" apart
  group_by(fdr_family = Realm == "All realms") %>%
  mutate(Padj = null_padj(Pval)) %>%
  ungroup() %>%
  select(-fdr_family)

endemic_families_table <- endemic_families_table %>%
  left_join(
    endemic_null_stats %>%
      transmute(
        Realm                  = as.character(Realm),
        `Null mean % endemic`  = round(MeanRd, 1),
        `Null 95% CI`          = sprintf("%.1f - %.1f", CI025Rd, CI975Rd),
        SES                    = round(SES, 2),
        P                      = signif(Pval, 3),
        `P (BH)`               = signif(Padj, 3)
      ),
    by = "Realm"
  )

print(as.data.frame(endemic_families_table), row.names = FALSE)

# --- Figure -------------------------------------------------------------------

## --- (a) Silhouettes ---------------------------------------------------------

sil_img <- fetch_phylopic_cache(phylopic_manifest, sil_cache)

sil_grobs <- purrr::map2(
  phylopic_manifest$uuid, phylopic_manifest$flip,
  ~ silhouette_grob(sil_img[[.x]], flip = .y, col = "grey30")
) %>%
  setNames(phylopic_manifest$Family)

phylopic_credits <- phylopic_manifest %>%
  filter(Family %in% top_families$Family) %>%
  mutate(url = paste0("https://www.phylopic.org/images/", uuid)) %>%
  select(Family, level, taxon_used, attribution, license, url)

## --- (b) Realm polygons ------------------------------------------------------

if (file.exists(realms_file)) {
  realms_sf <- readRDS(realms_file)
} else {
  realms_sf <- build_realms_from_countries()
}

realms_sf <- realms_sf %>%
  mutate(Realm = factor(Realm, levels = names(eco_palette))) %>%
  st_transform(crs_map)

land_sf <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(continent != "Antarctica") %>%
  st_transform(crs_map)

coast_sf <- ne_coastline(scale = "medium", returnclass = "sf") %>%
  st_crop(xmin = -180, xmax = 180, ymin = -60, ymax = 90) %>%
  st_transform(crs_map) %>%
  filter(as.numeric(st_length(.)) > 3e5)

## --- (c) Layout --------------------------------------------------------------

# The map fills the figure; panels are laid over their realm, each sized to its content
edge_xy <- st_sfc(st_point(c(map_lon[1], 0)), st_point(c(map_lon[2], 0)),
                  st_point(c(0, map_lat[1])), st_point(c(0, map_lat[2])), crs = 4326) %>%
  st_transform(crs_map) %>%
  st_coordinates()

x_lim <- c(edge_xy[1, 1], edge_xy[2, 1])
y_lim <- c(edge_xy[3, 2], edge_xy[4, 2])

content_w_mm <- FIG_WIDTH_MM - 2 * MARGIN_MM
content_h_mm <- content_w_mm * diff(y_lim) / diff(x_lim)

x_max <- max(top_families$pct_sp)

panel_pos <- panel_pos %>%
  left_join(
    top_families %>%
      group_by(Realm = as.character(Realm)) %>%
      group_modify(~ realm_family_panel_size(.x, x_max, BAR_POS)) %>%
      ungroup(),
    by = "Realm"
  )

## --- (d) Map with overlaid panels --------------------------------------------

p_map <- ggplot() +
  geom_sf(data = land_sf, fill = "grey95", color = NA) +
  geom_sf(data = realms_sf, aes(fill = Realm), color = NA, alpha = MAP_ALPHA) +
  geom_sf(data = coast_sf, color = "grey70", linewidth = 0.1) +
  scale_fill_manual(values = eco_palette, guide = "none") +
  coord_sf(crs = crs_map, xlim = x_lim, ylim = y_lim, expand = FALSE, datum = NA) +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin     = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm")
  )

fig <- p_map
for (i in seq_len(nrow(panel_pos))) {
  p <- panel_pos[i, ]

  fig <- fig +
    inset_element(
      plot_realm_family_bars(
        top_families %>% filter(Realm == p$Realm), p$Realm, eco_palette[[p$Realm]], sil_grobs,
        x_max, BAR_POS, TITLE_PT, TEXT_PT, TICK_PT
      ),
      left   = p$left / content_w_mm,
      right  = (p$left + p$panel_w) / content_w_mm,
      bottom = (p$top - p$panel_h) / content_h_mm,
      top    = p$top / content_h_mm,
      align_to = "panel"
    )
}

FIG_HEIGHT_MM <- content_h_mm + 2 * MARGIN_MM

# --- Save ---------------------------------------------------------------------

write.csv(top_families, "output/top_families_by_realm.csv", row.names = FALSE)
write.csv(phylopic_credits, "output/phylopic_credits.csv", row.names = FALSE)

readr::write_csv(endemic_families_table,
                 "output/Supplementary_Table_Endemic_Families_byRealm.csv", na = "")
saveRDS(endemic_families_table, "output/Supplementary_Table_Endemic_Families_byRealm.rds")

out_dir <- "figures/Fig4"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "Families_by_realm.pdf"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", bg = "white")
ggsave(file.path(out_dir, "Families_by_realm.png"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", dpi = 300, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()