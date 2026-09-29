# --- 03e_Top10_Families_Realm_Map ---------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Traits   <- readRDS("dataPrepared/FishMORPH_Traits.rds")
phylopic_manifest  <- read.csv("dataPrepared/phylopic_manifest.csv", stringsAsFactors = FALSE)

## --- (a) Parameters ----------------------------------------------------------

realm_order <- c("Neotropic", "Afrotropic", "Indo-Malay", "Australasia", "Nearctic", "Palearctic")
top_n       <- 10
n_null      <- 999
seed_null   <- 123

crs_robin   <- "+proj=robin +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
realms_file <- "dataPrepared/realms_dissolved.rds"
sil_cache   <- "dataPrepared/phylopic_silhouettes.rds"

fig_w   <- 16
strip_h <- 0.25
row_h   <- 0.46
gap_v   <- 0.3
gap_h   <- 0.35
mar     <- 0.15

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

top_families <- top_families_by_realm(species_realm_used, top_n = top_n) %>%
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
  unnest(stats)

endemic_families_table <- endemic_families_table %>%
  left_join(
    endemic_null_stats %>%
      transmute(
        Realm                  = as.character(Realm),
        `Null mean % endemic`  = round(MeanRd, 1),
        `Null 95% CI`          = sprintf("%.1f - %.1f", CI025Rd, CI975Rd),
        SES                    = round(SES, 2),
        P                      = signif(Pval, 3)
      ),
    by = "Realm"
  )

print(as.data.frame(endemic_families_table), row.names = FALSE)

# --- Figure -------------------------------------------------------------------

## --- (a) Silhouettes ---------------------------------------------------------

sil_img <- fetch_phylopic_cache(phylopic_manifest, sil_cache)

sil_grobs <- purrr::map2(
  phylopic_manifest$uuid, phylopic_manifest$flip,
  ~ silhouette_grob(sil_img[[.x]], flip = .y)
) %>%
  setNames(phylopic_manifest$Family)

phylopic_credits <- phylopic_manifest %>%
  filter(Family %in% top_families$Family) %>%
  mutate(url = paste0("https://www.phylopic.org/images/", uuid)) %>%
  select(Family, level, taxon_used, attribution, license, url)

## --- (b) Map -----------------------------------------------------------------

realm_sf <- readRDS(realms_file) %>%
  mutate(Realm = factor(Realm, levels = names(eco_palette))) %>%
  st_transform(crs_robin)

land_sf <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(continent != "Antarctica") %>%
  st_transform(crs_robin)

coast_sf <- ne_coastline(scale = "medium", returnclass = "sf") %>%
  st_transform(crs_robin)

ext <- st_sfc(
  st_point(c(-180, 0)), st_point(c(180, 0)),
  st_point(c(0, -58)), st_point(c(0, 84)),
  crs = 4326
) %>% st_transform(crs_robin) %>% st_coordinates()

x_lim <- range(ext[1:2, "X"])
y_lim <- range(ext[3:4, "Y"])

p_map <- ggplot() +
  geom_sf(data = land_sf, fill = "grey90", color = NA) +
  geom_sf(data = realm_sf, aes(fill = Realm), color = NA) +
  geom_sf(data = coast_sf, color = "black", linewidth = 0.25) +
  scale_fill_manual(values = eco_palette, guide = "none") +
  coord_sf(crs = crs_robin, xlim = x_lim, ylim = y_lim, expand = FALSE, datum = NA) +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))

## --- (c) Realm panels --------------------------------------------------------

pct_max <- max(top_families$pct_sp)

realm_panels <- purrr::map(
  setNames(realm_order, realm_order),
  ~ plot_realm_families(
    top_families %>% filter(Realm == .x),
    .x, eco_palette, sil_grobs, pct_max
  )
)

## --- (d) Layout --------------------------------------------------------------

map_w  <- fig_w
map_h  <- map_w * diff(y_lim) / diff(x_lim)
pan_w  <- (fig_w - 2 * mar - 2 * gap_h) / 3
pan_x0 <- mar + (0:2) * (pan_w + gap_h)

layout_df <- tibble::tibble(
  Realm = c("Nearctic", "Palearctic", "Indo-Malay", "Neotropic", "Afrotropic", "Australasia"),
  x0    = rep(pan_x0, 2),
  row   = c(rep("top", 3), rep("bottom", 3)),
  lon   = c(-100, 70, 100, -58, 22, 135),
  lat   = c(  45, 52,  20, -10,  2, -25)
) %>%
  left_join(count(top_families, Realm, name = "n_fam") %>% mutate(Realm = as.character(Realm)),
            by = "Realm") %>%
  mutate(pan_h = strip_h + ceiling(n_fam / 2) * row_h + 0.06)

band_top <- max(layout_df$pan_h[layout_df$row == "top"])
band_bot <- max(layout_df$pan_h[layout_df$row == "bottom"])
fig_h    <- 2 * mar + band_bot + 2 * gap_v + map_h + band_top
map_y0   <- mar + band_bot + gap_v

layout_df <- layout_df %>%
  mutate(y0 = if_else(row == "top", map_y0 + map_h + gap_v, map_y0 - gap_v - pan_h))

anchor_xy <- st_as_sf(layout_df, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs_robin) %>%
  st_coordinates()

layout_df <- layout_df %>%
  mutate(
    ax = (anchor_xy[, "X"] - x_lim[1]) / diff(x_lim) * map_w,
    ay = map_y0 + (anchor_xy[, "Y"] - y_lim[1]) / diff(y_lim) * map_h,
    px = x0 + pan_w / 2,
    py = if_else(row == "top", y0, y0 + pan_h)
  ) %>%
  mutate(across(c(x0, ax, px), ~ .x / fig_w), across(c(y0, ay, py, pan_h), ~ .x / fig_h))

## --- (e) Composite -----------------------------------------------------------

p_comp <- ggdraw(xlim = c(0, 1), ylim = c(0, 1)) +
  draw_plot(p_map, x = 0, y = map_y0 / fig_h, width = map_w / fig_w, height = map_h / fig_h) +
  geom_segment(
    data = layout_df, aes(x = px, y = py, xend = ax, yend = ay),
    color = "grey25", linewidth = 0.4
  ) +
  geom_point(
    data = layout_df, aes(x = ax, y = ay),
    shape = 21, size = 2.2, fill = "white", color = "grey15", stroke = 0.7
  )

for (i in seq_len(nrow(layout_df))) {
  p_comp <- p_comp +
    draw_plot(
      realm_panels[[layout_df$Realm[i]]],
      x = layout_df$x0[i], y = layout_df$y0[i],
      width = pan_w / fig_w, height = layout_df$pan_h[i]
    )
}

p_comp <- p_comp + theme(plot.background = element_rect(fill = "white", color = NA))

# --- Save ---------------------------------------------------------------------

write.csv(top_families, "output/top10_families_by_realm.csv", row.names = FALSE)
write.csv(phylopic_credits, "output/phylopic_credits.csv", row.names = FALSE)

readr::write_csv(endemic_families_table,
                 "output/Supplementary_Table_Endemic_Families_byRealm.csv", na = "")
saveRDS(endemic_families_table, "output/Supplementary_Table_Endemic_Families_byRealm.rds")

out_dir <- "figures/03e_Top10_Families_Realm_Map"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "Families_top10_map.png"), p_comp, width = fig_w, height = fig_h, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Families_top10_map.pdf"), p_comp, width = fig_w, height = fig_h, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()

