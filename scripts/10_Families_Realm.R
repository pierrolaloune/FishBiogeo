# --- 10_Families_Realm --------------------------------------------------------

# Fig. 4: main families of used species in each realm (>= 10 used species and
# > 3% of the realm's used species), and families endemic to one realm.

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm     <- read_species_realm()
phylopic_manifest <- read.csv("dataPrepared/phylopic_manifest.csv", stringsAsFactors = FALSE)
layers            <- map_layers()

## --- (a) Parameters ----------------------------------------------------------

MIN_SP  <- 10   # families kept: >= 10 used species in the realm ...
MIN_PCT <- 3    # ... and > 3% of the used species of the realm

# Families removed from a realm on expert advice (not a main used family there)
EXPERT_EXCLUSIONS <- tribble(
  ~Realm,       ~Family,
  "Palearctic", "Gobiidae"
)

SIL_CACHE <- "dataPrepared/phylopic_silhouettes.rds"
MAP_LON   <- c(-140, 171)   # map extent (longitudes at the equator): empty Pacific cropped
MAP_LAT   <- c(-57, 82)
MARGIN_MM <- 2
MAP_ALPHA <- 0.3            # the map is illustrative: faded behind the panels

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
PANEL_POS <- tribble(
  ~Realm,        ~left,  ~top,
  "Nearctic",      4,     84,
  "Palearctic",   76,     85,
  "Indo-Malay",  125,     58,
  "Neotropic",     8,     48,
  "Afrotropic",   66,     43,
  "Australasia", 128,     20
)

## --- (b) Species -------------------------------------------------------------

# Used = at least one use, including bait
species_all  <- species_realm %>% transmute(Species, Realm, Order, Family, used = `All uses` == 1)
species_used <- species_all %>% filter(used)

# --- Top families per realm ---------------------------------------------------

top_families <- top_families_by_realm(species_used, min_sp = MIN_SP, min_pct = MIN_PCT) %>%
  anti_join(EXPERT_EXCLUSIONS, by = c("Realm", "Family")) %>%
  group_by(Realm) %>%
  mutate(rank = rank(rank, ties.method = "first")) %>%
  ungroup() %>%
  left_join(phylopic_manifest %>% select(Family, level, taxon_used), by = "Family") %>%
  mutate(Realm = factor(Realm, levels = REALMS)) %>%
  arrange(Realm, rank, Family)

missing_fam <- setdiff(top_families$Family, phylopic_manifest$Family)
if (length(missing_fam) > 0L) {
  stop("Add these families to dataPrepared/phylopic_manifest.csv: ", paste(missing_fam, collapse = ", "))
}

# --- Endemic families per realm -----------------------------------------------

endemic_families <- bind_rows(
  endemic_families_by_realm(species_used) %>% mutate(Pool = "Used"),
  endemic_families_by_realm(species_all)  %>% mutate(Pool = "All")
)

## --- (a) Null model: same number of species drawn among all species -----------

n_used_sp <- n_distinct(species_used$Species[!is.na(species_used$Family)])

endemic_null <- null_endemic_families(species_all, n_used_sp) %>%
  group_by(Realm) %>%
  summarise(rand = list(pct_endemic), .groups = "drop")

endemic_stats <- endemic_families %>%
  filter(Pool == "Used") %>%
  left_join(endemic_null, by = "Realm") %>%
  mutate(stats = purrr::map2(pct_endemic, rand, perm_stats)) %>%
  select(Realm, stats) %>%
  unnest(stats)

table_endemic <- endemic_families %>%
  pivot_wider(id_cols = Realm, names_from = Pool, values_from = c(n_families, n_endemic, pct_endemic),
              names_glue = "{Pool}_{.value}") %>%
  left_join(endemic_stats, by = "Realm") %>%
  transmute(
    Realm                        = as.character(Realm),
    `n families (used)`          = Used_n_families,
    `n endemic (used)`           = Used_n_endemic,
    `% endemic (used)`           = round(Used_pct_endemic, 1),
    `n families (used + unused)` = All_n_families,
    `n endemic (used + unused)`  = All_n_endemic,
    `% endemic (used + unused)`  = round(All_pct_endemic, 1),
    `Difference (pp)`            = round(Used_pct_endemic - All_pct_endemic, 1),
    `Null mean % endemic`        = round(MeanRd, 1),
    `Null 95% CI`                = sprintf("%.1f - %.1f", CI025Rd, CI975Rd),
    SES                          = round(SES, 2),
    P                            = fmt_p(Pval)
  )

print(as.data.frame(table_endemic), row.names = FALSE)

# --- Figure -------------------------------------------------------------------

## --- (a) Silhouettes ---------------------------------------------------------

sil_img   <- fetch_phylopic_cache(phylopic_manifest, SIL_CACHE)
sil_grobs <- purrr::map2(phylopic_manifest$uuid, phylopic_manifest$flip,
                         ~ silhouette_grob(sil_img[[.x]], flip = .y, col = "grey30")) %>%
  setNames(phylopic_manifest$Family)

phylopic_credits <- phylopic_manifest %>%
  filter(Family %in% top_families$Family) %>%
  mutate(url = paste0("https://www.phylopic.org/images/", uuid)) %>%
  select(Family, level, taxon_used, attribution, license, url)

## --- (b) Map with overlaid panels --------------------------------------------

# The map fills the figure; panels are laid over their realm, each sized to its content
ext          <- map_extent(MAP_LON, MAP_LAT)
content_w_mm <- FIG_WIDTH_MM - 2 * MARGIN_MM
content_h_mm <- content_w_mm * diff(ext$y) / diff(ext$x)
x_max        <- max(top_families$pct_sp)

panel_pos <- PANEL_POS %>%
  left_join(top_families %>%
              group_by(Realm = as.character(Realm)) %>%
              group_modify(~ realm_family_panel_size(.x, x_max, BAR_POS)) %>%
              ungroup(),
            by = "Realm")

fig <- ggplot() +
  geom_sf(data = layers$land, fill = "grey95", colour = NA) +
  geom_sf(data = layers$realms, aes(fill = Realm), colour = NA, alpha = MAP_ALPHA) +
  geom_sf(data = layers$coast, colour = "grey70", linewidth = 0.1) +
  scale_fill_manual(values = REALM_PALETTE, guide = "none") +
  coord_sf(crs = MAP_CRS, xlim = ext$x, ylim = ext$y, expand = FALSE, datum = NA) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin     = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm"))

for (i in seq_len(nrow(panel_pos))) {
  p <- panel_pos[i, ]
  fig <- fig +
    inset_element(
      plot_realm_family_bars(top_families %>% filter(Realm == p$Realm), p$Realm, sil_grobs, x_max, BAR_POS),
      left     = p$left / content_w_mm,
      right    = (p$left + p$panel_w) / content_w_mm,
      bottom   = (p$top - p$panel_h) / content_h_mm,
      top      = p$top / content_h_mm,
      align_to = "panel"
    )
}

# --- Save ---------------------------------------------------------------------

write_csv(top_families,     "output/families_top_by_realm.csv", na = "")
write_csv(table_endemic,    "output/Table_families_endemic.csv", na = "")
write_csv(phylopic_credits, "output/phylopic_credits.csv")

save_figure(fig, "Fig4", FIG_WIDTH_MM, content_h_mm + 2 * MARGIN_MM)

# --- Session ------------------------------------------------------------------

sessionInfo()
