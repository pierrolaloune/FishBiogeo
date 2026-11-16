# --- 10_Families_Realm --------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm     <- read_species_realm()
phylopic_manifest <- read.csv("dataPrepared/phylopic_manifest.csv", stringsAsFactors = FALSE)
layers            <- map_layers()

## --- Parameters --------------------------------------------------------------

MIN_SP  <- 10
MIN_PCT <- 3

EXPERT_EXCLUSIONS <- tribble(
  ~Realm,       ~Family,
  "Palearctic", "Gobiidae"
)

SIL_CACHE <- "dataPrepared/phylopic_silhouettes.rds"
MAP_LON   <- c(-140, 171)
MAP_LAT   <- c(-57, 82)
MARGIN_MM <- 2
MAP_ALPHA <- 0.3

BAR_POS <- list(
  header_h  = 4.5,
  pad       = 1,
  row_h     = 4.5,
  sil_w     = 8,
  sil_h     = 3.6,
  label_x   = 10,
  bar_x     = 30,
  bar_max   = 26,
  bar_h     = 2,
  value_gap = 0.8,
  value_w   = 13
)

PANEL_POS <- tribble(
  ~Realm,        ~left,  ~top,
  "Nearctic",      4,     84,
  "Palearctic",   76,     85,
  "Indo-Malay",  125,     58,
  "Neotropic",     8,     48,
  "Afrotropic",   66,     43,
  "Australasia", 128,     20
)

## --- Species -----------------------------------------------------------------

species_used <- species_realm %>%
  filter(`All uses` == 1) %>%
  transmute(Species, Realm, Order, Family)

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

# --- Figure -------------------------------------------------------------------

## --- Silhouettes -------------------------------------------------------------

sil_img   <- fetch_phylopic_cache(phylopic_manifest, SIL_CACHE)
sil_grobs <- purrr::map2(phylopic_manifest$uuid, phylopic_manifest$flip,
                         ~ silhouette_grob(sil_img[[.x]], flip = .y, col = "grey30")) %>%
  setNames(phylopic_manifest$Family)

phylopic_credits <- phylopic_manifest %>%
  filter(Family %in% top_families$Family) %>%
  mutate(url = paste0("https://www.phylopic.org/images/", uuid)) %>%
  select(Family, level, taxon_used, attribution, license, url)

## --- Map ---------------------------------------------------------------------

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

write_csv(phylopic_credits, "output/phylopic_credits.csv")

save_figure(fig, "Fig4", FIG_WIDTH_MM, content_h_mm + 2 * MARGIN_MM)

# --- Session ------------------------------------------------------------------

sessionInfo()
