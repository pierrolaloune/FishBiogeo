# --- 03d_Families_Realm -------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Traits   <- readRDS("dataPrepared/FishMORPH_Traits.rds")
phylopic_manifest  <- read.csv("dataPrepared/phylopic_manifest.csv", stringsAsFactors = FALSE)

## --- (a) Parameters ----------------------------------------------------------

realm_order <- c("Neotropic", "Afrotropic", "Indo-Malay", "Australasia", "Nearctic", "Palearctic")
min_pct     <- 5     # families kept: > 5% of the used species of the realm
n_null      <- 999
seed_null   <- 123

sil_cache   <- "dataPrepared/phylopic_silhouettes.rds"

FIG_WIDTH_MM <- 183
MARGIN_MM    <- 2
SPACING_MM   <- 4
ROW_MM       <- 6.5   # height of one family row
N_COL        <- 2

TITLE_PT <- 8
TEXT_PT  <- 6
TICK_PT  <- 5

# Positions within a panel: x in mm, y in rows
BAR_POS <- list(
  sil_w     = 10,
  sil_h     = 0.8,
  label_x   = 12.5,
  family_dy = 0.17,
  order_dy  = -0.2,
  bar_x     = 33,
  bar_h     = 0.4,
  value_gap = 1,
  value_w   = 16
)

theme_fig <- theme(
  plot.title          = element_text(size = TITLE_PT, face = "bold", margin = margin(b = 0.5, unit = "mm")),
  plot.subtitle       = element_text(size = TEXT_PT, colour = "grey20", margin = margin(b = 1.5, unit = "mm")),
  plot.title.position = "plot",
  plot.margin         = margin(t = 0, r = SPACING_MM, b = SPACING_MM, l = 0, unit = "mm")
)

fig_annotation <- plot_annotation(
  theme = theme(plot.margin = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm"))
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

top_families <- top_families_by_realm(species_realm_used, min_pct = min_pct) %>%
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
  ~ silhouette_grob(sil_img[[.x]], flip = .y, col = "grey30")
) %>%
  setNames(phylopic_manifest$Family)

phylopic_credits <- phylopic_manifest %>%
  filter(Family %in% top_families$Family) %>%
  mutate(url = paste0("https://www.phylopic.org/images/", uuid)) %>%
  select(Family, level, taxon_used, attribution, license, url)

## --- (b) Panels --------------------------------------------------------------

# Panels in alphabetical order, filled row by row; all panels of a grid row share its number of family rows
panel_df <- tibble(Realm = sort(realm_order), tag = letters[seq_along(realm_order)]) %>%
  left_join(
    top_families %>%
      group_by(Realm = as.character(Realm)) %>%
      summarise(n_fam = dplyr::n(), n_sp_realm = dplyr::first(n_sp_realm), .groups = "drop"),
    by = "Realm"
  ) %>%
  mutate(grid_row = ceiling(row_number() / N_COL)) %>%
  group_by(grid_row) %>%
  mutate(n_rows = max(n_fam)) %>%
  ungroup()

row_heights <- distinct(panel_df, grid_row, n_rows)$n_rows
x_max       <- max(top_families$pct_sp)

build_fig <- function(panel_w_mm) {
  panels <- purrr::map(seq_len(nrow(panel_df)), function(i) {
    r <- panel_df$Realm[i]

    plot_realm_family_bars(
      top_families %>% filter(Realm == r), eco_palette[[r]], sil_grobs,
      x_max, panel_df$n_rows[i], panel_w_mm, BAR_POS, TEXT_PT, TICK_PT
    ) +
      labs(
        title    = paste0(panel_df$tag[i], "  ", r),
        subtitle = sprintf("n = %d used species", panel_df$n_sp_realm[i])
      ) +
      theme_fig
  })

  wrap_plots(panels, ncol = N_COL) +
    plot_layout(heights = unit(row_heights * ROW_MM, "mm")) +
    fig_annotation
}

## --- (c) Layout --------------------------------------------------------------

# First pass: fixed extent (titles, margins) to get the panel width in mm
panel_w_mm <- (FIG_WIDTH_MM - measure_fixed_extent(build_fig(100), FIG_WIDTH_MM)$width_mm) / N_COL

fig <- build_fig(panel_w_mm)

FIG_HEIGHT_MM <- measure_fixed_extent(fig, FIG_WIDTH_MM)$height_mm

# --- Save ---------------------------------------------------------------------

write.csv(top_families, "output/top_families_by_realm.csv", row.names = FALSE)
write.csv(phylopic_credits, "output/phylopic_credits.csv", row.names = FALSE)

readr::write_csv(endemic_families_table,
                 "output/Supplementary_Table_Endemic_Families_byRealm.csv", na = "")
saveRDS(endemic_families_table, "output/Supplementary_Table_Endemic_Families_byRealm.rds")

out_dir <- "figures/03d_Families_Realm"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "Families_by_realm.pdf"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", bg = "white")
ggsave(file.path(out_dir, "Families_by_realm.png"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", dpi = 300, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()