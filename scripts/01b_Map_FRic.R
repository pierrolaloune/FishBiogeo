# --- 01b_Map_FRic -------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- readRDS("dataPrepared/pca_trait.rds")
pca_trait$uses <- pca_trait$uses %>% select(-Bait)
tpd_trait <- readRDS("dataPrepared/tpd_trait.rds")

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds") %>%
  select(-Bait)

## --- (a) Parameters ----------------------------------------------------------

use_order     <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")
use_order_all <- c(use_order, "All uses")  # "All uses" includes Bait

eco_dark <- setNames(
  grDevices::rgb(t(grDevices::col2rgb(eco_palette) * 0.7), maxColorValue = 255),
  names(eco_palette)
)

col_shared <- "grey88"
col_stem   <- "grey75"
n_reps     <- 999
seed_fric  <- 123

crs_map     <- "+proj=robin +lon_0=0 +datum=WGS84 +units=m +no_defs"
realms_file <- "dataPrepared/realms_dissolved.rds"

bar_width <- 0.6
label_sz  <- 2.6

fig_w   <- 12
ses_h   <- 2.6
title_h <- 0.25

## --- (b) Filter --------------------------------------------------------------

GloBasinFish_filtered <- GloBasinFish_clean %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    !is.na(Ecoregion), Ecoregion != "",
    !is.na(Species), Species != ""
  )

usage_long <- as.data.frame(pca_trait$uses) %>%
  rownames_to_column("Species") %>%
  pivot_longer(-Species, names_to = "Usage", values_to = "used") %>%
  filter(used == 1)

eco_usage <- GloBasinFish_filtered %>%
  distinct(Ecoregion, Species) %>%
  inner_join(usage_long, by = "Species") %>%
  filter(Species %in% names(tpd_trait$TPDs), Usage %in% use_order_all)

# --- Taxonomic richness -------------------------------------------------------

td_realm_usage <- eco_usage %>%
  filter(Ecoregion %in% names(eco_palette)) %>%
  group_by(Usage) %>%
  mutate(n_global = n_distinct(Species)) %>%
  group_by(Realm = Ecoregion, Usage, n_global) %>%
  summarise(n_sp = n_distinct(Species), .groups = "drop") %>%
  mutate(pct_TD = 100 * n_sp / n_global)

# --- FRic null model, global scale --------------------------------------------

# Same number of species drawn from the worldwide pool of species used for the use
sp_indices  <- extract_species_cells(tpd_trait)$indices
cell_volume <- tpd_trait$data$cell_volume

null_fric_global <- null_fric_global_pool(
  eco_usage, use_order_all, names(eco_palette), sp_indices, cell_volume,
  n_reps = n_reps, seed = seed_fric
) %>%
  # BH family: the four uses of Fig. 1 together, "All uses" apart
  group_by(fdr_family = Usage == "All uses") %>%
  mutate(Padj_FRic = null_padj(P_FRic)) %>%
  ungroup() %>%
  select(-fdr_family)

# --- Uniqueness null model (Uni) ----------------------------------------------

# Same number of species drawn from the worldwide pool of species used for the
# use, i.e. uniqueness expected by chance given the number of species per realm
# (same function and seed as script 01a)
pool_lookup_usage <- eco_usage %>%
  distinct(Usage, Species) %>%
  group_by(Usage) %>%
  summarise(pool = list(unique(Species)), .groups = "drop") %>%
  { setNames(.$pool, .$Usage) }

realm_usage_uniqueness <- purrr::map_dfr(use_order_all, function(u) {
  realms_present <- eco_usage %>%
    filter(Usage == u) %>% pull(Ecoregion) %>% unique() %>% intersect(names(eco_palette))

  sp_realm <- purrr::map(realms_present, ~ unique(eco_usage$Species[eco_usage$Usage == u & eco_usage$Ecoregion == .x]))
  names(sp_realm) <- realms_present
  cells_realm <- purrr::map(sp_realm, ~ unique(unlist(sp_indices[.x], use.names = FALSE)))
  n_cells_global <- length(unique(unlist(sp_indices[pool_lookup_usage[[u]]], use.names = FALSE)))

  null_u <- null_unique_one_usage(
    u = u, eco_usage = eco_usage, sp_global_u = pool_lookup_usage[[u]],
    realms_present = realms_present, sp_indices = sp_indices,
    n_reps = n_reps, seed = seed_fric
  )

  purrr::map_dfr(realms_present, function(n) {
    cells_other <- unique(unlist(cells_realm[setdiff(realms_present, n)], use.names = FALSE))
    n_unique    <- length(setdiff(cells_realm[[n]], cells_other))

    perm_stats(100 * n_unique / length(cells_realm[[n]]), null_u$null_vals[[match(n, null_u$Realm)]]) %>%
      transmute(
        Realm = n, Usage = u, n_sp = length(sp_realm[[n]]),
        pct_total         = 100 * length(cells_realm[[n]]) / n_cells_global,
        pct_unique        = 100 * n_unique / n_cells_global,
        pct_unique_realm  = Observed,
        null_mean_unique  = MeanRd,
        null_CI025_unique = CI025Rd,
        null_CI975_unique = CI975Rd,
        SES_unique        = SES,
        P_unique          = Pval
      )
  })
}) %>%
  # BH family: the four uses of Fig. 1 together, "All uses" apart
  group_by(fdr_family = Usage == "All uses") %>%
  mutate(Padj_unique = null_padj(P_unique)) %>%
  ungroup() %>%
  select(-fdr_family)

fric_glob_table <- null_fric_global %>%
  arrange(factor(Usage, levels = use_order_all), factor(Realm, levels = names(eco_palette))) %>%
  transmute(
    Use             = Usage,
    Realm           = Realm,
    `n sp`          = n_sp,
    `n pool`        = n_pool,
    `Observed (%)`  = round(pct_FRic_obs, 1),
    `Null mean (%)` = round(pct_FRic_null_mean, 1),
    `Null 95% CI`   = sprintf("%.1f - %.1f", pct_FRic_CI025, pct_FRic_CI975),
    SES             = round(SES_FRic, 2),
    P               = fmt_p(P_FRic),
    `P (BH)`        = fmt_p(Padj_FRic)
  )

## --- (a) Uni + Glob table ----------------------------------------------------

# Two rows per realm x use: Uni (% of the realm FRic unique to the realm) and
# Glob (% of the global FRic of the use occupied by the realm)
fric_uni_glob_table <- bind_rows(
  realm_usage_uniqueness %>%
    transmute(
      Usage = as.character(Usage), Realm = as.character(Realm), Metric = "Uni", n_sp,
      obs = pct_unique_realm, null_mean = null_mean_unique,
      ci025 = null_CI025_unique, ci975 = null_CI975_unique,
      SES = SES_unique, Padj = Padj_unique
    ),
  null_fric_global %>%
    transmute(
      Usage, Realm, Metric = "Glob", n_sp,
      obs = pct_FRic_obs, null_mean = pct_FRic_null_mean,
      ci025 = pct_FRic_CI025, ci975 = pct_FRic_CI975,
      SES = SES_FRic, Padj = Padj_FRic
    )
) %>%
  filter(Realm %in% names(eco_palette)) %>%
  arrange(factor(Usage, levels = use_order_all), factor(Realm, levels = names(eco_palette)),
          factor(Metric, levels = c("Uni", "Glob"))) %>%
  transmute(
    Use             = Usage,
    Realm,
    Metric,
    `n sp`          = n_sp,
    `Observed (%)`  = round(obs, 1),
    `Null mean (%)` = round(null_mean, 1),
    `Null 95% CI`   = sprintf("%.1f - %.1f", ci025, ci975),
    SES             = round(SES, 2),
    `P (BH)`        = fmt_p(Padj)
  )

# --- SES table ----------------------------------------------------------------

ses_table <- realm_usage_uniqueness %>%
  mutate(Realm = as.character(Realm), Usage = as.character(Usage)) %>%
  filter(Usage %in% use_order) %>%
  select(Realm, Usage, pct_total, pct_unique, pct_unique_realm, SES_unique, P_unique, Padj_unique) %>%
  left_join(null_fric_global, by = c("Realm", "Usage")) %>%
  left_join(td_realm_usage %>% select(Realm, Usage, n_global, pct_TD), by = c("Realm", "Usage"))

# --- Figure -------------------------------------------------------------------

## --- (a) Realm polygons ------------------------------------------------------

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

## --- (b) Layout --------------------------------------------------------------

anchors <- tribble(
  ~Realm,        ~lon,  ~lat, ~row,     ~slot,
  "Nearctic",    -100,    45, "top",        1,
  "Palearctic",    45,    55, "top",        2,
  "Indo-Malay",   100,    18, "top",        3,
  "Neotropic",    -60,    -8, "bottom",     1,
  "Afrotropic",    22,     2, "bottom",     2,
  "Australasia",  135,   -25, "bottom",     3
)

anchor_xy <- anchors %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs_map) %>%
  st_coordinates()
anchors <- anchors %>% mutate(x = anchor_xy[, 1], y = anchor_xy[, 2])

edge_xy <- st_sfc(st_point(c(-180, 0)), st_point(c(180, 0)),
                  st_point(c(0, -58)), st_point(c(0, 84)), crs = 4326) %>%
  st_transform(crs_map) %>%
  st_coordinates()

x_lim     <- c(edge_xy[1, 1], edge_xy[2, 1])
map_ymin  <- edge_xy[3, 2]
map_ymax  <- edge_xy[4, 2]
width_m   <- diff(x_lim)
gap_m     <- 0.03 * width_m
panel_h_m <- 0.20 * width_m
y_lim     <- c(map_ymin - gap_m - panel_h_m, map_ymax + gap_m + panel_h_m)

slot_w    <- width_m / 3
panel_pad <- 0.02 * slot_w

anchors <- anchors %>%
  mutate(
    panel_left   = x_lim[1] + (slot - 1) * slot_w + panel_pad,
    panel_right  = x_lim[1] + slot * slot_w - panel_pad,
    panel_bottom = if_else(row == "top", map_ymax + gap_m, y_lim[1]),
    panel_top    = if_else(row == "top", y_lim[2], map_ymin - gap_m),
    panel_x      = (panel_left + panel_right) / 2,
    panel_y      = if_else(row == "top", panel_bottom, panel_top)
  )

## --- (c) Bar panels ----------------------------------------------------------

y_max <- max(ses_table$pct_total, na.rm = TRUE) * 1.3

bar_df <- ses_table %>%
  mutate(Usage = factor(Usage, levels = use_order), x_use = as.integer(Usage))

## --- (d) Map with linked panels ----------------------------------------------

p_map <- ggplot() +
  geom_sf(data = land_sf, fill = "grey92", color = "white", linewidth = 0.1) +
  geom_sf(data = realms_sf, aes(fill = Realm), color = NA, alpha = 0.85) +
  geom_sf(data = coast_sf, color = "black", linewidth = 0.15) +
  geom_segment(data = anchors, aes(x = x, y = y, xend = panel_x, yend = panel_y),
               color = "black", linewidth = 0.35, lineend = "round") +
  geom_point(data = anchors, aes(x = x, y = y), color = "black", size = 2) +
  scale_fill_manual(values = eco_palette, guide = "none") +
  coord_sf(crs = crs_map, xlim = x_lim, ylim = y_lim, expand = FALSE, datum = NA) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", color = NA))

p_map_panels <- p_map
for (i in seq_len(nrow(anchors))) {
  a <- anchors[i, ]

  p_map_panels <- p_map_panels +
    inset_element(
      plot_realm_bars(bar_df, a$Realm, eco_palette, use_order, y_max,
                      col_shared, bar_width, label_sz),
      left   = (a$panel_left   - x_lim[1]) / diff(x_lim),
      right  = (a$panel_right  - x_lim[1]) / diff(x_lim),
      bottom = (a$panel_bottom - y_lim[1]) / diff(y_lim),
      top    = (a$panel_top    - y_lim[1]) / diff(y_lim),
      align_to = "panel"
    )
}

## --- (e) SES panels ----------------------------------------------------------

# FRic = squares, uniqueness = circles
p_ses_glob <- plot_ses_models(
  ses_table %>% transmute(Realm, Usage, Model = "Global", SES = SES_FRic, Padj = Padj_FRic),
  eco_palette, eco_dark, use_order, shapes = c(Global = 22), col_stem = col_stem
)
p_ses_uni  <- plot_ses_models(
  ses_table %>% transmute(Realm, Usage, Model = "Global", SES = SES_unique, Padj = Padj_unique),
  eco_palette, eco_dark, use_order, col_stem = col_stem
)

## --- (f) Composite -----------------------------------------------------------

map_h <- fig_w * diff(y_lim) / diff(x_lim)
fig_h <- map_h + 2 * ses_h + 3 * title_h

title_a <- panel_title("a  Morphological richness and uniqueness of the freshwater fish used in each realm")
title_b <- panel_title("b  Morphological richness of the freshwater fish used in each realm")
title_c <- panel_title("c  Morphological uniqueness of the freshwater fish used in each realm")

p_final <- title_a / wrap_elements(full = p_map_panels) /
  title_b / p_ses_glob / title_c / p_ses_uni +
  plot_layout(heights = c(title_h, map_h, title_h, ses_h, title_h, ses_h))

# --- Save ---------------------------------------------------------------------

saveRDS(ses_table, "output/realm_usage_fric_ses.rds")
write.csv(ses_table, "output/realm_usage_fric_ses.csv", row.names = FALSE)
readr::write_csv(fric_glob_table, "output/realm_usage_fric_glob_table.csv", na = "")
readr::write_csv(fric_uni_glob_table, "output/realm_usage_fric_uni_glob_table.csv", na = "")

out_dir <- "figures/Fig1"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "FD_unique_map_realms.png"), p_final, width = fig_w, height = fig_h, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "FD_unique_map_realms.pdf"), p_final, width = fig_w, height = fig_h,
       bg = "white", device = cairo_pdf)

# --- Session ------------------------------------------------------------------

sessionInfo()
