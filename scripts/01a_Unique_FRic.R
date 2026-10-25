# --- 01a_Unique_FRic ----------------------------------------------------------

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

realm_order <- c(
  "Afrotropic",
  "Australasia",
  "Indo-Malay",
  "Nearctic",
  "Neotropic",
  "Palearctic"
)
usage_order <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish", "All uses")

N_REPS     <- 999
SEED       <- 123
col_shared <- "grey88"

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
  filter(Species %in% names(tpd_trait$TPDs))

# --- Unique FRic --------------------------------------------------------------

realm_usage_uniqueness <- purrr::map_dfr(usage_order, function(u) {

  sp_global_u <- eco_usage %>% filter(Usage == u) %>% pull(Species) %>% unique()
  global_res  <- fric_and_cells(sp_global_u, tpd_trait)

  realms_present <- eco_usage %>%
    filter(Usage == u) %>%
    pull(Ecoregion) %>% unique() %>% intersect(realm_order)

  realm_cells <- purrr::map(realms_present, function(n) {
    sp_n <- eco_usage %>% filter(Usage == u, Ecoregion == n) %>% pull(Species) %>% unique()
    fric_and_cells(sp_n, tpd_trait)
  })
  names(realm_cells) <- realms_present

  missed <- length(setdiff(global_res$cells, unique(unlist(purrr::map(realm_cells, "cells")))))
  if (missed > 0) warning("Usage '", u, "': ", missed, " global cells unrecovered from realm union.")

  purrr::map_dfr(realms_present, function(n) {
    cells_n      <- realm_cells[[n]]$cells
    cells_other  <- unique(unlist(purrr::map(realm_cells[setdiff(realms_present, n)], "cells")))
    cells_unique <- setdiff(cells_n, cells_other)

    tibble::tibble(
      Realm            = n,
      Usage            = u,
      n_sp             = length(unique(eco_usage$Species[eco_usage$Usage == u & eco_usage$Ecoregion == n])),
      FRic_global      = global_res$FRic,
      FRic_realm       = realm_cells[[n]]$FRic,
      FRic_unique      = length(cells_unique) * tpd_trait$data$cell_volume,
      pct_total        = 100 * realm_cells[[n]]$FRic / global_res$FRic,
      pct_unique       = 100 * length(cells_unique) * tpd_trait$data$cell_volume / global_res$FRic,
      pct_unique_realm = 100 * length(cells_unique) * tpd_trait$data$cell_volume / realm_cells[[n]]$FRic
    )
  })
}) %>%
  mutate(
    pct_shared = pct_total - pct_unique,
    Realm = factor(Realm, levels = realm_order),
    Usage = factor(Usage, levels = usage_order)
  ) %>%
  arrange(Usage, Realm) %>%
  mutate(across(c(FRic_global, FRic_realm, FRic_unique, pct_total, pct_unique, pct_unique_realm, pct_shared),
                ~ round(.x, 3)))

## --- (a) Null model ----------------------------------------------------------

sp_indices <- extract_species_cells(tpd_trait)$indices

pool_lookup_usage <- eco_usage %>%
  distinct(Usage, Species) %>%
  group_by(Usage) %>%
  summarise(pool = list(unique(Species)), .groups = "drop") %>%
  { setNames(.$pool, .$Usage) }

null_unique_realm <- purrr::map_dfr(usage_order, function(u) {
  realms_present <- eco_usage %>%
    filter(Usage == u) %>% pull(Ecoregion) %>% unique() %>% intersect(realm_order)
  if (length(realms_present) < 2) return(tibble::tibble())
  null_unique_one_usage(
    u = u, eco_usage = eco_usage, sp_global_u = pool_lookup_usage[[u]],
    realms_present = realms_present, sp_indices = sp_indices,
    n_reps = N_REPS, seed = SEED
  )
})

## --- (b) SES -----------------------------------------------------------------

realm_usage_uniqueness <- realm_usage_uniqueness %>%
  left_join(
    null_unique_realm %>%
      mutate(Realm = factor(Realm, levels = realm_order), Usage = factor(Usage, levels = usage_order)),
    by = c("Realm", "Usage")
  ) %>%
  mutate(
    stats = purrr::map2(pct_unique_realm, null_vals, function(obs, rand) {
      if (is.null(rand)) rand <- NA_real_
      perm_stats(obs, rand)
    }),
    null_mean_unique  = purrr::map_dbl(stats, "MeanRd"),
    null_CI025_unique = purrr::map_dbl(stats, "CI025Rd"),
    null_CI975_unique = purrr::map_dbl(stats, "CI975Rd"),
    SES_unique        = purrr::map_dbl(stats, "SES"),
    P_unique          = purrr::map_dbl(stats, "Pval")
  ) %>%
  select(-null_mean, -null_sd, -null_vals, -stats) %>%
  # BH family: the four uses of Fig. 1 together, "All uses" apart
  group_by(fdr_family = Usage == "All uses") %>%
  mutate(Padj_unique = null_padj(P_unique)) %>%
  ungroup() %>%
  select(-fdr_family) %>%
  mutate(
    SES_unique  = round(SES_unique, 3),
    dir_unique  = null_direction(SES_unique, Padj_unique),
    P_unique    = round(P_unique, 4),
    Padj_unique = round(Padj_unique, 4)
  )

## --- (c) Unique species ------------------------------------------------------

# Species occupying >= 1 cell of its realm's unique functional space, per usage
unique_species_long <- purrr::map_dfr(usage_order, function(u) {
  realms_present <- eco_usage %>%
    filter(Usage == u) %>% pull(Ecoregion) %>% unique() %>% intersect(realm_order)

  realm_species <- purrr::map(realms_present, function(n) {
    eco_usage %>% filter(Usage == u, Ecoregion == n) %>% pull(Species) %>% unique()
  })
  names(realm_species) <- realms_present

  realm_cells <- purrr::map(realm_species, ~ unique(unlist(sp_indices[.x], use.names = FALSE)))

  purrr::map_dfr(realms_present, function(n) {
    cells_other  <- unique(unlist(realm_cells[setdiff(realms_present, n)], use.names = FALSE))
    cells_unique <- setdiff(realm_cells[[n]], cells_other)
    sp_unique    <- realm_species[[n]][purrr::map_lgl(realm_species[[n]],
                                                      ~ any(sp_indices[[.x]] %in% cells_unique))]
    tibble::tibble(Realm = n, Species = sp_unique, Usage = u)
  })
})

unique_species_realm <- unique_species_long %>%
  mutate(value = 1L) %>%
  pivot_wider(names_from = Usage, values_from = value, values_fill = 0L) %>%
  select(Realm, Species, any_of(usage_order)) %>%
  mutate(Realm = factor(Realm, levels = realm_order)) %>%
  arrange(Realm, Species)

# --- Figure -------------------------------------------------------------------

## --- (a) Unique FRic per use -------------------------------------------------

uniqueness_plots <- purrr::map(usage_order, ~ plot_usage_uniqueness(realm_usage_uniqueness, .x,
                                                                    eco_palette, col_shared))
names(uniqueness_plots) <- usage_order

## --- (b) SES -----------------------------------------------------------------

ses_long <- realm_usage_uniqueness %>%
  filter(Usage != "All uses") %>%
  select(Realm, Usage, SES_unique, Padj_unique) %>%
  mutate(
    Significant = null_significant(Padj_unique),
    Realm = factor(as.character(Realm), levels = rev(names(eco_palette))),
    point_fill = if_else(Significant, as.character(Realm), NA_character_)
  )

p_ses <- ggplot(ses_long, aes(x = SES_unique, y = Realm, color = Realm)) +
  geom_vline(xintercept = 0, color = "grey85", linewidth = 0.3) +
  geom_point(aes(fill = point_fill), shape = 21, size = 2.2, stroke = 0.8) +
  facet_wrap(~ Usage, nrow = 1) +
  scale_color_manual(values = eco_palette, drop = FALSE) +
  scale_fill_manual(values = eco_palette, na.value = "white", drop = FALSE, guide = "none") +
  labs(x = "SES", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    panel.spacing = unit(0.9, "lines")
  )

## --- (c) Table ---------------------------------------------------------------

fric_uni_table <- realm_usage_uniqueness %>%
  arrange(Usage, Realm) %>%
  transmute(
    Use             = as.character(Usage),
    Realm           = as.character(Realm),
    `n sp`          = n_sp,
    `Observed (%)`  = round(pct_unique_realm, 1),
    `Null mean (%)` = round(null_mean_unique, 1),
    `Null 95% CI`   = sprintf("%.1f - %.1f", null_CI025_unique, null_CI975_unique),
    SES             = round(SES_unique, 2),
    P               = fmt_p(P_unique),
    `P (BH)`        = fmt_p(Padj_unique)
  )

# --- Save ---------------------------------------------------------------------

readr::write_csv(fric_uni_table, "output/realm_usage_fric_uni_table.csv", na = "")
saveRDS(realm_usage_uniqueness, "output/realm_usage_uniqueness.rds")
write.csv(realm_usage_uniqueness, "output/realm_usage_uniqueness.csv", row.names = FALSE)
saveRDS(unique_species_realm, "output/unique_species_realm.rds")
write.csv(unique_species_realm, "output/unique_species_realm.csv", row.names = FALSE)

out_dir <- "figures/Fig1"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

for (u in usage_order) {
  u_id <- gsub("[^A-Za-z0-9]+", "_", u)
  ggsave(file.path(out_dir, paste0("FD_unique_", u_id, ".png")), uniqueness_plots[[u]],
         width = 7.5, height = 5, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0("FD_unique_", u_id, ".pdf")), uniqueness_plots[[u]],
         width = 7.5, height = 5, bg = "white")
}

ggsave(file.path(out_dir, "FD_unique_SES.png"), p_ses, width = 180, height = 45, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(out_dir, "FD_unique_SES.pdf"), p_ses, width = 180, height = 55, units = "mm", bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
