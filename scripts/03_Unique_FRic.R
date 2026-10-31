# --- 03_Unique_FRic -----------------------------------------------------------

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

N_REPS <- 999
SEED   <- 123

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

# Realm's own species pool: all native species of the realm (used or not) with a TPD
realm_pools <- GloBasinFish_filtered %>%
  distinct(Ecoregion, Species) %>%
  filter(Ecoregion %in% realm_order, Species %in% names(tpd_trait$TPDs)) %>%
  group_by(Ecoregion) %>%
  summarise(pool = list(unique(Species)), .groups = "drop") %>%
  { setNames(.$pool, .$Ecoregion) }

# Worldwide pool of the species used for each use (null Uni)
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

## --- (c) Uniqueness vs the other realms' whole fauna -------------------------

uniqueness_fauna <- purrr::map_dfr(usage_order, ~ null_unique_vs_fauna(
  u = .x, eco_usage = eco_usage, realm_pools = realm_pools,
  sp_indices = sp_indices, n_reps = N_REPS, seed = SEED
)) %>%
  mutate(
    Realm = factor(Realm, levels = realm_order),
    Usage = factor(Usage, levels = usage_order)
  ) %>%
  # BH family: the four uses of Fig. 1 together, "All uses" apart
  group_by(fdr_family = Usage == "All uses") %>%
  mutate(Padj_fauna = null_padj(P_fauna)) %>%
  ungroup() %>%
  select(-fdr_family) %>%
  mutate(dir_fauna = null_direction(SES_fauna, Padj_fauna)) %>%
  arrange(Usage, Realm)

## --- (d) Null Uni, draws in the regional pool --------------------------------

# Same metric as the null Uni, each realm drawing in its own native fauna
null_unique_regional <- purrr::map_dfr(usage_order, function(u) {
  realms_present <- eco_usage %>%
    filter(Usage == u) %>% pull(Ecoregion) %>% unique() %>% intersect(realm_order)
  if (length(realms_present) < 2) return(tibble::tibble())
  null_unique_one_usage(
    u = u, eco_usage = eco_usage, sp_global_u = NULL,
    realms_present = realms_present, sp_indices = sp_indices,
    n_reps = N_REPS, seed = SEED + 1L, realm_pools = realm_pools
  )
})

uniqueness_regional <- realm_usage_uniqueness %>%
  select(Realm, Usage, n_sp, pct_unique_realm) %>%
  left_join(
    null_unique_regional %>%
      mutate(Realm = factor(Realm, levels = realm_order), Usage = factor(Usage, levels = usage_order)),
    by = c("Realm", "Usage")
  ) %>%
  mutate(
    n_pool = lengths(realm_pools[as.character(Realm)]),
    stats = purrr::map2(pct_unique_realm, null_vals, function(obs, rand) {
      if (is.null(rand)) rand <- NA_real_
      perm_stats(obs, rand)
    }),
    null_mean_regional  = purrr::map_dbl(stats, "MeanRd"),
    null_CI025_regional = purrr::map_dbl(stats, "CI025Rd"),
    null_CI975_regional = purrr::map_dbl(stats, "CI975Rd"),
    SES_regional        = purrr::map_dbl(stats, "SES"),
    P_regional          = purrr::map_dbl(stats, "Pval")
  ) %>%
  select(-null_mean, -null_sd, -null_vals, -stats) %>%
  # BH family: the four uses of Fig. 1 together, "All uses" apart
  group_by(fdr_family = Usage == "All uses") %>%
  mutate(Padj_regional = null_padj(P_regional)) %>%
  ungroup() %>%
  select(-fdr_family) %>%
  mutate(dir_regional = null_direction(SES_regional, Padj_regional)) %>%
  arrange(Usage, Realm)

## --- (e) Unique species ------------------------------------------------------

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

# --- Summaries ----------------------------------------------------------------

## --- (a) Observed vs null ----------------------------------------------------

null_long <- realm_usage_uniqueness %>%
  filter(Usage != "All uses") %>%
  mutate(
    Above = pct_unique_realm > null_CI975_unique,
    Realm = factor(as.character(Realm), levels = rev(names(eco_palette)))
  )

# Headline count for the text: realm x use combinations above the null 95% CI
null_summary <- null_long %>%
  summarise(
    n_combos      = n(),
    n_above_mean  = sum(pct_unique_realm > null_mean_unique, na.rm = TRUE),
    n_above_CI    = sum(Above, na.rm = TRUE),
    n_signif_high = sum(dir_unique == "Higher than random", na.rm = TRUE)
  )
print(null_summary)

## --- (b) Observed vs null, other realms' whole fauna -------------------------

null_fauna_long <- uniqueness_fauna %>%
  filter(Usage != "All uses") %>%
  mutate(Realm = factor(as.character(Realm), levels = rev(names(eco_palette))))

null_fauna_summary <- null_fauna_long %>%
  summarise(
    n_combos      = n(),
    n_above_mean  = sum(pct_unique_fauna > null_mean_fauna, na.rm = TRUE),
    n_above_CI    = sum(pct_unique_fauna > null_CI975_fauna, na.rm = TRUE),
    n_signif_high = sum(dir_fauna == "Higher than random", na.rm = TRUE),
    n_signif_low  = sum(dir_fauna == "Lower than random", na.rm = TRUE)
  )
print(null_fauna_summary)

fric_uni_fauna_table <- uniqueness_fauna %>%
  transmute(
    Use             = as.character(Usage),
    Realm           = as.character(Realm),
    `n sp`          = n_sp,
    `Pool size`     = n_pool,
    `Observed (%)`  = round(pct_unique_fauna, 1),
    `Null mean (%)` = round(null_mean_fauna, 1),
    `Null 95% CI`   = sprintf("%.1f - %.1f", null_CI025_fauna, null_CI975_fauna),
    SES             = round(SES_fauna, 2),
    P               = fmt_p(P_fauna),
    `P (BH)`        = fmt_p(Padj_fauna)
  )

## --- (c) Observed vs null, regional pool -------------------------------------

null_regional_summary <- uniqueness_regional %>%
  filter(Usage != "All uses") %>%
  summarise(
    n_combos      = n(),
    n_above_mean  = sum(pct_unique_realm > null_mean_regional, na.rm = TRUE),
    n_above_CI    = sum(pct_unique_realm > null_CI975_regional, na.rm = TRUE),
    n_signif_high = sum(dir_regional == "Higher than random", na.rm = TRUE),
    n_signif_low  = sum(dir_regional == "Lower than random", na.rm = TRUE)
  )
print(null_regional_summary)

fric_uni_regional_table <- uniqueness_regional %>%
  transmute(
    Use             = as.character(Usage),
    Realm           = as.character(Realm),
    `n sp`          = n_sp,
    `Pool size`     = n_pool,
    `Observed (%)`  = round(pct_unique_realm, 1),
    `Null mean (%)` = round(null_mean_regional, 1),
    `Null 95% CI`   = sprintf("%.1f - %.1f", null_CI025_regional, null_CI975_regional),
    SES             = round(SES_regional, 2),
    P               = fmt_p(P_regional),
    `P (BH)`        = fmt_p(Padj_regional)
  )

## --- (d) Table ---------------------------------------------------------------

fric_uni_table <- realm_usage_uniqueness %>%
  arrange(Usage, Realm) %>%
  transmute(
    Use             = as.character(Usage),
    Realm           = as.character(Realm),
    `n sp`          = n_sp,
    `Pool size`     = lengths(pool_lookup_usage[as.character(Usage)]),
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
readr::write_csv(null_summary, "output/realm_usage_uniqueness_null_summary.csv")
readr::write_csv(fric_uni_fauna_table, "output/realm_usage_fric_uni_fauna_table.csv", na = "")
readr::write_csv(null_fauna_summary, "output/realm_usage_uniqueness_fauna_null_summary.csv")
saveRDS(uniqueness_fauna, "output/realm_usage_uniqueness_fauna.rds")
readr::write_csv(fric_uni_regional_table, "output/realm_usage_fric_uni_regional_table.csv", na = "")
readr::write_csv(null_regional_summary, "output/realm_usage_uniqueness_regional_null_summary.csv")
saveRDS(uniqueness_regional, "output/realm_usage_uniqueness_regional.rds")

# --- Session ------------------------------------------------------------------

sessionInfo()
