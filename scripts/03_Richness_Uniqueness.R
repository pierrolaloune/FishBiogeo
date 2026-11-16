# --- 03_Richness_Uniqueness ---------------------------------------------------

# Morphological richness (MRic) and uniqueness (MUn) of the species used in each
# realm, and their null models (Fig. 1). MRic (Glob) = % of the global
# morphospace of the use occupied by the realm. MUn (Uni) = % of the realm's
# morphospace occupied by no other realm.

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
tpd_trait     <- readRDS("dataPrepared/tpd_trait.rds")

## --- (a) Parameters ----------------------------------------------------------

USAGES_ALL <- c(USAGES, "All uses")   # "All uses" includes the species used only as bait

## --- (b) Species ---------------------------------------------------------------

usage_tbl <- usage_long(species_realm, USAGES_ALL)
sp_cells  <- species_cells(tpd_trait)

# Species used worldwide for each use, and all native species of each realm
pool_usage <- lapply(setNames(USAGES_ALL, USAGES_ALL), function(u) unique(usage_tbl$Species[usage_tbl$Usage == u]))
pool_realm <- lapply(setNames(REALMS, REALMS), function(r) unique(species_realm$Species[species_realm$Realm == r]))

species_of <- function(u, r) unique(usage_tbl$Species[usage_tbl$Usage == u & usage_tbl$Realm == r])

# Realms in the order of the data: order in which the null models draw the realms
# (kept so that the published null values are reproduced exactly)
draw_order <- function(u) unique(usage_tbl$Realm[usage_tbl$Usage == u])

# --- Observed MRic and MUn ----------------------------------------------------

observed <- purrr::map_dfr(USAGES_ALL, function(u) {
  cells_global <- cells_of(pool_usage[[u]], sp_cells)
  cells_realm  <- lapply(setNames(REALMS, REALMS), function(r) cells_of(species_of(u, r), sp_cells))

  purrr::map_dfr(REALMS, function(r) {
    n_unique <- length(setdiff(cells_realm[[r]], unlist(cells_realm[setdiff(REALMS, r)])))
    tibble(
      Realm            = r,
      Usage            = u,
      n_sp             = length(species_of(u, r)),
      pct_total        = 100 * length(cells_realm[[r]]) / length(cells_global),
      pct_unique       = 100 * n_unique / length(cells_global),
      pct_unique_realm = 100 * n_unique / length(cells_realm[[r]])
    )
  })
})

# --- Null models --------------------------------------------------------------

## --- (a) Uni: draws in the global pool of the use ----------------------------

null_uni <- purrr::map_dfr(USAGES_ALL, ~ null_unique_one_usage(
  .x, usage_tbl, pool_global = pool_usage[[.x]], realms = draw_order(.x), sp_cells = sp_cells
))

## --- (b) Uni: draws in each realm's native fauna -----------------------------

null_uni_regional <- purrr::map_dfr(USAGES_ALL, ~ null_unique_one_usage(
  .x, usage_tbl, pool_global = NULL, realms = draw_order(.x), sp_cells = sp_cells,
  key = paste0(.x, "_regional"), realm_pools = pool_realm
))

## --- (c) Uniqueness against the other realms' whole fauna --------------------

uni_fauna <- purrr::map_dfr(USAGES_ALL, ~ null_unique_vs_fauna(.x, usage_tbl, pool_realm, sp_cells))

## --- (d) Glob: draws in the global pool of the use ---------------------------

glob <- purrr::map_dfr(USAGES_ALL, ~ null_richness_global(.x, usage_tbl, REALMS, sp_cells))

## --- (e) SES and P -----------------------------------------------------------

add_null <- function(obs_tbl, null_tbl, suffix) {
  obs_tbl %>%
    left_join(null_tbl, by = c("Realm", "Usage")) %>%
    mutate(stats = purrr::map2(pct_unique_realm, null_vals, perm_stats)) %>%
    select(Realm, Usage, stats) %>%
    unnest(stats) %>%
    select(Realm, Usage, MeanRd, CI025Rd, CI975Rd, SES, Pval) %>%
    rename_with(~ paste0(.x, "_", suffix), -c(Realm, Usage))
}

richness_uniqueness <- observed %>%
  left_join(add_null(observed, null_uni, "uni"), by = c("Realm", "Usage")) %>%
  left_join(add_null(observed, null_uni_regional, "regional"), by = c("Realm", "Usage")) %>%
  left_join(glob %>% select(Realm, Usage, n_pool, MeanRd_glob = MeanRd, CI025Rd_glob = CI025Rd,
                            CI975Rd_glob = CI975Rd, SES_glob = SES, Pval_glob = Pval),
            by = c("Realm", "Usage")) %>%
  mutate(Realm = factor(Realm, levels = REALMS), Usage = factor(Usage, levels = USAGES_ALL)) %>%
  arrange(Usage, Realm)

# --- Species occupying the unique morphospace ---------------------------------

# Species occupying >= 1 cell of its realm's unique morphospace, per use
unique_species <- purrr::map_dfr(USAGES_ALL, function(u) {
  cells_realm <- lapply(setNames(REALMS, REALMS), function(r) cells_of(species_of(u, r), sp_cells))

  purrr::map_dfr(REALMS, function(r) {
    cells_unique <- setdiff(cells_realm[[r]], unlist(cells_realm[setdiff(REALMS, r)]))
    sp           <- species_of(u, r)
    tibble(Realm = r, Species = sp[vapply(sp, function(s) any(sp_cells[[s]] %in% cells_unique), logical(1))],
           Usage = u)
  })
}) %>%
  mutate(value = 1L) %>%
  pivot_wider(names_from = Usage, values_from = value, values_fill = 0L) %>%
  mutate(Realm = factor(Realm, levels = REALMS)) %>%
  arrange(Realm, Species)

# --- Tables -------------------------------------------------------------------

null_table <- function(df, obs, mean, lo, hi, ses, p) {
  df %>%
    transmute(
      Usage           = as.character(Usage),
      Realm           = as.character(Realm),
      `n sp`          = n_sp,
      `Observed (%)`  = round({{ obs }}, 1),
      `Null mean (%)` = round({{ mean }}, 1),
      `Null 95% CI`   = sprintf("%.1f - %.1f", {{ lo }}, {{ hi }}),
      SES             = round({{ ses }}, 2),
      P               = fmt_p({{ p }})
    )
}

# Uni and Glob, two rows per realm x use (supplementary table of Fig. 1)
table_richness_uniqueness <- bind_rows(
  null_table(richness_uniqueness, pct_unique_realm, MeanRd_uni, CI025Rd_uni, CI975Rd_uni,
             SES_uni, Pval_uni) %>% mutate(Metric = "Uni"),
  null_table(richness_uniqueness, pct_total, MeanRd_glob, CI025Rd_glob, CI975Rd_glob,
             SES_glob, Pval_glob) %>% mutate(Metric = "Glob")
) %>%
  relocate(Metric, .after = Realm) %>%
  arrange(factor(Usage, levels = USAGES_ALL), factor(Realm, levels = REALMS),
          factor(Metric, levels = c("Uni", "Glob")))

table_uniqueness_regional <- null_table(
  richness_uniqueness, pct_unique_realm, MeanRd_regional, CI025Rd_regional, CI975Rd_regional,
  SES_regional, Pval_regional
)

table_uniqueness_fauna <- null_table(
  uni_fauna %>% mutate(Realm = factor(Realm, levels = REALMS), Usage = factor(Usage, levels = USAGES_ALL)) %>%
    arrange(Usage, Realm),
  Observed, MeanRd, CI025Rd, CI975Rd, SES, Pval
)

# Realm x use combinations (four uses) above, below or within the null 95% CI
null_summary <- bind_rows(
  richness_uniqueness %>% transmute(Model = "Uni, global pool", Usage, P = Pval_uni),
  richness_uniqueness %>% transmute(Model = "Uni, regional pool", Usage, P = Pval_regional),
  uni_fauna %>% transmute(Model = "Uniqueness vs other realms' fauna", Usage, P = Pval),
  richness_uniqueness %>% transmute(Model = "Glob, global pool", Usage, P = Pval_glob)
) %>%
  filter(Usage != "All uses") %>%
  group_by(Model) %>%
  summarise(n_combos = n(),
            n_higher = sum(null_direction(P) == "Higher than random", na.rm = TRUE),
            n_lower  = sum(null_direction(P) == "Lower than random", na.rm = TRUE),
            .groups = "drop")

print(null_summary)

# --- Save ---------------------------------------------------------------------

saveRDS(richness_uniqueness, "output/richness_uniqueness.rds")
write_csv(richness_uniqueness,       "output/richness_uniqueness.csv", na = "")
write_csv(table_richness_uniqueness, "output/Table_richness_uniqueness.csv", na = "")
write_csv(table_uniqueness_regional, "output/Table_uniqueness_regional_pool.csv", na = "")
write_csv(table_uniqueness_fauna,    "output/Table_uniqueness_vs_fauna.csv", na = "")
write_csv(null_summary,              "output/richness_uniqueness_null_summary.csv")
write_csv(unique_species,            "output/unique_species_realm.csv")

# --- Session ------------------------------------------------------------------

sessionInfo()
