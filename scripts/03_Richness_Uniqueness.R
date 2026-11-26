# --- 03_Richness_Uniqueness ---------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
tpd_trait     <- readRDS("dataPrepared/tpd_trait.rds")

## --- Parameters --------------------------------------------------------------

USAGES_ALL <- c(USAGES, "All uses")

## --- Species -----------------------------------------------------------------

usage_tbl <- usage_long(species_realm, USAGES_ALL)
sp_cells  <- species_cells(tpd_trait)

pool_usage <- lapply(setNames(USAGES_ALL, USAGES_ALL), function(u) unique(usage_tbl$Species[usage_tbl$Usage == u]))

species_of <- function(u, r) unique(usage_tbl$Species[usage_tbl$Usage == u & usage_tbl$Realm == r])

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

## --- Uni ---------------------------------------------------------------------

null_uni <- purrr::map_dfr(USAGES_ALL, ~ null_unique_one_usage(
  .x, usage_tbl, pool = pool_usage[[.x]], realms = draw_order(.x), sp_cells = sp_cells
))

uni <- observed %>%
  left_join(null_uni, by = c("Realm", "Usage")) %>%
  mutate(stats = purrr::map2(pct_unique_realm, null_vals, perm_stats)) %>%
  select(Realm, Usage, stats) %>%
  unnest(stats) %>%
  select(Realm, Usage, MeanRd, CI025Rd, CI975Rd, SES, Pval) %>%
  rename_with(~ paste0(.x, "_uni"), -c(Realm, Usage))

## --- Glob --------------------------------------------------------------------

glob <- purrr::map_dfr(USAGES_ALL, ~ null_richness_global(.x, usage_tbl, REALMS, sp_cells))

## --- SES and P ---------------------------------------------------------------

richness_uniqueness <- observed %>%
  left_join(uni, by = c("Realm", "Usage")) %>%
  left_join(glob %>% select(Realm, Usage, n_pool, MeanRd_glob = MeanRd, CI025Rd_glob = CI025Rd,
                            CI975Rd_glob = CI975Rd, SES_glob = SES, Pval_glob = Pval),
            by = c("Realm", "Usage")) %>%
  mutate(Realm = factor(Realm, levels = REALMS), Usage = factor(Usage, levels = USAGES_ALL)) %>%
  arrange(Usage, Realm)

# --- Species in unique morphospace --------------------------------------------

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

table_richness_uniqueness <- bind_rows(
  null_table(richness_uniqueness, pct_unique_realm, MeanRd_uni, CI025Rd_uni, CI975Rd_uni,
             SES_uni, Pval_uni) %>% mutate(Metric = "Uni"),
  null_table(richness_uniqueness, pct_total, MeanRd_glob, CI025Rd_glob, CI975Rd_glob,
             SES_glob, Pval_glob) %>% mutate(Metric = "Glob")
) %>%
  relocate(Metric, .after = Realm) %>%
  arrange(factor(Usage, levels = USAGES_ALL), factor(Realm, levels = REALMS),
          factor(Metric, levels = c("Uni", "Glob")))

null_summary <- bind_rows(
  richness_uniqueness %>% transmute(Model = "Uni", Usage, P = Pval_uni),
  richness_uniqueness %>% transmute(Model = "Glob", Usage, P = Pval_glob)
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
write_csv(table_richness_uniqueness, "output/TableS2_richness_uniqueness.csv", na = "")
write_csv(unique_species,            "output/unique_species_realm.csv")

# --- Session ------------------------------------------------------------------

sessionInfo()
