# --- 08_Core_TPD --------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
tpd_trait     <- readRDS("dataPrepared/tpd_trait.rds")

## --- Parameters --------------------------------------------------------------

QUANTS    <- c(q90 = 0.90, q95 = 0.95, q99 = 0.99)
NULL_FILE <- sprintf("output/null_core_tpd_B%d.rds", N_REPS)

stopifnot(CORE_QUANT %in% QUANTS)

## --- Used species ------------------------------------------------------------

used <- lapply(setNames(USAGES, USAGES), function(u) {
  lapply(setNames(REALMS, REALMS), function(r) {
    species_realm$Species[species_realm$Realm == r & species_realm[[u]] == 1]
  })
})

purrr::iwalk(used, check_realms_nonempty)

# --- Core ---------------------------------------------------------------------

sp_cells <- tpd_species_cells(tpd_trait)

core_obs <- lapply(used, function(sp_r) tpd_core_pct(lapply(sp_r, tpd_realm_hdr, sp_cells = sp_cells,
                                                            quants = QUANTS)))

# --- Null model ---------------------------------------------------------------

# The null model is cached in NULL_FILE together with everything it depends on (key).
# It is recomputed (about 1 min) whenever the key or the shape of the cached object
# differs, so a stale cache can never be paired with new observed values.
null_key <- list(
  seed    = SEED,
  n_reps  = N_REPS,
  quants  = QUANTS,
  rng     = RNGkind(),
  used    = used,
  tpd_md5 = unname(tools::md5sum("dataPrepared/tpd_trait.rds")),
  code    = lapply(list(null_core_tpd, tpd_realm_hdr, tpd_core_pct, tpd_hdr_cells, seed_for,
                        tpd_species_cells),
                   function(f) deparse(utils::removeSource(f)))
)

null_is_valid <- function(cache) {
  is.list(cache) && identical(cache$key, null_key) && identical(names(cache$null), USAGES) &&
    all(vapply(USAGES, function(u) {
      m <- cache$null[[u]]
      is.matrix(m) && nrow(m) == N_REPS && identical(colnames(m), names(core_obs[[u]]))
    }, logical(1)))
}

cache <- if (file.exists(NULL_FILE)) readRDS(NULL_FILE) else NULL

if (!null_is_valid(cache)) {
  message("Null model cache missing or out of date: recomputing ", NULL_FILE)
  cache    <- list(key = null_key, null = null_core_tpd(used, sp_cells, QUANTS))
  tmp_file <- paste0(NULL_FILE, ".tmp")
  saveRDS(cache, tmp_file)
  unlink(NULL_FILE)
  stopifnot(file.rename(tmp_file, NULL_FILE), null_is_valid(readRDS(NULL_FILE)))
}

core_null <- cache$null

core_tpd <- purrr::map_dfr(USAGES, function(u) {
  purrr::map_dfr(names(core_obs[[u]]), function(k) {
    perm_stats(core_obs[[u]][[k]], core_null[[u]][, k]) %>%
      mutate(Usage = u, Quantile = QUANTS[[sub("c4 ", "", k)]], .before = 1)
  })
}) %>%
  mutate(Usage = factor(Usage, levels = USAGES)) %>%
  arrange(Quantile, Usage)

# --- Tables -------------------------------------------------------------------

table_core <- core_tpd %>%
  transmute(
    Threshold               = sprintf("%.0f%%", 100 * Quantile),
    Usage                   = as.character(Usage),
    `Observed (%)`          = sprintf("%.2f", Observed),
    `Expected (%) [95% CI]` = sprintf("%.2f [%.2f, %.2f]", MeanRd, CI025Rd, CI975Rd),
    SES                     = if_else(is.finite(SES), sprintf("%.1f", SES), NA_character_),
    P                       = fmt_p(Pval)
  )

print(table_core, n = Inf, width = Inf)

# --- Save ---------------------------------------------------------------------

saveRDS(core_tpd, "output/core_tpd.rds")
write_csv(table_core, "output/TableS6_core_thresholds.csv", na = "")

# --- Session ------------------------------------------------------------------

sessionInfo()
