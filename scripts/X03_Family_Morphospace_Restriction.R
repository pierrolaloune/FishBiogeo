# --- X03_Family_Morphospace_Restriction ---------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- flip_pc1(readRDS("dataPrepared/pca_trait.rds"))

tpd_trait <- readRDS("dataPrepared/tpd_trait.rds")
tpd_trait$data$evaluation_grid$Comp.1 <- -tpd_trait$data$evaluation_grid$Comp.1

GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Traits   <- as.data.frame(readRDS("dataPrepared/FishMORPH_Traits.rds"))

## --- (a) Parameters ----------------------------------------------------------

AXES        <- c("Comp.1", "Comp.2", "Comp.3", "Comp.4")
REALM_ORDER <- c("Neotropic", "Afrotropic", "Indo-Malay",
                 "Australasia", "Nearctic", "Palearctic")
USE_COLS    <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")

TOP_N_FAM  <- 10L
MIN_N      <- 10L
MIN_POOL_N <- 30L
B_REPS     <- 999L
SEED       <- 123L

dir.create("output", showWarnings = FALSE, recursive = TRUE)

## --- (b) Filter --------------------------------------------------------------

family_lookup <- FishMorph_Traits %>%
  transmute(Species = str_squish(str_replace_all(Genus.species, "\\.", " ")), Family) %>%
  filter(!is.na(Family), Family != "") %>%
  distinct(Species, .keep_all = TRUE)

scores_mat <- as.matrix(pca_trait$traits_scores[, AXES, drop = FALSE])
storage.mode(scores_mat) <- "double"

sp_cells    <- extract_species_cells(tpd_trait)
sp_indices  <- sp_cells$indices
cell_volume <- sp_cells$vol

usable_sp <- intersect(rownames(scores_mat), names(sp_indices))

used_species <- pca_trait$uses %>%
  tibble::rownames_to_column("Species") %>%
  filter(if_any(all_of(USE_COLS), ~ .x == 1)) %>%
  pull(Species)

sp_realm <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(Native_Exotic == "native", Status_extinct == "null",
         Ecoregion %in% REALM_ORDER, !is.na(Species), Species != "") %>%
  distinct(Realm = Ecoregion, Species) %>%
  filter(Species %in% usable_sp) %>%
  inner_join(family_lookup, by = "Species")

# --- Family restriction -------------------------------------------------------

rows <- list()

for (realm in REALM_ORDER) {

  base_df  <- sp_realm %>% filter(Realm == realm)
  top_fams <- base_df %>%
    count(Family, name = "n") %>%
    slice_max(n, n = TOP_N_FAM, with_ties = FALSE) %>%
    pull(Family)

  for (pool_type in c("all", "used")) {

    pool_df <- if (pool_type == "all") base_df else base_df %>% filter(Species %in% used_species)
    pool_sp <- unique(pool_df$Species)
    if (length(pool_sp) < MIN_POOL_N) next

    fns       <- make_metric_fns(pool_sp, scores_mat, sp_indices, cell_volume)
    fric_pool <- fns$fric(pool_sp)

    for (fam in top_fams) {

      sp_f <- intersect(pool_df$Species[pool_df$Family == fam], pool_sp)
      n_f  <- length(sp_f)

      base_row <- tibble::tibble(
        Realm = realm, PoolType = pool_type, Family = fam,
        n_family = n_f, n_pool = length(pool_sp),
        pct_species = 100 * n_f / length(pool_sp),
        FRic_pool = fric_pool
      )

      if (n_f < MIN_N || n_f >= length(pool_sp)) {
        rows[[length(rows) + 1]] <- base_row %>%
          mutate(FRic_obs = if (n_f > 0) fns$fric(sp_f) else NA_real_,
                 pct_volume = 100 * FRic_obs / fric_pool,
                 FRic_null = NA_real_, FRic_ratio = NA_real_, FRic_SES = NA_real_, FRic_P = NA_real_,
                 Disp_obs = NA_real_, Disp_null = NA_real_, Disp_ratio = NA_real_, Disp_SES = NA_real_, Disp_P = NA_real_,
                 Cdist_obs = NA_real_, Cdist_SES = NA_real_, Cdist_P = NA_real_)
        next
      }

      obs <- c(FRic = fns$fric(sp_f), Disp = fns$disp(sp_f), Cdist = fns$cdist(sp_f))

      set.seed(realm_seed_from_name(SEED, paste(realm, pool_type, fam, sep = "_")))
      nm <- matrix(NA_real_, B_REPS, 3, dimnames = list(NULL, names(obs)))
      for (b in seq_len(B_REPS)) {
        s <- sample(pool_sp, n_f, replace = FALSE)
        nm[b, ] <- c(fns$fric(s), fns$disp(s), fns$cdist(s))
      }

      ps_fric  <- perm_stats(obs[["FRic"]],  nm[, "FRic"])
      ps_disp  <- perm_stats(obs[["Disp"]],  nm[, "Disp"])
      ps_cdist <- perm_stats(obs[["Cdist"]], nm[, "Cdist"])

      rows[[length(rows) + 1]] <- base_row %>%
        mutate(
          FRic_obs   = obs[["FRic"]],
          pct_volume = 100 * obs[["FRic"]] / fric_pool,
          FRic_null  = ps_fric$MeanRd,
          FRic_ratio = obs[["FRic"]] / ps_fric$MeanRd,
          FRic_SES   = ps_fric$SES,
          FRic_P     = ps_fric$Pval,
          Disp_obs   = obs[["Disp"]],
          Disp_null  = ps_disp$MeanRd,
          Disp_ratio = obs[["Disp"]] / ps_disp$MeanRd,
          Disp_SES   = ps_disp$SES,
          Disp_P     = ps_disp$Pval,
          Cdist_obs  = obs[["Cdist"]],
          Cdist_SES  = ps_cdist$SES,
          Cdist_P    = ps_cdist$Pval
        )
    }
  }
}

## --- (a) Table ---------------------------------------------------------------

family_restriction_table <- bind_rows(rows) %>%
  group_by(Realm, PoolType) %>%
  mutate(
    FRic_rank = rank(FRic_ratio, ties.method = "min", na.last = "keep"),
    Disp_rank = rank(Disp_ratio, ties.method = "min", na.last = "keep")
  ) %>%
  ungroup() %>%
  mutate(
    Realm    = factor(Realm, levels = REALM_ORDER),
    PoolType = factor(PoolType, levels = c("all", "used"))
  ) %>%
  arrange(Realm, PoolType, FRic_ratio) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  relocate(Realm, PoolType, Family, n_family, n_pool, pct_species,
           FRic_obs, FRic_pool, pct_volume, FRic_null, FRic_ratio, FRic_SES, FRic_P, FRic_rank,
           Disp_obs, Disp_null, Disp_ratio, Disp_SES, Disp_P, Disp_rank,
           Cdist_obs, Cdist_SES, Cdist_P)

print(as.data.frame(family_restriction_table), row.names = FALSE)

print(as.data.frame(
  family_restriction_table %>%
    filter(FRic_rank == 1) %>%
    select(Realm, PoolType, Family, n_family, pct_species, pct_volume, FRic_ratio, FRic_SES)
), row.names = FALSE)

# --- Save ---------------------------------------------------------------------

readr::write_csv(family_restriction_table,
                 "output/X03_family_morphospace_restriction_byRealm.csv", na = "")
saveRDS(family_restriction_table,
        "output/X03_family_morphospace_restriction_byRealm.rds")

# --- Session ------------------------------------------------------------------

sessionInfo()
