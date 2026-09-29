# --- X02_Cichlidae_Afrotropic_Morphospace -------------------------------------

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

REALM        <- "Afrotropic"
FOCAL_FAMILY <- "Cichlidae"

AXES     <- c("Comp.1", "Comp.2", "Comp.3", "Comp.4")
AXIS_LAB <- c(Comp.1 = "PC1", Comp.2 = "PC2", Comp.3 = "PC3", Comp.4 = "PC4")

B_REPS <- 999L
SEED   <- 123L

PC_SETS         <- list(PC1PC2 = c(1, 2), PC3PC4 = c(3, 4))
N_DIVISIONS     <- 200
BUILD_THRESHOLD <- 0.999
QUANT_LEVEL     <- 0.95
MIN_CELLS_KDE   <- 5
realm_col       <- eco_palette[[REALM]]

out_dir_fig <- "figures/X02_Cichlidae_Afrotropic_Morphospace"
dir.create(out_dir_fig, showWarnings = FALSE, recursive = TRUE)
dir.create("output",    showWarnings = FALSE, recursive = TRUE)

## --- (b) Filter --------------------------------------------------------------

family_lookup <- FishMorph_Traits %>%
  transmute(
    Species = str_squish(str_replace_all(Genus.species, "\\.", " ")),
    Order, Family
  ) %>%
  distinct(Species, .keep_all = TRUE)

realm_pool <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(
    Ecoregion == REALM,
    Native_Exotic  == "native",
    Status_extinct == "null",
    !is.na(Species), Species != ""
  ) %>%
  distinct(Species) %>%
  left_join(family_lookup, by = "Species")

scores_mat <- as.matrix(pca_trait$traits_scores[, AXES, drop = FALSE])
storage.mode(scores_mat) <- "double"

sp_cells    <- extract_species_cells(tpd_trait)
sp_indices  <- sp_cells$indices
cell_volume <- sp_cells$vol

pool_sp <- realm_pool %>%
  filter(Species %in% rownames(scores_mat), Species %in% names(sp_indices)) %>%
  pull(Species) %>% unique()

focal_sp <- realm_pool %>%
  filter(Family == FOCAL_FAMILY, Species %in% pool_sp) %>%
  pull(Species) %>% unique()

n_pool  <- length(pool_sp)
n_focal <- length(focal_sp)

stopifnot(n_focal >= 10, n_focal < n_pool)

## --- (c) Standardised morphospace --------------------------------------------

pool_mu <- colMeans(scores_mat[pool_sp, , drop = FALSE])
pool_sd <- apply(scores_mat[pool_sp, , drop = FALSE], 2, stats::sd)
stopifnot(all(pool_sd > 0))

Z <- sweep(sweep(scores_mat, 2, pool_mu, "-"), 2, pool_sd, "/")

pool_range <- apply(scores_mat[pool_sp, , drop = FALSE], 2, function(x) diff(range(x)))

# --- Morphospace occupation ---------------------------------------------------

## --- (a) Observed ------------------------------------------------------------

obs <- list(
  FRic          = fric_cells(focal_sp, sp_indices, cell_volume),
  range_frac    = range_frac(focal_sp, scores_mat, pool_range),
  dispersion    = dispersion(focal_sp, Z),
  centroid_dist = centroid_dist(focal_sp, Z)
)
fric_pool <- fric_cells(pool_sp, sp_indices, cell_volume)

axis_shift_obs <- colMeans(Z[focal_sp, , drop = FALSE])

## --- (b) Null model ----------------------------------------------------------

set.seed(realm_seed_from_name(SEED, paste0(FOCAL_FAMILY, "_", REALM)))

null_mat <- matrix(
  NA_real_, nrow = B_REPS, ncol = 4,
  dimnames = list(NULL, c("FRic", "range_frac", "dispersion", "centroid_dist"))
)
axis_shift_null <- matrix(NA_real_, nrow = B_REPS, ncol = 4,
                          dimnames = list(NULL, AXES))

for (b in seq_len(B_REPS)) {
  s <- sample(pool_sp, n_focal, replace = FALSE)
  null_mat[b, ] <- c(
    fric_cells(s, sp_indices, cell_volume),
    range_frac(s, scores_mat, pool_range),
    dispersion(s, Z),
    centroid_dist(s, Z)
  )
  axis_shift_null[b, ] <- colMeans(Z[s, , drop = FALSE])
}

## --- (c) SES -----------------------------------------------------------------

metric_summary <- purrr::imap_dfr(obs, function(value, metric) {
  ps <- perm_stats(obs = value, rand = null_mat[, metric])
  tibble::tibble(
    Realm          = REALM,
    Family         = FOCAL_FAMILY,
    metric         = metric,
    observed       = value,
    null_mean      = ps$MeanRd,
    null_sd        = ps$SdRd,
    null_ci_2.5    = ps$CI025Rd,
    null_ci_97.5   = ps$CI975Rd,
    SES            = ps$SES,
    p_two_sided    = ps$Pval,
    B              = ps$Nreps,
    interpretation = interpret_occupation(metric, ps$SES, ps$Pval)
  )
})

context_tbl <- tibble::tibble(
  Realm            = REALM,
  Family           = FOCAL_FAMILY,
  n_focal          = n_focal,
  n_pool           = n_pool,
  pct_species_pool = 100 * n_focal / n_pool,
  FRic_focal       = obs$FRic,
  FRic_pool        = fric_pool,
  pct_volume_pool  = 100 * obs$FRic / fric_pool
)

axis_shift_summary <- purrr::map_dfr(seq_along(AXES), function(j) {
  ps <- perm_stats(obs = axis_shift_obs[j], rand = axis_shift_null[, j])
  tibble::tibble(
    Realm    = REALM,
    Family   = FOCAL_FAMILY,
    Axis     = unname(AXIS_LAB[AXES[j]]),
    delta_sd = ps$Observed,
    SES      = ps$SES,
    p        = ps$Pval
  )
})

print(as.data.frame(context_tbl), digits = 3)
print(as.data.frame(metric_summary), digits = 3)
print(as.data.frame(axis_shift_summary), digits = 3)

# --- Figure -------------------------------------------------------------------

pca_realm    <- flip_pc1(read_pca_eco(REALM))
realm_scores <- pca_realm$pca_object$scores
sp_realm     <- intersect(pool_sp,  rownames(realm_scores))
sp_focal_r   <- intersect(focal_sp, rownames(realm_scores))

magma      <- paletteer::paletteer_c("viridis::magma", 256)
focal_ramp <- grDevices::colorRampPalette(c(magma[256], magma[130]))(250)

fig_title <- sprintf("%s in the %s morphospace  |  n = %d / %d species (%.0f%%), %.0f%% of functional volume",
                     FOCAL_FAMILY, REALM, n_focal, n_pool,
                     context_tbl$pct_species_pool, context_tbl$pct_volume_pool)

# --- Save ---------------------------------------------------------------------

readr::write_csv(metric_summary,     "output/X02_cichlidae_afrotropic_morphospace_metrics.csv")
readr::write_csv(context_tbl,        "output/X02_cichlidae_afrotropic_morphospace_context.csv")
readr::write_csv(axis_shift_summary, "output/X02_cichlidae_afrotropic_morphospace_axis_shift.csv")
saveRDS(
  list(context = context_tbl, metrics = metric_summary, axis_shift = axis_shift_summary,
       null_mat = null_mat, focal_sp = focal_sp, pool_sp = pool_sp),
  "output/X02_cichlidae_afrotropic_morphospace.rds"
)

for (ext in c("png", "pdf")) {
  fig_path <- file.path(out_dir_fig, paste0("X02_Cichlidae_Afrotropic_Morphospace.", ext))
  if (ext == "png") {
    grDevices::png(fig_path, width = 2200, height = 1200, res = 200)
  } else {
    grDevices::pdf(fig_path, width = 11, height = 6)
  }
  op <- par(mfrow = c(1, 2), mar = c(3.4, 3.4, 1.8, 0.6), oma = c(0, 0, 2.4, 0))
  for (pcs in PC_SETS) {
    draw_family_morphospace_panel(pcs, realm_scores, sp_realm, sp_focal_r, realm_col,
                                  focal_ramp, QUANT_LEVEL, N_DIVISIONS, BUILD_THRESHOLD,
                                  MIN_CELLS_KDE)
  }
  mtext(fig_title, outer = TRUE, cex = 0.95, font = 2)
  par(op)
  grDevices::dev.off()
}

# --- Session ------------------------------------------------------------------

sessionInfo()
