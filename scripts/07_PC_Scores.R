# --- 07_PC_Scores -------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
pca_trait     <- flip_pc1(readRDS("dataPrepared/pca_trait.rds"))

## --- Parameters --------------------------------------------------------------

AXES   <- c("PC1", "PC2", "PC3", "PC4")
MIN_N  <- 20

## --- Scores ------------------------------------------------------------------

scores <- pca_trait$traits_scores[, paste0("Comp.", 1:4)] %>%
  as.matrix() %>%
  `colnames<-`(AXES)

species_world <- unique(species_realm$Species)

used_realm <- usage_long(species_realm)
used_world <- pca_trait$uses %>%
  rownames_to_column("Species") %>%
  filter(Species %in% species_world) %>%
  mutate(Realm = "World") %>%
  usage_long()
used       <- bind_rows(used_realm, used_world)

to_long <- function(df) {
  df %>%
    bind_cols(as_tibble(scores[df$Species, , drop = FALSE])) %>%
    pivot_longer(all_of(AXES), names_to = "Axis", values_to = "Score")
}

scores_realm <- to_long(used_realm)
scores_world <- to_long(used_world)

pools <- c(lapply(setNames(REALMS, REALMS), function(r) species_realm$Species[species_realm$Realm == r]),
           list(World = species_world))

# --- Mean PC scores -----------------------------------------------------------

## --- Null model --------------------------------------------------------------

null_mean <- tidyr::expand_grid(Realm = names(pools), Usage = USAGES) %>%
  purrr::pmap_dfr(function(Realm, Usage) {
    M   <- scores[pools[[Realm]], , drop = FALSE]
    sp  <- intersect(unique(used$Species[used$Realm == Realm & used$Usage == Usage]), rownames(M))
    n_u <- length(sp)

    if (n_u < MIN_N || n_u >= nrow(M)) {
      return(tibble(Usage = Usage, Realm = Realm, Axis = AXES, n_sp = n_u, n_pool = nrow(M)))
    }

    set.seed(seed_for(paste0(Usage, "_", Realm)))
    null_mat <- vapply(seq_len(N_REPS),
                       function(b) colMeans(M[sample.int(nrow(M), n_u, replace = FALSE), , drop = FALSE]),
                       numeric(ncol(M)))
    obs <- colMeans(M[sp, , drop = FALSE])

    purrr::map_dfr(AXES, ~ perm_stats(obs[[.x]], null_mat[.x, ]) %>%
                     mutate(Usage = Usage, Realm = Realm, Axis = .x, n_sp = n_u, n_pool = nrow(M), .before = 1))
  }) %>%
  mutate(
    Direction = null_direction(Pval, SES),
    Usage     = factor(Usage, levels = USAGES),
    Realm     = factor(Realm, levels = c(REALMS, "World")),
    Axis      = factor(Axis, levels = AXES)
  ) %>%
  arrange(Axis, Usage, Realm)

## --- Shift from 0 ------------------------------------------------------------

realm_shift <- null_mean %>%
  filter(Realm != "World", n_sp >= MIN_N) %>%
  group_by(Usage, Axis) %>%
  group_modify(function(d, key) {
    tt <- t.test(d$Observed, mu = 0)
    tibble(n_realms = nrow(d), Mean = unname(tt$estimate), CI025 = tt$conf.int[1], CI975 = tt$conf.int[2],
           t = unname(tt$statistic), df = unname(tt$parameter), Pval = tt$p.value, n_pos = sum(d$Observed > 0))
  }) %>%
  ungroup() %>%
  mutate(Direction = case_when(Pval > 0.05 ~ "Not different from 0", Mean > 0 ~ "Positive", TRUE ~ "Negative")) %>%
  arrange(Axis, Usage)

print(realm_shift, n = Inf)

# --- Tables -------------------------------------------------------------------

table_mean_null <- null_mean %>%
  transmute(
    Usage           = as.character(Usage),
    Realm           = as.character(Realm),
    Axis            = as.character(Axis),
    `n used`        = n_sp,
    `n pool`        = n_pool,
    `Mean observed` = round(Observed, 3),
    `Mean null`     = round(MeanRd, 3),
    `SD null`       = round(SdRd, 4),
    `Null CI 2.5%`  = round(CI025Rd, 3),
    `Null CI 97.5%` = round(CI975Rd, 3),
    SES             = round(SES, 2),
    P               = fmt_p(Pval),
    Direction
  )

table_shift <- realm_shift %>%
  transmute(
    Axis                           = as.character(Axis),
    Usage                          = as.character(Usage),
    `n realms`                     = n_realms,
    `Mean of realm means [95% CI]` = paste0(fmt_num(Mean), " [", fmt_num(CI025), ", ", fmt_num(CI975), "]"),
    t                              = fmt_num(t),
    df,
    P                              = fmt_p(Pval),
    Direction,
    `Realms > 0 / < 0`             = paste0(n_pos, " / ", n_realms - n_pos)
  )

# --- Save ---------------------------------------------------------------------

saveRDS(list(realm = scores_realm, world = scores_world), "output/pc_scores_long.rds")
saveRDS(null_mean, "output/pc_mean_null.rds")
write_csv(table_mean_null, "output/table_S3.csv", na = "")
write_csv(table_shift,     "output/table_S4.csv", na = "")

# --- Session ------------------------------------------------------------------

sessionInfo()
