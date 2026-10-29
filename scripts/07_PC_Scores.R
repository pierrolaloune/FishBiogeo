# --- 07_PC_Scores -------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- readRDS("dataPrepared/pca_trait.rds")
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")

## --- (a) Parameters ----------------------------------------------------------

use_order <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")

realm_order <- c(
  "World",
  "Afrotropic",
  "Australasia",
  "Indo-Malay",
  "Nearctic",
  "Neotropic",
  "Palearctic"
)

eco_palette  <- eco_palette[realm_order[-1]]
axes_to_plot <- c("Comp.1", "Comp.2", "Comp.3", "Comp.4")
axis_labels  <- c("Comp.1" = "PC1", "Comp.2" = "PC2", "Comp.3" = "PC3", "Comp.4" = "PC4")
axes_PC12    <- c("PC1", "PC2")
axes_PC34    <- c("PC3", "PC4")
axes_all     <- c("PC1", "PC2", "PC3", "PC4")
realm_levels <- c("World", names(eco_palette))

density_adjust <- 1.0
MIN_N          <- 20
B_REPS_MEAN    <- 999L
SEED_MEAN      <- 123L

## --- (b) Filter --------------------------------------------------------------

species_realm <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(
    !is.na(Ecoregion), Ecoregion %in% names(eco_palette),
    Native_Exotic == "native",
    Status_extinct == "null"
  ) %>%
  distinct(Species, Ecoregion) %>%
  rename(realm = Ecoregion)

scores <- pca_trait$traits_scores %>%
  tibble::rownames_to_column("Species")

uses_long <- pca_trait$uses %>%
  tibble::rownames_to_column("Species") %>%
  rename_with(~ str_replace_all(.x, "_", " "), -Species) %>%
  pivot_longer(
    cols = -Species,
    names_to = "use",
    values_to = "used"
  ) %>%
  mutate(
    use = case_when(
      str_to_lower(use) %in% c("game fish", "game_fish") ~ "Game fish",
      TRUE ~ use
    ),
    use = factor(use, levels = use_order),
    used = as.integer(used)
  )

df <- scores %>%
  inner_join(species_realm, by = "Species") %>%
  inner_join(uses_long, by = "Species") %>%
  filter(!is.na(use), used == 1) %>%
  mutate(realm = factor(realm, levels = names(eco_palette)))

df_long <- df %>%
  select(Species, realm, use, all_of(axes_to_plot)) %>%
  pivot_longer(
    cols = all_of(axes_to_plot),
    names_to = "axis",
    values_to = "score"
  ) %>%
  mutate(axis = dplyr::recode(axis, !!!axis_labels)) %>%
  filter(is.finite(score)) %>%
  mutate(score_plot = ifelse(axis == "PC1", -score, score))

world_long <- scores %>%
  inner_join(uses_long, by = "Species") %>%
  filter(!is.na(use), used == 1) %>%
  select(Species, use, all_of(axes_to_plot)) %>%
  pivot_longer(
    cols = all_of(axes_to_plot),
    names_to = "axis",
    values_to = "score"
  ) %>%
  mutate(
    axis = dplyr::recode(axis, !!!axis_labels),
    use = factor(use, levels = use_order)
  ) %>%
  filter(is.finite(score)) %>%
  mutate(score_plot = ifelse(axis == "PC1", -score, score))

stats_input_all <- bind_rows(
  df_long    %>% mutate(realm = as.character(realm)),
  world_long %>% mutate(realm = "World")
)

# --- Skewness / Kurtosis tests ------------------------------------------------

skew_kurt_results_all <- stats_input_all %>%
  group_by(use, realm, axis) %>%
  summarise(test_skew_kurt(score_plot, min_n = MIN_N), .groups = "drop") %>%
  mutate(
    realm = factor(realm, levels = c(names(eco_palette), "World")),
    use   = factor(use, levels = use_order),
    axis  = factor(axis, levels = axes_all)
  ) %>%
  arrange(axis, use, realm)

print(skew_kurt_results_all, n = Inf)

## --- (a) Table ---------------------------------------------------------------

skew_kurt_table <- skew_kurt_results_all %>%
  transmute(
    Use               = as.character(use),
    Realm             = as.character(realm),
    Axis              = as.character(axis),
    n                 = n,
    Skewness          = round(skewness, 3),
    `p (Agostino)`    = fmt_p(agostino_p),
    `Skewness shape`  = skew_shape,
    `Excess kurtosis` = round(excess_kurtosis, 3),
    `p (Anscombe)`    = fmt_p(anscombe_p),
    `Kurtosis shape`  = kurt_shape,
    `Valid test`      = valid_test,
    Caveat            = caveat
  )

table_main <- skew_kurt_table %>% filter(Axis %in% axes_PC12)
table_supp <- skew_kurt_table %>% filter(!Axis %in% axes_PC12)

# --- Mean PC score ------------------------------------------------------------

## --- (a) Observed means ------------------------------------------------------

mean_scores_use_realm <- stats_input_all %>%
  filter(is.finite(score_plot)) %>%
  group_by(use, realm, axis) %>%
  summarise(
    n      = dplyr::n(),
    mean   = mean(score_plot),
    sd     = stats::sd(score_plot),
    median = stats::median(score_plot),
    .groups = "drop"
  ) %>%
  mutate(
    se      = sd / sqrt(n),
    ci_low  = mean - stats::qt(0.975, df = pmax(n - 1, 1)) * se,
    ci_high = mean + stats::qt(0.975, df = pmax(n - 1, 1)) * se,
    realm   = factor(realm, levels = c(names(eco_palette), "World")),
    use     = factor(use, levels = use_order),
    axis    = factor(axis, levels = axes_all)
  ) %>%
  arrange(use, realm, axis)

print(mean_scores_use_realm, n = Inf)

mean_scores_wide <- mean_scores_use_realm %>%
  select(use, realm, n, axis, mean) %>%
  pivot_wider(names_from = axis, values_from = mean) %>%
  arrange(use, realm)

## --- (b) Between realms ------------------------------------------------------

realm_input <- stats_input_all %>%
  filter(realm != "World") %>%
  mutate(
    grp  = factor(realm, levels = names(eco_palette)),
    use  = factor(use, levels = use_order),
    axis = factor(axis, levels = axes_all)
  )

kw_between_realms <- realm_input %>%
  group_by(use, axis) %>%
  group_modify(~ .kw_on_grp(.x)) %>%
  ungroup() %>%
  mutate(Padj = stats::p.adjust(Pval, method = "BH")) %>%
  arrange(axis, use)

print(kw_between_realms, n = Inf)

pairwise_realms <- realm_input %>%
  group_by(use, axis) %>%
  group_modify(~ .pairwise_wilcox_on_grp(.x, min_n = MIN_N)) %>%
  ungroup() %>%
  group_by(use, axis) %>%
  mutate(Padj = stats::p.adjust(Pval, method = "BH")) %>%
  ungroup() %>%
  mutate(effect = .cliff_label(cliff_delta)) %>%
  arrange(axis, use, group1, group2)

## --- (c) Between uses --------------------------------------------------------

use_input <- stats_input_all %>%
  mutate(
    grp   = factor(use, levels = use_order),
    realm = factor(realm, levels = c(names(eco_palette), "World")),
    axis  = factor(axis, levels = axes_all)
  )

kw_between_uses <- use_input %>%
  group_by(realm, axis) %>%
  group_modify(~ .kw_on_grp(.x)) %>%
  ungroup() %>%
  mutate(Padj = stats::p.adjust(Pval, method = "BH")) %>%
  arrange(axis, realm)

print(kw_between_uses, n = Inf)

pairwise_uses <- use_input %>%
  group_by(realm, axis) %>%
  group_modify(~ .pairwise_wilcox_on_grp(.x, min_n = MIN_N)) %>%
  ungroup() %>%
  group_by(realm, axis) %>%
  mutate(Padj = stats::p.adjust(Pval, method = "BH")) %>%
  ungroup() %>%
  mutate(effect = .cliff_label(cliff_delta)) %>%
  arrange(axis, realm, group1, group2)

## --- (d) Each realm against the rest of the world ----------------------------

realm_vs_rest <- realm_input %>%
  group_by(use, axis) %>%
  group_modify(function(.x, .y) {
    purrr::map_dfr(levels(droplevels(.x$grp)), function(r) {
      x <- .x$score_plot[.x$grp == r]
      y <- .x$score_plot[.x$grp != r]

      out <- tibble(
        realm       = r,
        n_realm     = length(x),
        n_rest      = length(y),
        mean_realm  = if (length(x)) mean(x) else NA_real_,
        mean_rest   = if (length(y)) mean(y) else NA_real_,
        delta_mean  = if (length(x) && length(y)) mean(x) - mean(y) else NA_real_,
        Pval        = NA_real_,
        cliff_delta = NA_real_
      )

      if (length(x) < MIN_N || length(y) < MIN_N) return(out)

      wt <- suppressWarnings(stats::wilcox.test(x, y, exact = FALSE))
      W  <- unname(wt$statistic)

      out$Pval        <- wt$p.value
      out$cliff_delta <- 2 * W / (length(x) * length(y)) - 1
      out
    })
  }) %>%
  ungroup() %>%
  group_by(use, axis) %>%
  mutate(Padj = stats::p.adjust(Pval, method = "BH")) %>%
  ungroup() %>%
  mutate(
    realm  = factor(realm, levels = names(eco_palette)),
    effect = .cliff_label(cliff_delta)
  ) %>%
  arrange(axis, use, realm)

print(realm_vs_rest, n = Inf)

## --- (e) Null model on the mean PC scores ------------------------------------

scores_mat_plot <- scores %>%
  select(Species, all_of(axes_to_plot)) %>%
  filter(if_all(all_of(axes_to_plot), is.finite)) %>%
  tibble::column_to_rownames("Species") %>%
  as.matrix()
colnames(scores_mat_plot) <- unname(axis_labels[colnames(scores_mat_plot)])
scores_mat_plot[, "PC1"] <- -scores_mat_plot[, "PC1"]

pool_tbl <- species_realm %>%
  filter(Species %in% rownames(scores_mat_plot)) %>%
  distinct(realm, Species)

realm_pools_mean <- split(pool_tbl$Species, pool_tbl$realm)
realm_pools_mean <- realm_pools_mean[names(eco_palette)]
realm_pools_mean[["World"]] <- rownames(scores_mat_plot)

used_sets <- bind_rows(
  df %>% distinct(Species, use, realm) %>% mutate(realm = as.character(realm)),
  scores %>%
    inner_join(uses_long, by = "Species") %>%
    filter(!is.na(use), used == 1) %>%
    distinct(Species, use) %>%
    mutate(realm = "World")
) %>%
  filter(Species %in% rownames(scores_mat_plot))

null_mean_scores <- purrr::map_dfr(names(realm_pools_mean), function(r) {

  M      <- scores_mat_plot[realm_pools_mean[[r]], , drop = FALSE]
  n_pool <- nrow(M)

  purrr::map_dfr(use_order, function(u) {

    sp  <- used_sets %>%
      filter(realm == r, use == u) %>%
      pull(Species) %>%
      unique() %>%
      intersect(rownames(M))
    n_u <- length(sp)

    if (n_u < MIN_N || n_u >= n_pool) {
      return(tibble(
        use = u, realm = r, axis = axes_all,
        n_sp = n_u, n_pool = n_pool,
        Observed = NA_real_, MeanRd = NA_real_, SdRd = NA_real_,
        CI025Rd = NA_real_, CI975Rd = NA_real_,
        SES = NA_real_, Pval = NA_real_, Nreps = 0L
      ))
    }

    obs <- colMeans(M[sp, , drop = FALSE])

    set.seed(realm_seed_from_name(SEED_MEAN, paste0(u, "_", r)))
    null_mat <- vapply(
      seq_len(B_REPS_MEAN),
      function(b) colMeans(M[sample.int(n_pool, n_u, replace = FALSE), , drop = FALSE]),
      numeric(ncol(M))
    )

    purrr::map_dfr(seq_len(nrow(null_mat)), function(j) {
      perm_stats(obs = obs[[j]], rand = null_mat[j, ]) %>%
        transmute(
          use = u, realm = r, axis = rownames(null_mat)[j],
          n_sp = n_u, n_pool = n_pool,
          Observed, MeanRd, SdRd, CI025Rd, CI975Rd, SES, Pval, Nreps
        )
    })
  })
}) %>%
  mutate(
    use   = factor(use, levels = use_order),
    realm = factor(realm, levels = c(names(eco_palette), "World")),
    axis  = factor(axis, levels = axes_all)
  )

null_mean_scores <- null_mean_scores %>%
  mutate(
    FDR_family = if_else(
      realm == "World",
      "World (all tests)",
      paste0("Realms | ", as.character(use), " | ", as.character(axis))
    )
  ) %>%
  group_by(FDR_family) %>%
  mutate(Padj = null_padj(Pval)) %>%
  ungroup() %>%
  mutate(
    Significant = null_significant(Padj),
    Direction = dplyr::recode(
      null_direction(SES, Padj),
      "Higher than random" = "Higher than expected",
      "Lower than random"  = "Lower than expected"
    )
  ) %>%
  arrange(axis, use, realm)

print(null_mean_scores, n = Inf)

print(
  null_mean_scores %>%
    filter(Significant) %>%
    count(axis, Direction),
  n = Inf
)

## --- (f) Null model on the dispersion of mean PC scores among realms ---------

# Dispersion = mean distance of the realm means to their centroid, on each axis
# and in the PC1-PC4 space. Null: in each realm, n_used species drawn at random
# from the regional pool. SES < 0 = realms more similar than expected.

realm_dispersion <- function(means_mat) {
  centred <- sweep(means_mat, 2, colMeans(means_mat))
  c(
    apply(abs(centred), 2, mean),
    "PC1-PC4" = mean(sqrt(rowSums(centred^2)))
  )
}

null_dispersion <- purrr::map_dfr(use_order, function(u) {

  sp_u <- purrr::map(names(eco_palette), function(r) {
    used_sets %>%
      filter(realm == r, use == u) %>%
      pull(Species) %>%
      unique() %>%
      intersect(realm_pools_mean[[r]])
  }) %>%
    setNames(names(eco_palette)) %>%
    purrr::keep(~ length(.x) >= MIN_N)

  realms_u <- names(sp_u)

  obs_means <- t(vapply(realms_u, function(r) colMeans(scores_mat_plot[sp_u[[r]], , drop = FALSE]),
                        numeric(ncol(scores_mat_plot))))
  obs <- realm_dispersion(obs_means)

  set.seed(realm_seed_from_name(SEED_MEAN, paste0(u, "_dispersion")))
  null_mat <- vapply(seq_len(B_REPS_MEAN), function(b) {
    rand_means <- t(vapply(realms_u, function(r) {
      colMeans(scores_mat_plot[sample(realm_pools_mean[[r]], length(sp_u[[r]])), , drop = FALSE])
    }, numeric(ncol(scores_mat_plot))))
    realm_dispersion(rand_means)
  }, numeric(length(obs)))

  purrr::map_dfr(seq_along(obs), function(j) {
    perm_stats(obs = obs[[j]], rand = null_mat[j, ]) %>%
      transmute(
        use = u, axis = names(obs)[j], n_realms = length(realms_u),
        Observed, MeanRd, SdRd, CI025Rd, CI975Rd, SES, Pval, Nreps
      )
  })
}) %>%
  mutate(
    use  = factor(use, levels = use_order),
    axis = factor(axis, levels = c(axes_all, "PC1-PC4"))
  ) %>%
  group_by(axis) %>%
  mutate(Padj = null_padj(Pval)) %>%
  ungroup() %>%
  mutate(
    Significant = null_significant(Padj),
    Direction = dplyr::recode(
      null_direction(SES, Padj),
      "Higher than random" = "More dispersed than expected",
      "Lower than random"  = "Less dispersed than expected"
    )
  ) %>%
  arrange(axis, use)

print(null_dispersion, n = Inf)

## --- (g) Tables --------------------------------------------------------------

mean_scores_table <- mean_scores_use_realm %>%
  transmute(
    Use        = as.character(use),
    Realm      = as.character(realm),
    Axis       = as.character(axis),
    n          = n,
    Mean       = round(mean, 3),
    SD         = round(sd, 3),
    SE         = round(se, 4),
    `CI 2.5%`  = round(ci_low, 3),
    `CI 97.5%` = round(ci_high, 3),
    Median     = round(median, 3)
  )

kw_realms_table <- kw_between_realms %>%
  transmute(
    Use         = as.character(use),
    Axis        = as.character(axis),
    `n realms`  = k,
    n           = n,
    `Kruskal H` = round(H, 2),
    df          = df,
    p           = fmt_p(Pval),
    `p (BH)`    = fmt_p(Padj),
    `eta2 (H)`  = round(eta2_H, 4)
  )

kw_uses_table <- kw_between_uses %>%
  transmute(
    Realm       = as.character(realm),
    Axis        = as.character(axis),
    `n uses`    = k,
    n           = n,
    `Kruskal H` = round(H, 2),
    df          = df,
    p           = fmt_p(Pval),
    `p (BH)`    = fmt_p(Padj),
    `eta2 (H)`  = round(eta2_H, 4)
  )

pairwise_realms_table <- pairwise_realms %>%
  transmute(
    Use           = as.character(use),
    Axis          = as.character(axis),
    Realm1        = group1,
    Realm2        = group2,
    n1            = n1,
    n2            = n2,
    `Mean 1`      = round(mean1, 3),
    `Mean 2`      = round(mean2, 3),
    `Mean diff`   = round(delta_mean, 3),
    p             = fmt_p(Pval),
    `p (BH)`      = fmt_p(Padj),
    `Cliff delta` = round(cliff_delta, 3),
    `Effect size` = effect
  )

pairwise_uses_table <- pairwise_uses %>%
  transmute(
    Realm         = as.character(realm),
    Axis          = as.character(axis),
    Use1          = group1,
    Use2          = group2,
    n1            = n1,
    n2            = n2,
    `Mean 1`      = round(mean1, 3),
    `Mean 2`      = round(mean2, 3),
    `Mean diff`   = round(delta_mean, 3),
    p             = fmt_p(Pval),
    `p (BH)`      = fmt_p(Padj),
    `Cliff delta` = round(cliff_delta, 3),
    `Effect size` = effect
  )

realm_vs_rest_table <- realm_vs_rest %>%
  transmute(
    Use           = as.character(use),
    Axis          = as.character(axis),
    Realm         = as.character(realm),
    `n realm`     = n_realm,
    `n rest`      = n_rest,
    `Mean realm`  = round(mean_realm, 3),
    `Mean rest`   = round(mean_rest, 3),
    `Mean diff`   = round(delta_mean, 3),
    p             = fmt_p(Pval),
    `p (BH)`      = fmt_p(Padj),
    `Cliff delta` = round(cliff_delta, 3),
    `Effect size` = effect
  )

null_mean_table <- null_mean_scores %>%
  transmute(
    Use              = as.character(use),
    Realm            = as.character(realm),
    Axis             = as.character(axis),
    `n used`         = n_sp,
    `n pool`         = n_pool,
    `Mean observed`  = round(Observed, 3),
    `Mean null`      = round(MeanRd, 3),
    `SD null`        = round(SdRd, 4),
    `Null CI 2.5%`   = round(CI025Rd, 3),
    `Null CI 97.5%`  = round(CI975Rd, 3),
    SES              = round(SES, 2),
    P                = fmt_p(Pval),
    `P (BH)`         = fmt_p(Padj),
    `FDR family`     = FDR_family,
    Direction        = Direction,
    B                = Nreps
  )

fmt_2 <- function(x) sprintf("%.2f", round(x, 2) + 0)

null_mean_table_science <- null_mean_scores %>%
  filter(!is.na(Pval)) %>%
  arrange(axis, use, realm) %>%
  transmute(
    Axis                 = as.character(axis),
    Use                  = as.character(use),
    Realm                = as.character(realm),
    `n used`             = n_sp,
    `n pool`             = n_pool,
    `Observed mean`      = fmt_2(Observed),
    `Null mean [95% CI]` = paste0(fmt_2(MeanRd), " [", fmt_2(CI025Rd), ", ", fmt_2(CI975Rd), "]"),
    SES                  = fmt_2(SES),
    `Adjusted P`         = fmt_p(Padj)
  )

null_dispersion_table_science <- null_dispersion %>%
  filter(!is.na(Pval)) %>%
  arrange(axis, use) %>%
  transmute(
    Axis                       = as.character(axis),
    Use                        = as.character(use),
    `Observed dispersion`      = fmt_2(Observed),
    `Null dispersion [95% CI]` = paste0(fmt_2(MeanRd), " [", fmt_2(CI025Rd), ", ", fmt_2(CI975Rd), "]"),
    SES                        = fmt_2(SES),
    `Adjusted P`               = fmt_p(Padj)
  )

print(null_dispersion_table_science, n = Inf, width = Inf)

# --- Figure -------------------------------------------------------------------

## --- (a) Density plot --------------------------------------------------------

p1 <- ggplot() +
  geom_density(
    data = df_long,
    aes(x = score_plot, color = realm, group = realm),
    linewidth = 0.7,
    adjust = density_adjust,
    alpha = 0.9
  ) +
  geom_density(
    data = world_long,
    aes(x = score_plot),
    linewidth = 0.9,
    linetype = "dashed",
    color = "black",
    adjust = density_adjust
  ) +
  facet_grid(axis ~ use, scales = "free_y") +
  scale_color_manual(values = eco_palette, drop = FALSE) +
  labs(
    x = "PC score",
    y = "Density",
    color = "Realm"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(p1)

## --- (b) Probability plot ----------------------------------------------------

p2_PC12 <- make_ridges(
  df_long    %>% filter(axis %in% axes_PC12),
  world_long %>% filter(axis %in% axes_PC12),
  axes_PC12, realm_levels, use_order, eco_palette
)
p2_PC34 <- make_ridges(
  df_long    %>% filter(axis %in% axes_PC34),
  world_long %>% filter(axis %in% axes_PC34),
  axes_PC34, realm_levels, use_order, eco_palette
)
p2_allPC <- make_ridges(df_long, world_long, axes_all, realm_levels, use_order, eco_palette)

print(p2_PC12)
print(p2_PC34)
print(p2_allPC)

## --- (c) Mean score plot -----------------------------------------------------

world_means <- mean_scores_use_realm %>%
  filter(realm == "World") %>%
  select(use, axis, world_mean = mean)

ses_flags <- null_mean_scores %>%
  filter(realm != "World") %>%
  select(use, realm, axis, Significant, Direction)

mean_scores_plot_df <- mean_scores_use_realm %>%
  filter(realm != "World") %>%
  mutate(realm = factor(as.character(realm), levels = rev(names(eco_palette)))) %>%
  left_join(ses_flags, by = c("use", "realm", "axis")) %>%
  mutate(point_fill = if_else(Significant, as.character(realm), NA_character_))

direction_df <- mean_scores_plot_df %>%
  filter(Significant, Direction %in% c("Higher than expected", "Lower than expected")) %>%
  mutate(tri_shape = if_else(Direction == "Higher than expected", 24L, 25L))

p3 <- make_p3_group(axes_PC12, mean_scores_plot_df, world_means, direction_df, eco_palette)
p4 <- make_p3_group(axes_PC34, mean_scores_plot_df, world_means, direction_df, eco_palette)

print(p3)
print(p4)

# --- Save ---------------------------------------------------------------------

saveRDS(list(df_long = df_long, world_long = world_long), "output/pca_scores_long_use_realm.rds")

readr::write_csv(table_main,           "output/skew_kurt_PC1_PC2.csv", na = "")
readr::write_csv(table_supp,            "output/skew_kurt_PC3_PC4_supplementary.csv", na = "")
readr::write_csv(mean_scores_table,     "output/mean_PC_scores_use_realm.csv", na = "")
readr::write_csv(mean_scores_wide,      "output/mean_PC_scores_use_realm_wide.csv", na = "")
readr::write_csv(kw_realms_table,       "output/mean_PC_kruskal_between_realms.csv", na = "")
readr::write_csv(kw_uses_table,         "output/mean_PC_kruskal_between_uses.csv", na = "")
readr::write_csv(pairwise_realms_table, "output/mean_PC_pairwise_realms.csv", na = "")
readr::write_csv(pairwise_uses_table,   "output/mean_PC_pairwise_uses.csv", na = "")
readr::write_csv(realm_vs_rest_table,   "output/mean_PC_realm_vs_rest.csv", na = "")
readr::write_csv(null_mean_table,       "output/mean_PC_null_model.csv", na = "")
readr::write_csv(null_mean_table_science, "output/mean_PC_null_model_science.csv", na = "")
readr::write_csv(null_dispersion,       "output/mean_PC_dispersion_null_model.csv", na = "")
readr::write_csv(null_dispersion_table_science, "output/mean_PC_dispersion_null_model_science.csv", na = "")

out_dir <- "figures/FigS03"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "curve_proba.png"), p2_PC12, width = 12, height = 6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "curve_proba.pdf"), p2_PC12, width = 12, height = 6, bg = "white")
ggsave(file.path(out_dir, "curve_proba_allPC.png"), p2_allPC, width = 12, height = 6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "curve_proba_allPC.pdf"), p2_allPC, width = 12, height = 6, bg = "white")
ggsave(file.path(out_dir, "curve_proba_PC34.png"), p2_PC34, width = 12, height = 6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "curve_proba_PC34.pdf"), p2_PC34, width = 12, height = 6, bg = "white")
ggsave(file.path(out_dir, "mean_PC_scores_use_realm_PC12.png"), p3, width = 12, height = 7, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "mean_PC_scores_use_realm_PC12.pdf"), p3, width = 12, height = 7, bg = "white")
ggsave(file.path(out_dir, "mean_PC_scores_use_realm_PC34.png"), p4, width = 12, height = 7, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "mean_PC_scores_use_realm_PC34.pdf"), p4, width = 12, height = 7, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
