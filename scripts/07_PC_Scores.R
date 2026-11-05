# --- 07_PC_Scores -------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- readRDS("dataPrepared/pca_trait.rds")
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")

## --- (a) Parameters ----------------------------------------------------------

use_order <- c("Fisheries", "Aquarium", "Aquaculture", "Game fish")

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

TABLE_FONT <- "Times New Roman"
TABLE_PT   <- 9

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

## --- (b) Null model on the mean PC scores ------------------------------------

# Read by 09_Core.R and 10_Core_PC34.R, and used for the mean score figure.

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
    Significant = null_significant(Pval),
    Direction = dplyr::recode(
      null_direction(Pval),
      "Higher than random" = "Higher than expected",
      "Lower than random"  = "Lower than expected"
    )
  ) %>%
  arrange(axis, use, realm)

## --- (c) Shift of the realm means from 0 -------------------------------------

# One-sample t-test of the realm means against 0 (centre of the global morphospace),
# one realm = one replicate. The sign of the mean gives the side of 0.

realm_shift <- purrr::map_dfr(use_order, function(u) {

  sp_u <- purrr::map(names(eco_palette), function(r) {
    used_sets %>%
      filter(realm == r, use == u) %>%
      pull(Species) %>%
      unique() %>%
      intersect(realm_pools_mean[[r]])
  }) %>%
    setNames(names(eco_palette)) %>%
    purrr::keep(~ length(.x) >= MIN_N)

  means_mat <- t(vapply(names(sp_u), function(r) colMeans(scores_mat_plot[sp_u[[r]], , drop = FALSE]),
                        numeric(ncol(scores_mat_plot))))

  purrr::map_dfr(colnames(means_mat), function(ax) {
    x  <- means_mat[, ax]
    tt <- t.test(x, mu = 0)
    tibble(
      use = u, axis = ax, n_realms = length(x),
      Mean  = unname(tt$estimate),
      CI025 = tt$conf.int[1],
      CI975 = tt$conf.int[2],
      t     = unname(tt$statistic),
      df    = unname(tt$parameter),
      Pval  = tt$p.value,
      n_pos = sum(x > 0)
    )
  })
}) %>%
  mutate(
    use         = factor(use, levels = use_order),
    axis        = factor(axis, levels = axes_all),
    Significant = Pval < 0.05,
    Direction   = case_when(
      !Significant ~ "Not different from 0",
      Mean > 0     ~ "Positive",
      TRUE         ~ "Negative"
    )
  ) %>%
  arrange(axis, use)

print(realm_shift, n = Inf)

## --- (d) Tables --------------------------------------------------------------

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
    Direction        = Direction,
    B                = Nreps
  )

fmt_2 <- function(x) sprintf("%.2f", round(x, 2) + 0)

realm_shift_table_science <- realm_shift %>%
  transmute(
    Axis                            = as.character(axis),
    Use                             = as.character(use),
    `n realms`                      = n_realms,
    `Mean of realm means [95% CI]`  = paste0(fmt_2(Mean), " [", fmt_2(CI025), ", ", fmt_2(CI975), "]"),
    t                               = fmt_2(t),
    df                              = df,
    P                               = fmt_p(Pval),
    Direction                       = Direction,
    `Realms > 0 / < 0`              = paste0(n_pos, " / ", n_realms - n_pos)
  )

print(realm_shift_table_science, n = Inf, width = Inf)

## --- (e) Word table ----------------------------------------------------------

fmt_2_minus <- function(x) sub("^-", "−", fmt_2(x))

n_realms_t <- unique(realm_shift$n_realms)
df_t       <- unique(realm_shift$df)
stopifnot(length(n_realms_t) == 1, length(df_t) == 1)

shift_df <- realm_shift %>%
  arrange(axis, use) %>%
  transmute(
    Axis  = as.character(axis),
    Use   = as.character(use),
    Mean  = paste0(fmt_2_minus(Mean), " [", fmt_2_minus(CI025), ", ", fmt_2_minus(CI975), "]"),
    t     = fmt_2_minus(t),
    P     = fmt_p(Pval),
    Signs = paste0(n_pos, " / ", n_realms - n_pos),
    sig   = Significant
  ) %>%
  mutate(first = !duplicated(Axis), Axis = if_else(first, Axis, ""))

sig_i   <- which(shift_df$sig)
first_i <- which(shift_df$first)
shift_df <- shift_df %>% select(-sig, -first)

bd_thick <- officer::fp_border(color = "black", width = 1)
bd_thin  <- officer::fp_border(color = "black", width = 0.75)
bd_hair  <- officer::fp_border(color = "#A6A6A6", width = 0.5)

ft_shift <- flextable::flextable(shift_df) %>%
  flextable::set_header_labels(
    Axis = "Axis", Use = "Use", Mean = "Mean of realm means [95% CI]",
    t = paste0("t (df = ", df_t, ")"), P = "P", Signs = "Realms > 0 / < 0"
  ) %>%
  flextable::border_remove() %>%
  flextable::font(fontname = TABLE_FONT, part = "all") %>%
  flextable::fontsize(size = TABLE_PT, part = "all") %>%
  flextable::bold(part = "header") %>%
  flextable::bold(i = first_i, j = "Axis", part = "body") %>%
  flextable::bold(i = sig_i, j = c("Mean", "t", "P"), part = "body") %>%
  flextable::align(j = c("Axis", "Use"), align = "left", part = "all") %>%
  flextable::align(j = c("Mean", "t", "P", "Signs"), align = "center", part = "all") %>%
  flextable::padding(padding.top = 2, padding.bottom = 2, part = "all") %>%
  flextable::hline_top(border = bd_thick, part = "header") %>%
  flextable::hline_bottom(border = bd_thin, part = "header") %>%
  flextable::hline(i = first_i[-1] - 1, border = bd_hair, part = "body") %>%
  flextable::hline_bottom(border = bd_thick, part = "body") %>%
  flextable::width(j = c("Axis", "Use", "Mean", "t", "P", "Signs"),
                   width = c(0.6, 1.0, 2.0, 0.9, 0.8, 1.2)) %>%
  flextable::set_table_properties(layout = "fixed", align = "center")

txt_bold <- officer::fp_text(font.family = TABLE_FONT, font.size = 10, bold = TRUE)
txt_main <- officer::fp_text(font.family = TABLE_FONT, font.size = 10)
par_cap  <- officer::fp_par(text.align = "justify", padding.bottom = 8, line_spacing = 1.1)

shift_caption <- officer::fpar(
  officer::ftext("Table SX. ", txt_bold),
  officer::ftext("Shift of the realm mean PC scores of used species from the centre of the global morphospace. ",
                 txt_bold),
  officer::ftext(paste0(
    "For each use and PC axis, the mean score of used species was computed in each of the ", n_realms_t,
    " realms, and these realm means were compared with 0 (centre of the global morphospace) using a ",
    "one-sample t-test, with one realm as one replicate (n = ", n_realms_t, "). ",
    "Only native, extant species were considered, and realms with fewer than ", MIN_N,
    " used species were excluded. ",
    "The sign of the mean indicates the side of the axis towards which used species are shifted; ",
    "PC1 scores are sign-reversed for consistency with the figures. ",
    "Realms > 0 / < 0 gives the number of realms whose mean lies on each side of 0. ",
    "Values in bold: P < 0.05."
  ), txt_main),
  fp_p = par_cap
)

shift_doc <- officer::read_docx() %>%
  officer::body_add_fpar(shift_caption) %>%
  flextable::body_add_flextable(ft_shift, align = "center")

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

readr::write_csv(null_mean_table,           "output/mean_PC_null_model.csv", na = "")
readr::write_csv(realm_shift,               "output/mean_PC_realm_shift_ttest.csv", na = "")
readr::write_csv(realm_shift_table_science, "output/mean_PC_realm_shift_ttest_science.csv", na = "")

print(shift_doc, target = "output/Table_PC_realm_shift_ttest.docx")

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
