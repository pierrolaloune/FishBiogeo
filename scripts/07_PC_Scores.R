# --- 07_PC_Scores -------------------------------------------------------------

# Position of the used species on each PC axis (Fig. 3B, fig. S1B): mean score
# of the used species of each realm against random draws among the native
# species of the realm, and one-sample t-test of the six realm means against 0
# (centre of the global morphospace). PC1 is sign-reversed (high = large body).

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
pca_trait     <- flip_pc1(readRDS("dataPrepared/pca_trait.rds"))

## --- (a) Parameters ----------------------------------------------------------

AXES   <- c("PC1", "PC2", "PC3", "PC4")
MIN_N  <- 20   # realm x use combinations with fewer used species are not tested

TABLE_FONT <- "Times New Roman"
TABLE_PT   <- 9

## --- (b) Scores --------------------------------------------------------------

scores <- pca_trait$traits_scores[, paste0("Comp.", 1:4)] %>%
  as.matrix() %>%
  `colnames<-`(AXES)

# World: all species of the PCA with the use
used_realm <- usage_long(species_realm)
used_world <- pca_trait$uses %>%
  rownames_to_column("Species") %>%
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

# Pool of each realm: all its native species; pool of the world: all species of the PCA
pools <- c(lapply(setNames(REALMS, REALMS), function(r) species_realm$Species[species_realm$Realm == r]),
           list(World = rownames(scores)))

# --- Mean PC scores -----------------------------------------------------------

mean_scores <- bind_rows(scores_realm, scores_world) %>%
  group_by(Usage, Realm, Axis) %>%
  summarise(n = n(), mean = mean(Score), sd = sd(Score), .groups = "drop") %>%
  mutate(
    ci_low  = mean - qt(0.975, df = pmax(n - 1, 1)) * sd / sqrt(n),
    ci_high = mean + qt(0.975, df = pmax(n - 1, 1)) * sd / sqrt(n)
  )

## --- (a) Null model: draws among the native species of the realm -------------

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
    Direction = null_direction(Pval),
    Usage     = factor(Usage, levels = USAGES),
    Realm     = factor(Realm, levels = c(REALMS, "World")),
    Axis      = factor(Axis, levels = AXES)
  ) %>%
  arrange(Axis, Usage, Realm)

## --- (b) Shift of the realm means from 0 -------------------------------------

# One realm = one replicate; the sign of the mean gives the side of 0
realm_shift <- null_mean %>%
  filter(Realm != "World", n_sp >= MIN_N) %>%
  group_by(Usage, Axis) %>%
  group_modify(function(d, key) {
    tt <- t.test(d$Observed, mu = 0)
    tibble(n_realms = nrow(d), Mean = unname(tt$estimate), CI025 = tt$conf.int[1], CI975 = tt$conf.int[2],
           t = unname(tt$statistic), df = unname(tt$parameter), Pval = tt$p.value, n_pos = sum(d$Observed > 0))
  }) %>%
  ungroup() %>%
  mutate(Direction = case_when(Pval >= 0.05 ~ "Not different from 0", Mean > 0 ~ "Positive", TRUE ~ "Negative")) %>%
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

## --- (a) Word table of the t-tests -------------------------------------------

minus <- function(x) sub("^-", "−", fmt_num(x))

stopifnot(n_distinct(realm_shift$n_realms) == 1, n_distinct(realm_shift$df) == 1)
n_realms_t <- realm_shift$n_realms[1]

shift_df <- realm_shift %>%
  transmute(
    Axis  = as.character(Axis),
    Usage = as.character(Usage),
    Mean  = paste0(minus(Mean), " [", minus(CI025), ", ", minus(CI975), "]"),
    t     = minus(t),
    P     = fmt_p(Pval),
    Signs = paste0(n_pos, " / ", n_realms - n_pos),
    sig   = Pval < 0.05
  ) %>%
  mutate(first = !duplicated(Axis), Axis = if_else(first, Axis, ""))

sig_i    <- which(shift_df$sig)
first_i  <- which(shift_df$first)
shift_df <- shift_df %>% select(-sig, -first)

ft_shift <- flextable::flextable(shift_df) %>%
  flextable::set_header_labels(Mean = "Mean of realm means [95% CI]",
                               t = paste0("t (df = ", realm_shift$df[1], ")"), Signs = "Realms > 0 / < 0") %>%
  flextable::border_remove() %>%
  flextable::font(fontname = TABLE_FONT, part = "all") %>%
  flextable::fontsize(size = TABLE_PT, part = "all") %>%
  flextable::bold(part = "header") %>%
  flextable::bold(i = first_i, j = "Axis", part = "body") %>%
  flextable::bold(i = sig_i, j = c("Mean", "t", "P"), part = "body") %>%
  flextable::align(j = c("Axis", "Usage"), align = "left", part = "all") %>%
  flextable::align(j = c("Mean", "t", "P", "Signs"), align = "center", part = "all") %>%
  flextable::padding(padding.top = 2, padding.bottom = 2, part = "all") %>%
  flextable::hline_top(border = officer::fp_border(width = 1), part = "header") %>%
  flextable::hline_bottom(border = officer::fp_border(width = 0.75), part = "header") %>%
  flextable::hline(i = first_i[-1] - 1, border = officer::fp_border(color = "#A6A6A6", width = 0.5), part = "body") %>%
  flextable::hline_bottom(border = officer::fp_border(width = 1), part = "body") %>%
  flextable::width(j = c("Axis", "Usage", "Mean", "t", "P", "Signs"), width = c(0.6, 1.0, 2.0, 0.9, 0.8, 1.2)) %>%
  flextable::set_table_properties(layout = "fixed", align = "center")

txt_bold <- officer::fp_text(font.family = TABLE_FONT, font.size = 10, bold = TRUE)
txt_main <- officer::fp_text(font.family = TABLE_FONT, font.size = 10)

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
  fp_p = officer::fp_par(text.align = "justify", padding.bottom = 8, line_spacing = 1.1)
)

shift_doc <- officer::read_docx() %>%
  officer::body_add_fpar(shift_caption) %>%
  flextable::body_add_flextable(ft_shift, align = "center")

# --- Figures (extra) ----------------------------------------------------------

## --- (a) Distributions of the PC scores ----------------------------------------

for (axes in list(c("PC1", "PC2"), c("PC3", "PC4"))) {
  save_figure(
    plot_ridges(scores_realm %>% filter(Axis %in% axes), scores_world %>% filter(Axis %in% axes), axes, USAGES),
    paste0("PC_scores_", paste(axes, collapse = "")), 305, 152, dir = "figures/Extra"
  )
}

## --- (b) Mean PC scores ------------------------------------------------------

mean_plot_df <- mean_scores %>%
  filter(Realm != "World") %>%
  left_join(null_mean %>% transmute(Usage = as.character(Usage), Realm = as.character(Realm),
                                    Axis = as.character(Axis), Direction),
            by = c("Usage", "Realm", "Axis")) %>%
  mutate(Realm      = factor(Realm, levels = rev(REALMS)),
         Usage      = factor(Usage, levels = USAGES),
         point_fill = if_else(Direction != "Not different from random", as.character(Realm), NA_character_))

world_means <- mean_scores %>%
  filter(Realm == "World") %>%
  transmute(Usage = factor(Usage, levels = USAGES), Axis, world_mean = mean)

direction_df <- mean_plot_df %>%
  filter(Direction %in% c("Higher than random", "Lower than random")) %>%
  mutate(tri_shape = if_else(Direction == "Higher than random", 24L, 25L))

for (axes in list(c("PC1", "PC2"), c("PC3", "PC4"))) {
  save_figure(plot_mean_scores(axes, mean_plot_df, world_means, direction_df),
              paste0("PC_mean_scores_", paste(axes, collapse = "")), 305, 178, dir = "figures/Extra")
}

# --- Save ---------------------------------------------------------------------

saveRDS(list(realm = scores_realm, world = scores_world), "output/pc_scores_long.rds")
saveRDS(null_mean, "output/pc_mean_null.rds")
write_csv(table_mean_null, "output/Table_pc_mean_null.csv", na = "")
write_csv(realm_shift,     "output/pc_realm_shift_ttest.csv", na = "")
write_csv(table_shift,     "output/Table_pc_realm_shift_ttest.csv", na = "")
print(shift_doc, target = "output/Table_pc_realm_shift_ttest.docx")

# --- Session ------------------------------------------------------------------

sessionInfo()
