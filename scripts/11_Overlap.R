# --- 11_Overlap ---------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait          <- readRDS("dataPrepared/pca_trait.rds")
tpd_trait          <- readRDS("dataPrepared/tpd_trait.rds")
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")

## --- (a) Parameters ----------------------------------------------------------

target_uses <- c("Fisheries", "Aquaculture", "Aquarium", "game_fish", "all_uses")

usage_recoding <- c(
  "game_fish" = "Game fish",
  "all_uses"  = "All uses"
)

usage_order <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish", "All uses")

realm_order <- c(
  "Neotropic",
  "Afrotropic",
  "Indo-Malay",
  "Australasia",
  "Nearctic",
  "Palearctic"
)

sig_levels <- c(
  "Higher than random (P BH < 0.05)",
  "Not different from random",
  "Lower than random (P BH < 0.05)"
)

sig_palette <- c(
  "Higher than random (P BH < 0.05)" = unname(eco_palette["Afrotropic"]),
  "Not different from random"      = "grey92",
  "Lower than random (P BH < 0.05)"  = unname(eco_palette["Neotropic"])
)

FIG_WIDTH_MM <- 183
MARGIN_MM    <- 2
SPACING_MM   <- 4

TITLE_PT <- 8
TEXT_PT  <- 6
TICK_PT  <- 5
CELL_PT  <- 5

# Network figure (supplementary): pseudo-geographic node and label positions
NET_HEIGHT_MM <- 110

net_nodes <- tribble(
  ~Realm,        ~x,    ~y,   ~lab_x, ~lab_y, ~hjust,
  "Nearctic",    -1.9,   1.0,  -1.9,    1.32,   0.5,
  "Palearctic",   0.9,   1.2,   0.9,    1.52,   0.5,
  "Neotropic",   -1.3,  -1.0,  -1.3,   -1.32,   0.5,
  "Afrotropic",   0.2,  -0.3,   0.2,   -0.62,   0.5,
  "Indo-Malay",   1.9,   0.1,   2.15,   0.1,    0,
  "Australasia",  2.3,  -1.2,   2.3,   -1.52,   0.5
)

B_REPS_OVERLAP   <- 999L
SEED_OVERLAP     <- 42L
OVERLAP_SES_FILE <- "output/overlap_ecoregion_ses_pvalues.rds"

valid_species        <- names(tpd_trait$TPDs)
all_required_species <- names(tpd_trait$TPDs)

## --- (b) Filter --------------------------------------------------------------

GloBasinFish_filtered <- GloBasinFish_clean %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    !is.na(Ecoregion), Ecoregion != "",
    !is.na(Species), Species != ""
  )

# --- TPDc and dissimilarity per use -------------------------------------------

results_by_usage <- map(target_uses, function(u) {
  message("Processing usage: ", u)

  sampUnit_mat <- build_sampUnit_for_usage(
    dat                  = GloBasinFish_filtered,
    usage_col            = u,
    valid_species        = valid_species,
    all_required_species = all_required_species
  )

  if (is.null(sampUnit_mat)) {
    return(list(
      usage = u, sampUnit = NULL, tpdc = NULL, dissim = NULL,
      P_non_shared = NULL, P_shared = NULL
    ))
  }

  tpdc_res   <- TPDc_large(TPDs = tpd_trait, sampUnit = sampUnit_mat)
  dissim_res <- dissim_large(tpdc_res)

  list(
    usage        = u,
    sampUnit     = sampUnit_mat,
    tpdc         = tpdc_res,
    dissim       = dissim_res,
    P_non_shared = dissim_res$communities$P_non_shared,
    P_shared     = dissim_res$communities$P_shared
  )
})

names(results_by_usage) <- target_uses

## --- (a) Long format ---------------------------------------------------------

P_non_shared_long <- map_dfr(
  target_uses,
  ~ p_non_shared_to_long(results_by_usage[[.x]]$P_non_shared, usage_col = .x)
) %>%
  filter(Community_1 != Community_2)

P_shared_long <- map_dfr(
  target_uses,
  ~ p_shared_to_long(
    P_shared     = results_by_usage[[.x]]$P_shared,
    P_non_shared = results_by_usage[[.x]]$P_non_shared,
    usage_col    = .x
  )
) %>%
  filter(Community_1 != Community_2)

# --- Null model ---------------------------------------------------------------

if (!file.exists(OVERLAP_SES_FILE)) {
  realm_pools <- build_realm_species_pool(
    GloBasinFish_filtered,
    valid_species = valid_species
  )

  overlap_ses_raw <- run_null_overlap_all_usages(
    target_uses      = target_uses,
    results_by_usage = results_by_usage,
    TPDs             = tpd_trait,
    realm_pools      = realm_pools,
    B                = B_REPS_OVERLAP,
    seed             = SEED_OVERLAP,
    verbose          = TRUE
  ) %>%
    mutate(
      Usage = factor(
        dplyr::recode(Usage, !!!usage_recoding, .default = Usage),
        levels = usage_order
      )
    ) %>%
    arrange(Metric, Usage, Community_1, Community_2)

  saveRDS(overlap_ses_raw, OVERLAP_SES_FILE)
}

overlap_ses_tbl <- readRDS(OVERLAP_SES_FILE) %>%
  # BH family: the 15 realm pairs of one use and one metric
  group_by(Usage, Metric) %>%
  mutate(Padj = null_padj(Pval)) %>%
  ungroup() %>%
  mutate(
    Significant = null_significant(Padj),
    Direction   = null_direction(SES, Padj)
  )

## --- (a) Summary -------------------------------------------------------------

overlap_summary <- overlap_ses_tbl %>%
  filter(Metric == "P_shared", is.finite(Observed), Usage != "All uses") %>%
  summarise(
    n    = n(),
    mean = mean(Observed) * 100,
    sd   = sd(Observed) * 100,
    se   = sd(Observed) / sqrt(n()) * 100,
    min  = min(Observed) * 100,
    max  = max(Observed) * 100
  )

cat(sprintf(
  "Mean overlap between realms (per use): %.1f ± %.1f%% (SD; n = %d realm pairs x uses; range %.1f-%.1f%%)\n",
  overlap_summary$mean, overlap_summary$sd, overlap_summary$n,
  overlap_summary$min, overlap_summary$max
))

## --- (b) Table ---------------------------------------------------------------

overlap_ses_table <- overlap_ses_tbl %>%
  transmute(
    Usage           = as.character(Usage),
    Metric          = Metric,
    Realm1          = Community_1,
    Realm2          = Community_2,
    Observed        = round(Observed, 3),
    `Mean null`     = round(MeanRd, 3),
    `SD null`       = round(SdRd, 4),
    `Null CI 2.5%`  = round(CI025Rd, 3),
    `Null CI 97.5%` = round(CI975Rd, 3),
    SES             = round(SES, 2),
    P               = fmt_p(Pval),
    `P (BH)`        = fmt_p(Padj),
    Direction       = Direction,
    B               = Nreps
  )

fmt_2 <- function(x) sprintf("%.2f", round(x, 2) + 0)

realm_abbr <- c(
  "Neotropic"   = "NEO",
  "Afrotropic"  = "AFR",
  "Indo-Malay"  = "IND",
  "Australasia" = "AUS",
  "Nearctic"    = "NEA",
  "Palearctic"  = "PAL"
)

# Shared functional space only; realm pairs ordered as in the figure
overlap_table_science <- overlap_ses_tbl %>%
  filter(Metric == "P_shared", !is.na(Pval)) %>%
  mutate(
    i1 = match(Community_1, realm_order),
    i2 = match(Community_2, realm_order),
    Realm1 = realm_order[pmin(i1, i2)],
    Realm2 = realm_order[pmax(i1, i2)]
  ) %>%
  distinct(Usage, Realm1, Realm2, .keep_all = TRUE) %>%
  arrange(Usage, pmin(i1, i2), pmax(i1, i2)) %>%
  transmute(
    Use                     = as.character(Usage),
    `Realm 1`               = unname(realm_abbr[Realm1]),
    `Realm 2`               = unname(realm_abbr[Realm2]),
    `Observed overlap`      = fmt_2(Observed),
    `Null overlap [95% CI]` = paste0(fmt_2(MeanRd), " [", fmt_2(CI025Rd), ", ", fmt_2(CI975Rd), "]"),
    SES                     = fmt_2(SES),
    `Adjusted P`            = fmt_p(Padj)
  )

print(overlap_table_science, n = Inf, width = Inf)

fmt_1 <- function(x) sprintf("%.1f", round(x, 1) + 0)

# Mean overlap across the 15 realm pairs of each use (%)
overlap_use_table_science <- overlap_ses_tbl %>%
  filter(Metric == "P_shared", is.finite(Observed)) %>%
  group_by(Usage) %>%
  summarise(
    n    = n(),
    mean = mean(Observed) * 100,
    sd   = sd(Observed) * 100,
    min  = min(Observed) * 100,
    max  = max(Observed) * 100,
    .groups = "drop"
  ) %>%
  arrange(Usage) %>%
  transmute(
    Use                     = as.character(Usage),
    `n pairs`               = n,
    `Mean overlap ± SD (%)` = paste0(fmt_1(mean), " ± ", fmt_1(sd)),
    `Range (%)`             = paste0(fmt_1(min), "–", fmt_1(max))
  )

print(overlap_use_table_science, n = Inf, width = Inf)

# --- Figure -------------------------------------------------------------------

## --- (a) Data ----------------------------------------------------------------

# Lower triangle: observed proportion of shared functional space;
# upper triangle (mirror cell of the same realm pair): SES of the null model.
pair_data <- overlap_ses_tbl %>%
  filter(Metric == "P_shared", is.finite(Observed)) %>%
  mutate(
    i1 = match(Community_1, realm_order),
    i2 = match(Community_2, realm_order)
  ) %>%
  filter(!is.na(i1), !is.na(i2), i1 != i2) %>%
  transmute(
    Usage,
    lo = realm_order[pmin(i1, i2)],
    hi = realm_order[pmax(i1, i2)],
    P_shared = Observed,
    SES,
    sig = factor(
      case_when(
        Direction == "Higher than random" ~ "Higher than random (P BH < 0.05)",
        Direction == "Lower than random"  ~ "Lower than random (P BH < 0.05)",
        TRUE                              ~ "Not different from random"
      ),
      levels = sig_levels
    )
  ) %>%
  distinct(Usage, lo, hi, .keep_all = TRUE)

heat_data <- bind_rows(
  pair_data %>% mutate(x = lo, y = hi, label = formatC(P_shared, format = "f", digits = 2)),
  pair_data %>% mutate(x = hi, y = lo, label = ifelse(is.finite(SES), formatC(SES, format = "f", digits = 1), "NA"))
) %>%
  mutate(
    x         = factor(x, levels = realm_order),
    y         = factor(y, levels = rev(realm_order)),
    label_col = ifelse(sig == "Not different from random", "grey20", "white"),
    label_face = ifelse(sig == "Not different from random", "plain", "bold")
  )

## --- (b) Panels --------------------------------------------------------------

theme_fig <- theme_minimal(base_size = TEXT_PT) +
  theme(
    plot.title          = element_text(size = TITLE_PT, face = "bold", margin = margin(b = 1, unit = "mm")),
    plot.title.position = "plot",
    plot.margin         = margin(t = 0, r = SPACING_MM, b = SPACING_MM, l = 0, unit = "mm"),
    panel.grid          = element_blank(),
    axis.ticks          = element_blank(),
    axis.text           = element_text(size = TICK_PT, colour = "grey30"),
    axis.text.x         = element_text(angle = 45, hjust = 1, vjust = 1),
    legend.title        = element_text(size = TEXT_PT, colour = "grey20", margin = margin(b = 1.5, unit = "mm")),
    legend.text         = element_text(size = TEXT_PT, colour = "grey20"),
    legend.key.size     = unit(3, "mm")
  )

fig_annotation <- plot_annotation(
  theme = theme(plot.margin = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm"))
)

panels <- purrr::imap(usage_order, function(u, i) {
  ggplot(filter(heat_data, Usage == u), aes(x = x, y = y, fill = sig)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = label, colour = label_col, fontface = label_face),
              size = CELL_PT / .pt, show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_manual(values = sig_palette, drop = FALSE, guide = "none") +
    scale_x_discrete(drop = FALSE, expand = expansion(0)) +
    scale_y_discrete(drop = FALSE, expand = expansion(0)) +
    coord_fixed() +
    labs(title = paste0(letters[i], "  ", u), x = NULL, y = NULL) +
    theme_fig +
    if (i %% 3 != 1) theme(axis.text.y = element_blank()) else NULL
})

## --- (c) Layout --------------------------------------------------------------

# First pass: fixed extent (titles, axes, margins) to size the square panels
build_fig <- function(panel_w_mm = NULL) {
  layout <- if (is.null(panel_w_mm)) {
    plot_layout(ncol = 3)
  } else {
    plot_layout(
      ncol    = 3,
      widths  = unit(panel_w_mm, "mm"),
      heights = unit(panel_w_mm, "mm")
    )
  }
  wrap_plots(panels) + layout + fig_annotation
}

panel_w_mm <- (FIG_WIDTH_MM - measure_fixed_extent(build_fig(), FIG_WIDTH_MM)$width_mm) / 3

fig <- build_fig(panel_w_mm)

FIG_HEIGHT_MM <- measure_fixed_extent(fig, FIG_WIDTH_MM)$height_mm

print(fig)

## --- (d) Network (supplementary) ---------------------------------------------

# Edge width: proportion of shared space; edge colour: null-model significance
net_edges <- pair_data %>%
  left_join(net_nodes %>% select(Realm, x, y), by = c("lo" = "Realm")) %>%
  left_join(net_nodes %>% select(Realm, xend = x, yend = y), by = c("hi" = "Realm")) %>%
  mutate(Usage = factor(as.character(Usage), levels = usage_order)) %>%
  arrange(sig != "Not different from random", P_shared)   # significant edges on top

net_nodes_use <- tidyr::crossing(net_nodes, Usage = factor(usage_order, levels = usage_order))

net_strips <- setNames(paste0(letters[seq_along(usage_order)], "  ", usage_order), usage_order)

net_palette <- replace(sig_palette, "Not different from random", "grey80")

fig_network <- ggplot() +
  geom_curve(
    data = net_edges,
    aes(x = x, y = y, xend = xend, yend = yend, colour = sig, linewidth = P_shared),
    curvature = 0.15, lineend = "round"
  ) +
  geom_point(data = net_nodes_use, aes(x = x, y = y, fill = Realm),
             shape = 21, size = 5, colour = "white", stroke = 0.8) +
  geom_text(data = net_nodes_use, aes(x = lab_x, y = lab_y, label = Realm, hjust = hjust),
            size = TEXT_PT / .pt, colour = "grey20", fontface = "bold") +
  scale_colour_manual(values = net_palette, drop = FALSE, name = NULL) +
  scale_linewidth_continuous(range = c(0.2, 3), limits = c(0, 0.55), breaks = c(0.1, 0.3, 0.5),
                             name = "Proportion of\nshared space") +
  scale_fill_manual(values = eco_palette, guide = "none") +
  facet_wrap(~ Usage, ncol = 3, labeller = as_labeller(net_strips)) +
  coord_fixed(xlim = c(-2.5, 2.9), ylim = c(-1.6, 1.6), clip = "off") +
  guides(
    colour    = guide_legend(order = 1, override.aes = list(linewidth = 1.2)),
    linewidth = guide_legend(order = 2, override.aes = list(colour = "grey40"))
  ) +
  theme_void(base_size = TEXT_PT) +
  theme(
    strip.text             = element_text(size = TITLE_PT, face = "bold", hjust = 0,
                                          margin = margin(b = 1, unit = "mm")),
    panel.spacing          = unit(SPACING_MM, "mm"),
    legend.position        = "inside",
    legend.position.inside = c(0.84, 0.25),
    legend.text            = element_text(size = TEXT_PT, colour = "grey20"),
    legend.title           = element_text(size = TEXT_PT, colour = "grey20"),
    legend.key.width       = unit(6, "mm"),
    legend.spacing.y       = unit(2, "mm"),
    plot.margin            = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm")
  )

print(fig_network)

# --- Save ---------------------------------------------------------------------

out_dir <- "figures/Fig3"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

saveRDS(P_non_shared_long, "output/P_non_shared_by_usage_long.rds")
saveRDS(P_shared_long,     "output/P_shared_by_usage_long.rds")
readr::write_csv(overlap_ses_table, "output/overlap_ecoregion_ses_pvalues.csv", na = "")
readr::write_csv(overlap_table_science, "output/overlap_ecoregion_ses_science.csv", na = "")
readr::write_excel_csv(overlap_use_table_science, "output/overlap_mean_by_use_science.csv", na = "")

ggsave(file.path(out_dir, "overlap_pshared_significance.pdf"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", bg = "white",
       device = cairo_pdf)
ggsave(file.path(out_dir, "overlap_pshared_significance.png"), fig,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm", dpi = 300, bg = "white")

ggsave(file.path(out_dir, "overlap_pshared_network.pdf"), fig_network,
       width = FIG_WIDTH_MM, height = NET_HEIGHT_MM, units = "mm", bg = "white")
ggsave(file.path(out_dir, "overlap_pshared_network.png"), fig_network,
       width = FIG_WIDTH_MM, height = NET_HEIGHT_MM, units = "mm", dpi = 300, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
