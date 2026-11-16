# --- 05_Overlap ---------------------------------------------------------------

# Fig. 2: morphological overlap (Pshared) between the species used in each pair
# of realms, with a null model drawing the species in the global pool of the use
# (run in parallel; the results do not depend on the number of cores).

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
tpd_trait     <- readRDS("dataPrepared/tpd_trait.rds")

## --- (a) Parameters ----------------------------------------------------------

REALM_ABBR <- c(Afrotropic = "AFR", Australasia = "AUS", `Indo-Malay` = "IND",
                Nearctic = "NEA", Neotropic = "NEO", Palearctic = "PAL")

# Network: pseudo-geographic node positions; side = label position
NET_NODES <- tribble(
  ~Realm,        ~x,    ~y,   ~side,
  "Nearctic",    -1.9,   1.0,  "top",
  "Palearctic",   0.9,   1.2,  "top",
  "Neotropic",   -1.3,  -1.0,  "bottom",
  "Afrotropic",   0.2,  -0.3,  "bottom",
  "Indo-Malay",   1.9,   0.1,  "right",
  "Australasia",  2.3,  -1.2,  "bottom"
)
NET_XLIM <- c(-2.5, 2.9)
NET_YLIM <- c(-1.7, 1.7)

EDGE_CURVATURE <- 0.15
EDGE_CURVATURE_CUSTOM <- tribble(   # edges bent more to clear another node
  ~Realm_1,      ~Realm_2,     ~curvature,
  "Australasia", "Palearctic",  0.4
)

NODE_SIZE_MAX <- 18    # point size of a node at 100 %; node area proportional to %
NODE_STROKE   <- 0.8
LABEL_GAP_MM  <- 0.6   # gap between node edge and realm name
MARGIN_MM     <- 2
SPACING_MM    <- 4
CELL_PT       <- 5
HEAT_WIDTH_MM <- 120

## --- (b) Species used in each realm ------------------------------------------

species_by_realm <- usage_long(species_realm) %>%
  split(.$Usage) %>%
  lapply(function(d) lapply(setNames(REALMS, REALMS), function(r) unique(d$Species[d$Realm == r])))
species_by_realm <- species_by_realm[USAGES]

# --- Share of the global morphospace of each use ------------------------------

# Occupied cells of the realm / occupied cells of all species of the use worldwide
sp_cells <- species_cells(tpd_trait)

node_pct <- purrr::imap_dfr(species_by_realm, function(sp_r, u) {
  n_global <- length(cells_of(unlist(sp_r), sp_cells))
  tibble(Usage = u, Realm = names(sp_r),
         pct_global = 100 * vapply(sp_r, function(s) length(cells_of(s, sp_cells)), integer(1)) / n_global)
})

# --- Overlap and null model ---------------------------------------------------

future::plan(future::multisession, workers = n_workers())

overlap <- purrr::imap_dfr(species_by_realm, function(sp_r, u) {
  message("Overlap null model | ", u)
  null_overlap_one_usage(sp_r, tpd_trait, seed = seed_for(u)) %>% mutate(Usage = u, .before = 1)
}) %>%
  mutate(Usage = factor(Usage, levels = USAGES), Direction = null_direction(Pval)) %>%
  arrange(Usage, Realm_1, Realm_2)

future::plan(future::sequential)

# --- Tables -------------------------------------------------------------------

table_overlap <- overlap %>%
  filter(!is.na(Pval)) %>%
  transmute(
    Usage                   = as.character(Usage),
    `Realm 1`               = unname(REALM_ABBR[Realm_1]),
    `Realm 2`               = unname(REALM_ABBR[Realm_2]),
    `Observed overlap`      = fmt_num(Observed),
    `Null overlap [95% CI]` = paste0(fmt_num(MeanRd), " [", fmt_num(CI025Rd), ", ", fmt_num(CI975Rd), "]"),
    SES                     = fmt_num(SES),
    P                       = fmt_p(Pval)
  )

# Mean overlap across the 15 realm pairs of each use (%)
overlap_by_usage <- overlap %>%
  filter(is.finite(Observed)) %>%
  group_by(Usage) %>%
  summarise(n_pairs = n(), mean = 100 * mean(Observed), sd = 100 * sd(Observed),
            min = 100 * min(Observed), max = 100 * max(Observed), .groups = "drop")

print(table_overlap, n = Inf, width = Inf)
print(overlap_by_usage)

# --- Figure -------------------------------------------------------------------

panel_titles <- setNames(paste0(LETTERS[seq_along(USAGES)], "  ", USAGES), USAGES)

## --- (a) Network (Fig. 2) ----------------------------------------------------

# Edge width: Pshared; edge colour: null-model significance;
# node area and label: share of the global morphospace of the use
net_edges <- overlap %>%
  filter(is.finite(Observed)) %>%
  left_join(NET_NODES %>% select(Realm, x, y), by = c("Realm_1" = "Realm")) %>%
  left_join(NET_NODES %>% select(Realm, xend = x, yend = y), by = c("Realm_2" = "Realm")) %>%
  left_join(EDGE_CURVATURE_CUSTOM, by = c("Realm_1", "Realm_2")) %>%
  mutate(curvature = coalesce(curvature, EDGE_CURVATURE),
         Direction = factor(Direction, levels = names(SIG_PALETTE))) %>%
  arrange(Direction != "Not different from random", Observed)   # significant edges on top

# geom_curve takes one curvature per layer
edge_layers <- purrr::map(unique(net_edges$curvature), function(cv) {
  geom_curve(data = filter(net_edges, curvature == cv),
             aes(x = x, y = y, xend = xend, yend = yend, colour = Direction, linewidth = Observed),
             curvature = cv, lineend = "round")
})

net_layout <- list(
  facet_wrap(~ Usage, ncol = 2, labeller = as_labeller(panel_titles)),
  coord_fixed(xlim = NET_XLIM, ylim = NET_YLIM, clip = "off"),
  theme_void(base_size = TEXT_PT),
  theme(
    legend.position = "none",
    strip.text      = element_text(size = TITLE_PT, face = "bold", hjust = 0, margin = margin(b = 1, unit = "mm")),
    panel.spacing   = unit(SPACING_MM, "mm"),
    plot.margin     = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm")
  )
)

# Fixed extent (strips, spacing, margins) gives the mm per data unit of the
# panels at the figure width, used to place the names next to the node edges
grDevices::pdf(NULL, width = FIG_WIDTH_MM / 25.4, height = FIG_WIDTH_MM / 25.4)
net_gt <- ggplotGrob(
  ggplot(tibble(x = 0, y = 0, Usage = factor(USAGES, levels = USAGES)), aes(x, y)) + geom_blank() + net_layout
)
net_fixed_w <- sum(grid::convertWidth(net_gt$widths, "mm", valueOnly = TRUE))
net_fixed_h <- sum(grid::convertHeight(net_gt$heights, "mm", valueOnly = TRUE))
grDevices::dev.off()

mm_per_unit   <- (FIG_WIDTH_MM - net_fixed_w) / (2 * diff(NET_XLIM))
NET_HEIGHT_MM <- net_fixed_h + 2 * diff(NET_YLIM) * mm_per_unit

# Point size s draws a circle of diameter 0.75 * s mm (pch 21), plus the stroke
net_nodes <- tidyr::crossing(NET_NODES, Usage = factor(USAGES, levels = USAGES)) %>%
  left_join(node_pct %>% mutate(Usage = factor(Usage, levels = USAGES)), by = c("Realm", "Usage")) %>%
  mutate(
    node_size = NODE_SIZE_MAX * sqrt(pct_global / 100),
    offset    = (0.375 * node_size + NODE_STROKE / 2 + LABEL_GAP_MM) / mm_per_unit,
    lab_x     = x + ifelse(side == "right", offset, 0),
    lab_y     = y + case_when(side == "top" ~ offset, side == "bottom" ~ -offset, TRUE ~ 0),
    hjust     = ifelse(side == "right", 0, 0.5),
    vjust     = case_when(side == "top" ~ 0, side == "bottom" ~ 1, TRUE ~ 0.5),
    pct_label = sprintf("%.0f%%", pct_global),
    pct_col   = ifelse(Realm == "Indo-Malay", "grey15", "white")
  )

fig_network <- ggplot() +
  edge_layers +
  geom_point(data = net_nodes, aes(x = x, y = y, fill = Realm, size = node_size),
             shape = 21, colour = "white", stroke = NODE_STROKE) +
  geom_text(data = net_nodes, aes(x = x, y = y, label = pct_label, colour = I(pct_col)),
            size = CELL_PT / .pt, fontface = "bold") +
  geom_text(data = net_nodes, aes(x = lab_x, y = lab_y, label = Realm, hjust = hjust, vjust = vjust),
            size = TEXT_PT / .pt, colour = "grey20", fontface = "bold") +
  scale_colour_manual(values = SIG_PALETTE, drop = FALSE) +
  scale_linewidth_continuous(range = c(0.2, 3)) +
  scale_size_identity() +
  scale_fill_manual(values = REALM_PALETTE) +
  net_layout

## --- (b) Heatmap (extra) -----------------------------------------------------

# Lower triangle: observed Pshared; upper triangle (mirror cell): SES
heat_data <- bind_rows(
  net_edges %>% mutate(x = Realm_1, y = Realm_2, label = fmt_num(Observed)),
  net_edges %>% mutate(x = Realm_2, y = Realm_1, label = ifelse(is.finite(SES), fmt_num(SES, 1), "NA"))
) %>%
  mutate(
    x          = factor(x, levels = REALMS),
    y          = factor(y, levels = rev(REALMS)),
    label_col  = ifelse(Direction == "Not different from random", "grey20", "white"),
    label_face = ifelse(Direction == "Not different from random", "plain", "bold")
  )

heat_panels <- purrr::imap(USAGES, function(u, i) {
  ggplot(filter(heat_data, Usage == u), aes(x = x, y = y, fill = Direction)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = label, colour = label_col, fontface = label_face), size = CELL_PT / .pt) +
    scale_colour_identity() +
    scale_fill_manual(values = SIG_PALETTE, drop = FALSE, guide = "none") +
    scale_x_discrete(drop = FALSE, expand = expansion(0)) +
    scale_y_discrete(drop = FALSE, expand = expansion(0)) +
    coord_fixed() +
    labs(title = panel_titles[[u]], x = NULL, y = NULL) +
    theme_minimal(base_size = TEXT_PT) +
    theme(
      plot.title          = element_text(size = TITLE_PT, face = "bold"),
      plot.title.position = "plot",
      plot.margin         = margin(0, SPACING_MM, SPACING_MM, 0, unit = "mm"),
      panel.grid          = element_blank(),
      axis.text           = element_text(size = TICK_PT, colour = "grey30"),
      axis.text.x         = element_text(angle = 45, hjust = 1, vjust = 1)
    ) +
    if (i %% 2 == 0) theme(axis.text.y = element_blank()) else NULL
})

# First pass: fixed extent (titles, axes, margins) to size the square panels
build_heatmap <- function(panel_w_mm = NULL) {
  layout <- if (is.null(panel_w_mm)) {
    plot_layout(ncol = 2)
  } else {
    plot_layout(ncol = 2, widths = unit(panel_w_mm, "mm"), heights = unit(panel_w_mm, "mm"))
  }
  wrap_plots(heat_panels) + layout +
    plot_annotation(theme = theme(plot.margin = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm")))
}

heat_panel_w <- (HEAT_WIDTH_MM - measure_fixed_extent(build_heatmap(), HEAT_WIDTH_MM)$width_mm) / 2
fig_heatmap  <- build_heatmap(heat_panel_w)
heat_h_mm    <- measure_fixed_extent(fig_heatmap, HEAT_WIDTH_MM)$height_mm

# --- Save ---------------------------------------------------------------------

write_csv(overlap,          "output/overlap.csv", na = "")
write_csv(table_overlap,    "output/Table_overlap.csv", na = "")
write_csv(overlap_by_usage, "output/overlap_by_usage.csv")
write_csv(node_pct,         "output/overlap_node_pct_global.csv")

save_figure(fig_network, "Fig2", FIG_WIDTH_MM, NET_HEIGHT_MM)
save_figure(fig_heatmap, "Overlap_heatmap", HEAT_WIDTH_MM, heat_h_mm, dir = "figures/Extra")

# --- Session ------------------------------------------------------------------

sessionInfo()
