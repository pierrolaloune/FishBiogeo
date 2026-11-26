# --- 05_Overlap ---------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
tpd_trait     <- readRDS("dataPrepared/tpd_trait.rds")

## --- Parameters --------------------------------------------------------------

REALM_ABBR <- c(Afrotropic = "AFR", Australasia = "AUS", `Indo-Malay` = "IND",
                Nearctic = "NEA", Neotropic = "NEO", Palearctic = "PAL")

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
EDGE_CURVATURE_CUSTOM <- tribble(
  ~Realm_1,      ~Realm_2,     ~curvature,
  "Australasia", "Palearctic",  0.4
)

EDGE_WIDTH_RANGE <- c(0.2, 3)
EDGE_LEGEND_COL  <- "grey50"
EDGE_KEY_MM      <- 8

NODE_SIZE_MAX <- 18
NODE_STROKE   <- 0.8
LABEL_GAP_MM  <- 0.6
MARGIN_MM     <- 2
SPACING_MM    <- 4
CELL_PT       <- 5

## --- Used species ------------------------------------------------------------

species_by_realm <- usage_long(species_realm) %>%
  split(.$Usage) %>%
  lapply(function(d) lapply(setNames(REALMS, REALMS), function(r) unique(d$Species[d$Realm == r])))
species_by_realm <- species_by_realm[USAGES]

purrr::iwalk(species_by_realm, check_realms_nonempty)

# --- Share of global morphospace ----------------------------------------------

sp_cells <- species_cells(tpd_trait)

node_pct <- purrr::imap_dfr(species_by_realm, function(sp_r, u) {
  n_global <- length(cells_of(unlist(sp_r), sp_cells))
  tibble(Usage = u, Realm = names(sp_r),
         pct_global = 100 * vapply(sp_r, function(s) length(cells_of(s, sp_cells)), integer(1)) / n_global)
})

# --- Overlap ------------------------------------------------------------------

# furrr gives each replicate its own L'Ecuyer-CMRG stream (furrr_options(seed)), so results
# do not depend on the number of workers. The previous plan is restored, even on error.
old_plan <- future::plan(future::multisession, workers = n_workers())

overlap <- tryCatch(
  purrr::imap_dfr(species_by_realm, function(sp_r, u) {
    message("Overlap null model | ", u)
    null_overlap_one_usage(sp_r, tpd_trait, seed = seed_for(u)) %>% mutate(Usage = u, .before = 1)
  }),
  finally = future::plan(old_plan)
) %>%
  mutate(Usage = factor(Usage, levels = USAGES), Direction = null_direction(Pval)) %>%
  arrange(Usage, Realm_1, Realm_2)

n_short <- sum(overlap$Nreps < N_REPS, na.rm = TRUE)
if (n_short > 0L) message(n_short, " realm pairs have fewer than ", N_REPS, " valid null replicates (see Nreps)")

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

print(table_overlap, n = Inf, width = Inf)

# --- Figure -------------------------------------------------------------------

panel_titles <- setNames(paste0(LETTERS[seq_along(USAGES)], "  ", USAGES), USAGES)

net_edges <- overlap %>%
  filter(is.finite(Observed)) %>%
  left_join(NET_NODES %>% select(Realm, x, y), by = c("Realm_1" = "Realm")) %>%
  left_join(NET_NODES %>% select(Realm, xend = x, yend = y), by = c("Realm_2" = "Realm")) %>%
  left_join(EDGE_CURVATURE_CUSTOM, by = c("Realm_1", "Realm_2")) %>%
  mutate(curvature = coalesce(curvature, EDGE_CURVATURE),
         Direction = factor(Direction, levels = names(SIG_PALETTE))) %>%
  arrange(Direction != "Not different from random", Observed)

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
    legend.position   = "bottom",
    legend.title      = element_text(size = TEXT_PT, face = "bold", colour = "grey20"),
    legend.text       = element_text(size = TEXT_PT, colour = "grey20"),
    legend.key.width  = unit(EDGE_KEY_MM, "mm"),
    legend.margin     = margin(t = 1, unit = "mm"),
    strip.text        = element_text(size = TITLE_PT, face = "bold", hjust = 0, margin = margin(b = 1, unit = "mm")),
    panel.spacing     = unit(SPACING_MM, "mm"),
    plot.margin       = margin(MARGIN_MM, MARGIN_MM, MARGIN_MM, MARGIN_MM, unit = "mm")
  )
)

fixed_extent_mm <- function(plot) {
  grDevices::pdf(NULL, width = FIG_WIDTH_MM / 25.4, height = FIG_WIDTH_MM / 25.4)
  on.exit(grDevices::dev.off(), add = TRUE)
  gt <- ggplotGrob(plot)
  c(width  = sum(grid::convertWidth(gt$widths, "mm", valueOnly = TRUE)),
    height = sum(grid::convertHeight(gt$heights, "mm", valueOnly = TRUE)))
}

net_fixed_w <- fixed_extent_mm(
  ggplot(tibble(x = 0, y = 0, Usage = factor(USAGES, levels = USAGES)), aes(x, y)) + geom_blank() + net_layout
)[["width"]]

mm_per_unit <- (FIG_WIDTH_MM - net_fixed_w) / (2 * diff(NET_XLIM))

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
  scale_colour_manual(values = SIG_PALETTE, drop = FALSE, guide = "none") +
  scale_linewidth_continuous(
    name   = "Overlap",
    range  = EDGE_WIDTH_RANGE,
    breaks = scales::breaks_pretty(n = 4),
    labels = scales::label_percent(accuracy = 1),
    guide  = guide_legend(override.aes = list(colour = EDGE_LEGEND_COL))
  ) +
  scale_size_identity() +
  scale_fill_manual(values = REALM_PALETTE, guide = "none") +
  net_layout

NET_HEIGHT_MM <- fixed_extent_mm(fig_network)[["height"]] + 2 * diff(NET_YLIM) * mm_per_unit

# --- Save ---------------------------------------------------------------------

write_csv(table_overlap, "output/TableS5_overlap.csv", na = "")

save_figure(fig_network, "Fig3", FIG_WIDTH_MM, NET_HEIGHT_MM)

# --- Session ------------------------------------------------------------------

sessionInfo()
