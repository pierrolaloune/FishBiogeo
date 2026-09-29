# --- 04b_Radar_Overlap_Realm --------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

P_shared_long <- readRDS("output/P_shared_by_usage_long.rds")

## --- (a) Parameters ----------------------------------------------------------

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

usage_palette <- c(
  "Fisheries"   = unname(eco_palette["Nearctic"]),
  "Aquaculture" = unname(eco_palette["Afrotropic"]),
  "Aquarium"    = unname(eco_palette["Australasia"]),
  "Game fish"   = unname(eco_palette["Neotropic"]),
  "All uses"    = "grey60"
)

usage_fill <- usage_palette
usage_fill["All uses"] <- NA

usage_linetype <- c(
  "Fisheries"   = "solid",
  "Aquaculture" = "solid",
  "Aquarium"    = "solid",
  "Game fish"   = "solid",
  "All uses"    = "42"
)

y_max <- 0.35

# --- Mean P_shared per realm and use ------------------------------------------

mean_shared_tbl <- P_shared_long %>%
  mutate(
    Usage = factor(
      dplyr::recode(Usage, !!!usage_recoding, .default = Usage),
      levels = usage_order
    )
  ) %>%
  filter(!is.na(Usage)) %>%
  filter(Community_1 %in% realm_order, Community_2 %in% realm_order) %>%
  group_by(Usage, Realm = Community_1) %>%
  summarise(
    mean_P_shared = mean(P_shared, na.rm = TRUE),
    n_pairs       = sum(!is.na(P_shared)),
    .groups = "drop"
  ) %>%
  mutate(Realm = factor(Realm, levels = realm_order)) %>%
  arrange(Usage, Realm)

## --- (a) Ranking -------------------------------------------------------------

rank_tbl <- mean_shared_tbl %>%
  group_by(Usage) %>%
  arrange(desc(mean_P_shared), .by_group = TRUE) %>%
  mutate(rank = row_number()) %>%
  ungroup()

print(
  rank_tbl %>%
    mutate(mean_P_shared = round(mean_P_shared, 3)) %>%
    arrange(Usage, rank),
  n = Inf
)

headline <- mean_shared_tbl %>%
  filter(Usage != "All uses") %>%
  group_by(Realm) %>%
  summarise(overall_mean = mean(mean_P_shared, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(overall_mean))

print(headline, n = Inf)

# --- Figure -------------------------------------------------------------------

p_radar <- ggplot(
  mean_shared_tbl,
  aes(x = Realm, y = mean_P_shared, group = Usage, colour = Usage, fill = Usage,
      linetype = Usage, linewidth = Usage)
) +
  geom_polygon(alpha = 0.10, linejoin = "round") +
  geom_point(
    data = ~ dplyr::filter(.x, Usage != "All uses"),
    size = 2.2, stroke = 0
  ) +
  scale_colour_manual(values = usage_palette, name = NULL) +
  scale_fill_manual(values = usage_fill, name = NULL, na.value = NA, guide = "none") +
  scale_linetype_manual(values = usage_linetype, name = NULL) +
  scale_linewidth_manual(values = c(setNames(rep(1.1, 4), usage_order[1:4]), "All uses" = 0.8),
                         name = NULL) +
  scale_y_continuous(limits = c(0, y_max),
                     breaks = c(0.1, 0.2, 0.3),
                     expand = expansion(0)) +
  coord_radar() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12, base_family = "sans") +
  theme(
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    axis.text.x      = element_text(size = 6, colour = "grey20", face = "plain"),
    axis.text.y      = element_blank(),
    axis.ticks       = element_blank(),
    legend.text      = element_text(size = 10, colour = "grey20"),
    legend.position  = "bottom",
    plot.margin      = margin(10, 14, 4, 14)
  )

print(p_radar)

# --- Save ---------------------------------------------------------------------

out_dir <- "figures/04b_Radar_Overlap_Realm"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

saveRDS(mean_shared_tbl, "output/P_shared_mean_by_realm_usage.rds")
readr::write_csv(
  rank_tbl %>% mutate(mean_P_shared = round(mean_P_shared, 4)),
  "output/P_shared_mean_by_realm_usage.csv"
)

ggsave(file.path(out_dir, "radar_pshared_by_realm.png"), p_radar,
       width = 200, height = 110, units = "mm", dpi = 450, bg = "white")
ggsave(file.path(out_dir, "radar_pshared_by_realm.pdf"), p_radar,
       width = 180, height = 110, units = "mm", bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
