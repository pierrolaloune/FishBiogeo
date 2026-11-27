# --- 11_Families_Use ----------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()

## --- Parameters --------------------------------------------------------------

TOP_N_FIG <- 3L
FIG_H_MM  <- 115
LABEL_PT  <- 5.5

BAR_LO <- -0.32
BAR_HI <-  0.06
NAME_Y <-  0.32

# --- Families by realm x use --------------------------------------------------

families_usage <- usage_long(species_realm) %>%
  left_join(distinct(species_realm, Species, Family), by = "Species") %>%
  count(Realm, Usage, Family, name = "n_species") %>%
  group_by(Realm, Usage) %>%
  mutate(n_used = sum(n_species), pct_species = 100 * n_species / n_used) %>%
  ungroup() %>%
  anti_join(EXPERT_EXCLUSIONS, by = c("Realm", "Family")) %>%
  group_by(Realm, Usage) %>%
  arrange(desc(n_species), Family, .by_group = TRUE) %>%
  mutate(position = row_number()) %>%
  ungroup() %>%
  mutate(Realm = factor(Realm, levels = REALMS), Usage = factor(Usage, levels = USAGES))

# --- Figure -------------------------------------------------------------------

fig_df <- families_usage %>%
  filter(position <= TOP_N_FIG) %>%
  mutate(val_lab = sprintf("%d (%.0f%%)", n_species, pct_species), y = TOP_N_FIG - position + 1)

fig_n <- fig_df %>% distinct(Realm, Usage, n_used) %>% mutate(lab = paste0("N = ", n_used))

fig <- ggplot(fig_df) +
  geom_rect(aes(xmin = 0, xmax = pct_species, ymin = y + BAR_LO, ymax = y + BAR_HI, fill = Realm)) +
  geom_text(aes(x = 0, y = y + NAME_Y, label = Family), hjust = 0, size = LABEL_PT / .pt, colour = "grey10") +
  geom_text(aes(x = pct_species + 2, y = y + (BAR_LO + BAR_HI) / 2, label = val_lab),
            hjust = 0, size = LABEL_PT / .pt, colour = "grey30") +
  geom_text(data = fig_n, aes(x = 0, y = TOP_N_FIG + 0.95, label = lab),
            hjust = 0, size = LABEL_PT / .pt, colour = "grey45", fontface = "italic") +
  facet_grid(Usage ~ Realm, switch = "y") +
  scale_fill_manual(values = REALM_PALETTE, guide = "none") +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0.02))) +
  scale_y_continuous(limits = c(0.55, TOP_N_FIG + 1.15), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Share of used species in the realm (%)", y = NULL) +
  theme_classic(base_size = TEXT_PT) +
  theme(
    axis.line.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.text.y        = element_blank(),
    axis.line.x        = element_line(linewidth = 0.25, colour = "grey40"),
    axis.ticks.x       = element_line(linewidth = 0.25, colour = "grey40"),
    axis.text.x        = element_text(size = LABEL_PT, colour = "grey30"),
    axis.title.x       = element_text(size = TEXT_PT, margin = margin(t = 3)),
    strip.background   = element_blank(),
    strip.text.x       = element_text(size = TEXT_PT + 1, face = "bold", margin = margin(b = 3)),
    strip.text.y.left  = element_text(size = TEXT_PT + 1, face = "bold", angle = 90, margin = margin(r = 4)),
    strip.placement    = "outside",
    panel.spacing.x    = unit(5, "mm"),
    panel.spacing.y    = unit(3, "mm"),
    panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey92"),
    plot.margin        = margin(4, 6, 4, 4)
  )

# --- Save ---------------------------------------------------------------------

save_figure(fig, "FigS1", FIG_WIDTH_MM, FIG_H_MM)

# --- Session ------------------------------------------------------------------

sessionInfo()
