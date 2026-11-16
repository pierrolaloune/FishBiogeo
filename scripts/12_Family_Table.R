# --- 12_Family_Table ----------------------------------------------------------

# Families with the most species in each realm, and with the most used species
# in each realm and use: supplementary tables and fig. S3 (top three families).

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()

## --- (a) Parameters ----------------------------------------------------------

TOP_N_REALM <- 5L    # families per realm
TOP_N_USAGE <- 10L   # families per realm x use (Word table)
TOP_N_FIG   <- 3L    # families per realm x use (fig. S3)

# Families removed from a realm on expert advice (not a main used family there),
# as in script 10; their species still count in N
EXPERT_EXCLUSIONS <- tribble(
  ~Realm,       ~Family,
  "Palearctic", "Gobiidae"
)

TABLE_FONT <- "Times New Roman"
TABLE_PT   <- 8
FIG_H_MM   <- 115
LABEL_PT   <- 5.5

# --- Families by realm --------------------------------------------------------

families_realm <- species_realm %>%
  count(Realm, Family, name = "n_species") %>%
  group_by(Realm) %>%
  mutate(n_realm = sum(n_species), pct_species = 100 * n_species / n_realm,
         rank = rank(-n_species, ties.method = "min")) %>%
  arrange(Family, .by_group = TRUE) %>%
  slice_max(n_species, n = TOP_N_REALM, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(Realm = factor(Realm, levels = REALMS)) %>%
  arrange(Realm, rank)

table_families_realm <- families_realm %>%
  transmute(Realm = as.character(Realm), Rank = rank, Family, `n species` = n_species,
            `n realm` = n_realm, `% of realm` = round(pct_species, 2))

# --- Families by realm x use --------------------------------------------------

# Species in several realms are counted in each; a species with several uses in each use.
# Ties are listed alphabetically; `position` is the row in the table.
families_usage_all <- usage_long(species_realm) %>%
  left_join(distinct(species_realm, Species, Family), by = "Species") %>%
  count(Realm, Usage, Family, name = "n_species") %>%
  group_by(Realm, Usage) %>%
  mutate(n_used = sum(n_species), pct_species = 100 * n_species / n_used) %>%
  ungroup() %>%
  anti_join(EXPERT_EXCLUSIONS, by = c("Realm", "Family")) %>%
  group_by(Realm, Usage) %>%
  mutate(rank = rank(-n_species, ties.method = "min")) %>%
  arrange(desc(n_species), Family, .by_group = TRUE) %>%
  mutate(position = row_number()) %>%
  ungroup() %>%
  mutate(Realm = factor(Realm, levels = REALMS), Usage = factor(Usage, levels = USAGES))

# Top N, flagging kept families tied with families cut beyond the top N
families_usage <- families_usage_all %>%
  group_by(Realm, Usage) %>%
  mutate(
    n_cut    = n_species[position == min(TOP_N_USAGE, n())],
    n_tied   = sum(position > TOP_N_USAGE & n_species == n_cut),
    tied_cut = n_species == n_cut & n_tied > 0
  ) %>%
  filter(position <= TOP_N_USAGE) %>%
  ungroup() %>%
  arrange(Usage, Realm, position)

table_families_usage <- families_usage %>%
  transmute(
    Usage                       = as.character(Usage),
    Realm                       = as.character(Realm),
    Rank                        = rank,
    Family,
    `n species`                 = n_species,
    `n used in realm`           = n_used,
    `% of used`                 = round(pct_species, 2),
    `n families tied not shown` = if_else(tied_cut, n_tied, 0L)
  )

# --- Word table: one block per use, two columns per realm ---------------------

realm_keys <- as.vector(t(outer(REALMS, c("fam", "n"), paste, sep = "__")))

word_rows <- families_usage %>%
  transmute(Usage, Realm, position,
            fam = if_else(tied_cut, paste0(Family, "*"), Family),
            n   = sprintf("%d (%.1f)", n_species, pct_species)) %>%
  pivot_wider(id_cols = c(Usage, position), names_from = Realm, values_from = c(fam, n),
              names_glue = "{Realm}__{.value}") %>%
  mutate(row_lab = as.character(position), block_head = FALSE)

word_heads <- families_usage %>%
  distinct(Usage, Realm, n_used) %>%
  transmute(Usage, Realm, fam = paste0("N = ", n_used), n = "") %>%
  pivot_wider(id_cols = Usage, names_from = Realm, values_from = c(fam, n),
              names_glue = "{Realm}__{.value}") %>%
  mutate(position = 0L, row_lab = as.character(Usage), block_head = TRUE)

word_df <- bind_rows(word_heads, word_rows) %>%
  arrange(Usage, position) %>%
  mutate(across(all_of(realm_keys), ~ coalesce(.x, "")))

head_i   <- which(word_df$block_head)
fam_cols <- realm_keys[endsWith(realm_keys, "__fam")]
n_cols   <- realm_keys[endsWith(realm_keys, "__n")]

ft <- flextable::flextable(word_df, col_keys = c("row_lab", realm_keys)) %>%
  flextable::set_header_df(
    mapping = data.frame(col_keys = c("row_lab", realm_keys),
                         line1    = c("", rep(REALMS, each = 2)),
                         line2    = c("Rank", rep(c("Family", "n (%)"), length(REALMS)))),
    key = "col_keys"
  ) %>%
  flextable::merge_h(part = "header", i = 1)

for (i in head_i) {
  for (k in seq(2, length(realm_keys), by = 2)) ft <- flextable::merge_at(ft, i = i, j = c(k, k + 1), part = "body")
}

ft <- ft %>%
  flextable::border_remove() %>%
  flextable::font(fontname = TABLE_FONT, part = "all") %>%
  flextable::fontsize(size = TABLE_PT, part = "all") %>%
  flextable::bold(part = "header") %>%
  flextable::bold(i = head_i, j = 1, part = "body") %>%
  flextable::italic(i = head_i, j = -1, part = "body") %>%
  flextable::align(align = "center", part = "header") %>%
  flextable::align(j = 1, align = "left", part = "all") %>%
  flextable::align(j = fam_cols, align = "left", part = "body") %>%
  flextable::align(j = n_cols, align = "right", part = "body") %>%
  flextable::align(i = head_i, j = -1, align = "center", part = "body") %>%
  flextable::padding(padding.top = 0.5, padding.bottom = 0.5, padding.left = 2, padding.right = 2, part = "all") %>%
  flextable::hline_top(border = officer::fp_border(width = 1), part = "header") %>%
  flextable::hline(i = 1, j = -1, border = officer::fp_border(width = 0.5), part = "header") %>%
  flextable::hline_bottom(border = officer::fp_border(width = 0.5), part = "header") %>%
  flextable::hline(i = head_i[-1] - 1, border = officer::fp_border(width = 0.5), part = "body") %>%
  flextable::hline_bottom(border = officer::fp_border(width = 1), part = "body") %>%
  flextable::width(j = "row_lab", width = 0.8) %>%
  flextable::width(j = fam_cols, width = 0.95) %>%
  flextable::width(j = n_cols, width = 0.5) %>%
  flextable::set_table_properties(layout = "fixed") %>%
  flextable::paginate(init = TRUE, hdr_ftr = TRUE, group = "Usage")

txt_bold <- officer::fp_text(font.family = TABLE_FONT, font.size = 10, bold = TRUE)
txt_main <- officer::fp_text(font.family = TABLE_FONT, font.size = 10)
txt_note <- officer::fp_text(font.family = TABLE_FONT, font.size = TABLE_PT)

caption <- officer::fpar(
  officer::ftext("Table SX. ", txt_bold),
  officer::ftext(paste0("Top ", TOP_N_USAGE, " families of used freshwater fishes in each biogeographic realm, by use. "),
                 txt_bold),
  officer::ftext(paste0(
    "For each use and realm, families are ranked by the number of native, extant species ",
    "with that use and morphological trait data (n). Percentages are relative to N, the total ",
    "number of species with that use in the realm. Species occurring in several realms are ",
    "counted in each realm, and species with several uses are counted in each use. Families ",
    "with equal n are listed alphabetically. Gobiidae was excluded from the Palearctic on ",
    "expert advice (not a main used family there); its species are retained in N."
  ), txt_main),
  fp_p = officer::fp_par(padding.bottom = 6, line_spacing = 1)
)

note <- officer::fpar(
  officer::ftext("*Tied at the cut-off with one or more families of equal n not shown (full list in families_by_realm_usage_all.csv).",
                 txt_note),
  fp_p = officer::fp_par(padding.top = 3)
)

word_doc <- officer::read_docx() %>%
  officer::body_add_fpar(caption) %>%
  flextable::body_add_flextable(ft, align = "center") %>%
  officer::body_add_fpar(note) %>%
  officer::body_set_default_section(officer::prop_section(
    page_size    = officer::page_size(width = 8.5, height = 11, orient = "landscape"),
    page_margins = officer::page_mar(top = 0.75, bottom = 0.75, left = 0.75, right = 0.75,
                                     header = 0.3, footer = 0.3, gutter = 0)
  ))

# --- Fig. S3: top three families, small multiples -----------------------------

BAR_LO <- -0.32
BAR_HI <-  0.06
NAME_Y <-  0.32

fig_df <- families_usage_all %>%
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

write_csv(table_families_realm, "output/Table_families_by_realm.csv", na = "")
write_csv(table_families_usage, "output/Table_families_by_realm_usage.csv", na = "")
write_csv(families_usage_all %>% select(-position), "output/families_by_realm_usage_all.csv", na = "")
print(word_doc, target = "output/Table_families_by_realm_usage.docx")

save_figure(fig, "FigS3", FIG_WIDTH_MM, FIG_H_MM)

# --- Session ------------------------------------------------------------------

sessionInfo()
