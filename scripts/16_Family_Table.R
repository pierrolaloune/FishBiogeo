# --- 16_Family_Table ----------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait          <- readRDS("dataPrepared/pca_trait.rds")
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")
FishMorph_Traits   <- as.data.frame(readRDS("dataPrepared/FishMORPH_Traits.rds"))

## --- (a) Parameters ----------------------------------------------------------

use_order <- c("Fisheries", "Aquarium", "Aquaculture", "Game fish")

realm_order <- c(
  "Afrotropic",
  "Australasia",
  "Indo-Malay",
  "Nearctic",
  "Neotropic",
  "Palearctic"
)

TOP_N_FAM     <- 5L    # realm table
TOP_N_FAM_USE <- 10L   # realm x use table (Table SX)

# Families removed from a realm on expert advice (not a main used family there),
# as in 12_Families_Realm.R; their species still count in N
expert_exclusions <- tribble(
  ~Realm,       ~Family,
  "Palearctic", "Gobiidae"
)

TABLE_FONT <- "Times New Roman"
TABLE_PT   <- 8

dir.create("output", showWarnings = FALSE, recursive = TRUE)

## --- (b) Filter --------------------------------------------------------------

trait_species <- rownames(pca_trait$traits_scores)

family_lookup <- FishMorph_Traits %>%
  transmute(
    Species = str_squish(str_replace_all(Genus.species, "\\.", " ")),
    Family
  ) %>%
  filter(!is.na(Family), Family != "") %>%
  distinct(Species, .keep_all = TRUE)

sp_realm <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    Ecoregion %in% realm_order,
    !is.na(Species), Species != ""
  ) %>%
  distinct(Realm = Ecoregion, Species) %>%
  filter(Species %in% trait_species) %>%
  inner_join(family_lookup, by = "Species")

uses_flags <- pca_trait$uses %>%
  tibble::rownames_to_column("Species") %>%
  select(Species, all_of(use_order)) %>%
  pivot_longer(-Species, names_to = "Use", values_to = "used") %>%
  filter(used == 1) %>%
  mutate(Use = factor(Use, levels = use_order)) %>%
  select(Species, Use)

# --- Family composition by realm ----------------------------------------------

family_by_realm <- sp_realm %>%
  distinct(Realm, Species, Family) %>%
  count(Realm, Family, name = "n_species") %>%
  group_by(Realm) %>%
  mutate(
    n_realm     = sum(n_species),
    pct_species = 100 * n_species / n_realm,
    rank        = rank(-n_species, ties.method = "min")
  ) %>%
  arrange(Family, .by_group = TRUE) %>%
  slice_max(n_species, n = TOP_N_FAM, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(Realm = factor(Realm, levels = realm_order)) %>%
  arrange(Realm, rank)

family_by_realm_table <- family_by_realm %>%
  transmute(
    Realm        = as.character(Realm),
    Rank         = rank,
    Family       = Family,
    `n species`  = n_species,
    `n realm`    = n_realm,
    `% of realm` = round(pct_species, 2)
  )

print(family_by_realm_table, n = Inf)

# --- Family composition by realm x use ----------------------------------------

# Species in several realms are counted in each; a species with several uses in each use
sp_realm_use <- sp_realm %>%
  distinct(Realm, Species, Family) %>%
  inner_join(uses_flags, by = "Species", relationship = "many-to-many")

# Ties are listed alphabetically; `position` is the row in the table
family_by_realm_use_all <- sp_realm_use %>%
  count(Realm, Use, Family, name = "n_species") %>%
  group_by(Realm, Use) %>%
  mutate(
    n_used      = sum(n_species),
    pct_species = 100 * n_species / n_used
  ) %>%
  ungroup() %>%
  anti_join(expert_exclusions, by = c("Realm", "Family")) %>%
  group_by(Realm, Use) %>%
  mutate(rank = rank(-n_species, ties.method = "min")) %>%
  arrange(desc(n_species), Family, .by_group = TRUE) %>%
  mutate(position = row_number()) %>%
  ungroup()

# Kept families with the same n as families cut beyond the top N
family_by_realm_use <- family_by_realm_use_all %>%
  group_by(Realm, Use) %>%
  mutate(
    n_cut    = n_species[position == min(TOP_N_FAM_USE, n())],
    n_tied   = sum(position > TOP_N_FAM_USE & n_species == n_cut),
    tied_cut = n_species == n_cut & n_tied > 0
  ) %>%
  filter(position <= TOP_N_FAM_USE) %>%
  ungroup() %>%
  mutate(
    Realm = factor(Realm, levels = realm_order),
    Use   = factor(Use, levels = use_order)
  ) %>%
  arrange(Use, Realm, position)

family_by_realm_use_table <- family_by_realm_use %>%
  transmute(
    Use                       = as.character(Use),
    Realm                     = as.character(Realm),
    Rank                      = rank,
    Family                    = Family,
    `n species`               = n_species,
    `n used in realm`         = n_used,
    `% of used`               = round(pct_species, 2),
    `n families tied not shown` = if_else(tied_cut, n_tied, 0L)
  )

print(family_by_realm_use_table, n = Inf)

print(as.data.frame(family_by_realm_table %>% filter(Rank == 1)), row.names = FALSE)
print(as.data.frame(family_by_realm_use_table %>% filter(Rank == 1)), row.names = FALSE)

# --- Table SX (docx, Science format) ------------------------------------------

## --- (a) Wide layout: one block per use, two columns per realm ---------------

realm_keys <- as.vector(t(outer(realm_order, c("fam", "n"), paste, sep = "__")))

sx_rows <- family_by_realm_use %>%
  transmute(
    Use, Realm, position,
    fam = if_else(tied_cut, paste0(Family, "*"), Family),
    n   = sprintf("%d (%.1f)", n_species, pct_species)
  ) %>%
  pivot_wider(
    id_cols     = c(Use, position),
    names_from  = Realm,
    values_from = c(fam, n),
    names_glue  = "{Realm}__{.value}"
  ) %>%
  mutate(row_lab = as.character(position), block_head = FALSE)

sx_heads <- family_by_realm_use %>%
  distinct(Use, Realm, n_used) %>%
  transmute(Use, Realm, fam = paste0("N = ", n_used), n = "") %>%
  pivot_wider(
    id_cols     = Use,
    names_from  = Realm,
    values_from = c(fam, n),
    names_glue  = "{Realm}__{.value}"
  ) %>%
  mutate(position = 0L, row_lab = as.character(Use), block_head = TRUE)

sx_df <- bind_rows(sx_heads, sx_rows) %>%
  arrange(Use, position) %>%
  mutate(across(all_of(realm_keys), ~ coalesce(.x, "")))

head_i <- which(sx_df$block_head)

## --- (b) Flextable -----------------------------------------------------------

bd_thick <- officer::fp_border(color = "black", width = 1)
bd_thin  <- officer::fp_border(color = "black", width = 0.5)

sx_header <- data.frame(
  col_keys = c("row_lab", realm_keys),
  line1    = c("", rep(realm_order, each = 2)),
  line2    = c("Rank", rep(c("Family", "n (%)"), length(realm_order)))
)

ft_sx <- flextable::flextable(sx_df, col_keys = c("row_lab", realm_keys)) %>%
  flextable::set_header_df(mapping = sx_header, key = "col_keys") %>%
  flextable::merge_h(part = "header", i = 1)

for (i in head_i) {
  for (k in seq(2, length(realm_keys), by = 2)) {
    ft_sx <- flextable::merge_at(ft_sx, i = i, j = c(k, k + 1), part = "body")
  }
}

ft_sx <- ft_sx %>%
  flextable::border_remove() %>%
  flextable::font(fontname = TABLE_FONT, part = "all") %>%
  flextable::fontsize(size = TABLE_PT, part = "all") %>%
  flextable::bold(part = "header") %>%
  flextable::bold(i = head_i, j = 1, part = "body") %>%
  flextable::italic(i = head_i, j = -1, part = "body") %>%
  flextable::align(align = "center", part = "header") %>%
  flextable::align(j = 1, align = "left", part = "all") %>%
  flextable::align(j = realm_keys[endsWith(realm_keys, "__fam")], align = "left", part = "body") %>%
  flextable::align(j = realm_keys[endsWith(realm_keys, "__n")], align = "right", part = "body") %>%
  flextable::align(i = head_i, j = -1, align = "center", part = "body") %>%
  flextable::padding(padding.top = 0.5, padding.bottom = 0.5,
                     padding.left = 2, padding.right = 2, part = "all") %>%
  flextable::hline_top(border = bd_thick, part = "header") %>%
  flextable::hline(i = 1, j = -1, border = bd_thin, part = "header") %>%
  flextable::hline_bottom(border = bd_thin, part = "header") %>%
  flextable::hline(i = head_i[-1] - 1, border = bd_thin, part = "body") %>%
  flextable::hline_bottom(border = bd_thick, part = "body") %>%
  flextable::width(j = "row_lab", width = 0.8) %>%
  flextable::width(j = realm_keys[endsWith(realm_keys, "__fam")], width = 0.95) %>%
  flextable::width(j = realm_keys[endsWith(realm_keys, "__n")], width = 0.5) %>%
  flextable::set_table_properties(layout = "fixed") %>%
  flextable::paginate(init = TRUE, hdr_ftr = TRUE, group = "Use")

## --- (c) Caption and notes ---------------------------------------------------

txt_bold <- officer::fp_text(font.family = TABLE_FONT, font.size = 10, bold = TRUE)
txt_main <- officer::fp_text(font.family = TABLE_FONT, font.size = 10)
txt_note <- officer::fp_text(font.family = TABLE_FONT, font.size = TABLE_PT)
par_cap  <- officer::fp_par(padding.bottom = 6, line_spacing = 1)

sx_caption <- officer::fpar(
  officer::ftext("Table SX. ", txt_bold),
  officer::ftext(paste0("Top ", TOP_N_FAM_USE,
                        " families of used freshwater fishes in each biogeographic realm, by use. "),
                 txt_bold),
  officer::ftext(paste0(
    "For each use and realm, families are ranked by the number of native, extant species ",
    "with that use and morphological trait data (n). Percentages are relative to N, the total ",
    "number of species with that use in the realm. Species occurring in several realms are ",
    "counted in each realm, and species with several uses are counted in each use. Families ",
    "with equal n are listed alphabetically. Gobiidae was excluded from the Palearctic on ",
    "expert advice (not a main used family there); its species are retained in N."
  ), txt_main),
  fp_p = par_cap
)

sx_note <- officer::fpar(
  officer::ftext(paste0(
    "*Tied at the cut-off with one or more families of equal n not shown ",
    "(full list in Supplementary_Table_Families_byRealm_byUse_all.csv)."
  ), txt_note),
  fp_p = officer::fp_par(padding.top = 3)
)

## --- (d) Document ------------------------------------------------------------

sx_section <- officer::prop_section(
  page_size    = officer::page_size(width = 8.5, height = 11, orient = "landscape"),
  page_margins = officer::page_mar(top = 0.75, bottom = 0.75, left = 0.75, right = 0.75,
                                   header = 0.3, footer = 0.3, gutter = 0)
)

sx_doc <- officer::read_docx() %>%
  officer::body_add_fpar(sx_caption) %>%
  flextable::body_add_flextable(ft_sx, align = "center") %>%
  officer::body_add_fpar(sx_note) %>%
  officer::body_set_default_section(sx_section)

# --- Figure SX (top families, small multiples) --------------------------------

## --- (a) Parameters ----------------------------------------------------------

TOP_N_FAM_FIG <- 3L

FIG_WIDTH_MM  <- 183
FIG_HEIGHT_MM <- 115

TITLE_PT <- 7
TEXT_PT  <- 6
LABEL_PT <- 5.5

## --- (b) Data ----------------------------------------------------------------

fig_fam <- family_by_realm_use_all %>%
  filter(position <= TOP_N_FAM_FIG) %>%
  mutate(
    Realm    = factor(Realm, levels = realm_order),
    Use      = factor(Use, levels = use_order),
    val_lab  = sprintf("%d (%.0f%%)", n_species, pct_species),
    y        = TOP_N_FAM_FIG - position + 1
  )

fig_n <- fig_fam %>%
  distinct(Realm, Use, n_used) %>%
  mutate(lab = paste0("N = ", n_used))

## --- (c) Plot ----------------------------------------------------------------

BAR_LO <- -0.32
BAR_HI <-  0.06
NAME_Y <-  0.32

fig_top_fam <- ggplot(fig_fam) +
  geom_rect(
    aes(xmin = 0, xmax = pct_species, ymin = y + BAR_LO, ymax = y + BAR_HI, fill = Realm)
  ) +
  geom_text(
    aes(x = 0, y = y + NAME_Y, label = Family),
    hjust = 0, size = LABEL_PT / .pt, colour = "grey10"
  ) +
  geom_text(
    aes(x = pct_species + 2, y = y + (BAR_LO + BAR_HI) / 2, label = val_lab),
    hjust = 0, size = LABEL_PT / .pt, colour = "grey30"
  ) +
  geom_text(
    data = fig_n,
    aes(x = 0, y = TOP_N_FAM_FIG + 0.95, label = lab),
    hjust = 0, size = LABEL_PT / .pt, colour = "grey45", fontface = "italic"
  ) +
  facet_grid(Use ~ Realm, switch = "y") +
  scale_fill_manual(values = eco_palette, guide = "none") +
  scale_x_continuous(
    limits = c(0, 100), breaks = c(0, 50, 100),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(limits = c(0.55, TOP_N_FAM_FIG + 1.15), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Share of used species in the realm (%)", y = NULL) +
  theme_classic(base_size = TEXT_PT, base_family = "sans") +
  theme(
    axis.line.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.text.y        = element_blank(),
    axis.line.x        = element_line(linewidth = 0.25, colour = "grey40"),
    axis.ticks.x       = element_line(linewidth = 0.25, colour = "grey40"),
    axis.text.x        = element_text(size = LABEL_PT, colour = "grey30"),
    axis.title.x       = element_text(size = TEXT_PT, margin = margin(t = 3)),
    strip.background   = element_blank(),
    strip.text.x       = element_text(size = TITLE_PT, face = "bold", margin = margin(b = 3)),
    strip.text.y.left  = element_text(size = TITLE_PT, face = "bold", angle = 90,
                                      margin = margin(r = 4)),
    strip.placement    = "outside",
    panel.spacing.x    = unit(5, "mm"),
    panel.spacing.y    = unit(3, "mm"),
    panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey92"),
    plot.margin        = margin(4, 6, 4, 4)
  )

print(fig_top_fam)

# --- Save ---------------------------------------------------------------------

fig_dir <- "figures/FigSX_TopFamilies"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

fig_stub <- file.path(fig_dir, paste0("FigSX_Top", TOP_N_FAM_FIG, "_Families_byRealm_byUse"))

ggsave(paste0(fig_stub, ".pdf"), fig_top_fam,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm",
       bg = "white", device = cairo_pdf)
ggsave(paste0(fig_stub, ".png"), fig_top_fam,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm",
       dpi = 600, bg = "white")

readr::write_csv(family_by_realm_table,
                 "output/Supplementary_Table_Families_byRealm.csv", na = "")
readr::write_csv(family_by_realm_use_table,
                 "output/Supplementary_Table_Families_byRealm_byUse.csv", na = "")

readr::write_csv(family_by_realm_use_all %>% select(-position),
                 "output/Supplementary_Table_Families_byRealm_byUse_all.csv", na = "")

saveRDS(family_by_realm_table,     "output/Supplementary_Table_Families_byRealm.rds")
saveRDS(family_by_realm_use_table, "output/Supplementary_Table_Families_byRealm_byUse.rds")

print(sx_doc, target = "output/Table_SX_Top10_Families_byRealm_byUse.docx")

# --- Session ------------------------------------------------------------------

sessionInfo()
