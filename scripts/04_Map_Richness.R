# --- 04_Map_Richness ----------------------------------------------------------

# Fig. 1: morphological richness and uniqueness of the species used in each
# realm (map with one bar panel per realm), and their SES (script 03).

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

richness_uniqueness <- readRDS("output/richness_uniqueness.rds") %>%   # 03
  filter(Usage %in% USAGES) %>%
  mutate(Realm = as.character(Realm), Usage = as.character(Usage))

layers <- map_layers()

## --- (a) Parameters ----------------------------------------------------------

TITLE_ROW_MM <- 5
SES_H_MM     <- 32

TITLE_A <- "A  Morphological richness and uniqueness of the freshwater fish used in each realm"
TITLE_B <- "B  Morphological richness of the freshwater fish used in each realm"
TITLE_C <- "C  Morphological uniqueness of the freshwater fish used in each realm"

# Anchor of each realm on the map and slot of its bar panel (3 above, 3 below)
anchors <- tribble(
  ~Realm,        ~lon,  ~lat, ~row,     ~slot,
  "Nearctic",    -100,    45, "top",        1,
  "Palearctic",    45,    55, "top",        2,
  "Indo-Malay",   100,    18, "top",        3,
  "Neotropic",    -60,    -8, "bottom",     1,
  "Afrotropic",    22,     2, "bottom",     2,
  "Australasia",  135,   -25, "bottom",     3
)

# --- Layout -------------------------------------------------------------------

ext       <- map_extent(lon = c(-180, 180), lat = c(-58, 84))
x_lim     <- ext$x
width_m   <- diff(x_lim)
gap_m     <- 0.03 * width_m
panel_h_m <- 0.20 * width_m
y_lim     <- c(ext$y[1] - gap_m - panel_h_m, ext$y[2] + gap_m + panel_h_m)
slot_w    <- width_m / 3
panel_pad <- 0.02 * slot_w

anchor_xy <- anchors %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(MAP_CRS) %>%
  st_coordinates()

anchors <- anchors %>%
  mutate(
    x            = anchor_xy[, 1],
    y            = anchor_xy[, 2],
    panel_left   = x_lim[1] + (slot - 1) * slot_w + panel_pad,
    panel_right  = x_lim[1] + slot * slot_w - panel_pad,
    panel_bottom = if_else(row == "top", ext$y[2] + gap_m, y_lim[1]),
    panel_top    = if_else(row == "top", y_lim[2], ext$y[1] - gap_m),
    panel_x      = (panel_left + panel_right) / 2,
    panel_y      = if_else(row == "top", panel_bottom, panel_top)
  )

# --- Figure -------------------------------------------------------------------

## --- (a) Map with one bar panel per realm ------------------------------------

bar_df <- richness_uniqueness %>%
  mutate(x_use = match(Usage, USAGES))

y_max <- max(bar_df$pct_total) * 1.35

p_map <- ggplot() +
  geom_sf(data = layers$land, fill = "grey92", colour = "white", linewidth = 0.05) +
  geom_sf(data = layers$realms, aes(fill = Realm), colour = NA, alpha = 0.85) +
  geom_sf(data = layers$coast, colour = "black", linewidth = 0.1) +
  geom_segment(data = anchors, aes(x = x, y = y, xend = panel_x, yend = panel_y),
               colour = "black", linewidth = 0.25, lineend = "round") +
  geom_point(data = anchors, aes(x = x, y = y), colour = "black", size = 1) +
  scale_fill_manual(values = REALM_PALETTE, guide = "none") +
  coord_sf(crs = MAP_CRS, xlim = x_lim, ylim = y_lim, expand = FALSE, datum = NA) +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA))

for (i in seq_len(nrow(anchors))) {
  a <- anchors[i, ]
  p_map <- p_map +
    inset_element(
      plot_realm_bars(bar_df, a$Realm, y_max),
      left     = (a$panel_left   - x_lim[1]) / diff(x_lim),
      right    = (a$panel_right  - x_lim[1]) / diff(x_lim),
      bottom   = (a$panel_bottom - y_lim[1]) / diff(y_lim),
      top      = (a$panel_top    - y_lim[1]) / diff(y_lim),
      align_to = "panel"
    )
}

## --- (b) SES -----------------------------------------------------------------

# MRic = squares, MUn = circles
p_ses_glob <- plot_ses(richness_uniqueness %>% transmute(Realm, Usage, SES = SES_glob, P = Pval_glob),
                       shape = 22)
p_ses_uni  <- plot_ses(richness_uniqueness %>% transmute(Realm, Usage, SES = SES_uni, P = Pval_uni),
                       shape = 21)

## --- (c) Composite -----------------------------------------------------------

map_h_mm  <- FIG_WIDTH_MM * diff(y_lim) / diff(x_lim)
heights   <- c(TITLE_ROW_MM, map_h_mm, TITLE_ROW_MM, SES_H_MM, TITLE_ROW_MM, SES_H_MM)

fig <- panel_title(TITLE_A) / wrap_elements(full = p_map) /
  panel_title(TITLE_B) / p_ses_glob / panel_title(TITLE_C) / p_ses_uni +
  plot_layout(heights = heights)

# --- Save ---------------------------------------------------------------------

save_figure(fig, "Fig1", FIG_WIDTH_MM, sum(heights))

# --- Session ------------------------------------------------------------------

sessionInfo()
