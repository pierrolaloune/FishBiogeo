# --- 11_PCA_Circle ------------------------------------------------------------

# Fig. S2: correlation circles of the trait PCA (PC1-PC2 and PC3-PC4). PC1 is
# sign-reversed so that species with high PC1 scores have a large body size.

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- flip_pc1(readRDS("dataPrepared/pca_trait.rds"))

## --- (a) Parameters ----------------------------------------------------------

# Trait names from FISHMORPH (Brosse et al. 2021); body mass is not a FISHMORPH trait
TRAIT_LABELS <- c(
  svl = "Maximum body length",
  bm  = "Maximum body mass",
  elo = "Body elongation",
  ep  = "Vertical eye position",
  es  = "Relative eye size",
  mp  = "Oral gape position",
  ms  = "Relative maxillary length",
  wid = "Body lateral shape",
  pp  = "Pectoral fin vertical position",
  ps  = "Pectoral fin size",
  cs  = "Caudal peduncle throttling"
)

# Sequential, monotonic in luminance (colour-blind and greyscale safe)
CONTRIB_LOW  <- "#BDBDBD"
CONTRIB_HIGH <- "#046865"

AXIS_PAIRS <- list(c(1, 2), c(3, 4))
BASE_PT    <- 7
LIM        <- 1.5
FIG_H_MM   <- 94

# --- Trait-axis correlations --------------------------------------------------

loadings <- unclass(pca_trait$pca_object$loadings)
sdev     <- pca_trait$pca_object$sdev
pct_var  <- 100 * sdev^2 / sum(sdev^2)

# Scaled traits: correlation = loading x sd of the component
cor_mat <- sweep(loadings, 2, sdev, "*")

# Contribution (%) of each trait to a plane: squared loadings weighted by the eigenvalues
contrib_plane <- function(ax) {
  eig <- sdev[ax]^2
  100 * colSums(t(loadings[, ax]^2) * eig) / sum(eig)
}

contrib_lim <- c(0, max(unlist(lapply(AXIS_PAIRS, contrib_plane))))

print(round(cor_mat[, 1:4], 2))

circle_df <- tibble(t = seq(0, 2 * pi, length.out = 361), x = cos(t), y = sin(t))

# --- Figure -------------------------------------------------------------------

plot_circle <- function(ax) {
  df <- tibble(trait = rownames(cor_mat), label = TRAIT_LABELS[trait],
               x = cor_mat[, ax[1]], y = cor_mat[, ax[2]], contrib = contrib_plane(ax))

  # Labels anchored on the arrow tips and pushed outwards; empty labels along
  # the arrows keep the labels off them
  labels_df <- bind_rows(
    df %>% mutate(r = sqrt(x^2 + y^2), nx = 0.12 * x / r, ny = 0.12 * y / r) %>% select(x, y, label, nx, ny),
    df %>% tidyr::expand_grid(f = seq(0, 0.95, by = 0.05)) %>% transmute(x = x * f, y = y * f, label = "", nx = 0, ny = 0)
  )

  ggplot(df) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25, linetype = "dashed") +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.25, linetype = "dashed") +
    geom_path(data = circle_df, aes(x, y), colour = "grey40", linewidth = 0.35) +
    geom_segment(aes(x = 0, y = 0, xend = x, yend = y, colour = contrib), linewidth = 0.5,
                 arrow = arrow(length = unit(1.4, "mm"), type = "closed")) +
    ggrepel::geom_text_repel(
      data = labels_df, aes(x = x, y = y, label = label),
      nudge_x = labels_df$nx, nudge_y = labels_df$ny,
      size = 4.5 / .pt, colour = "grey15",
      point.size = 0.5, point.padding = 0.05, box.padding = 0.1,
      segment.colour = "grey55", segment.size = 0.2, min.segment.length = 0.15,
      xlim = c(-LIM, LIM), ylim = c(-LIM, LIM), max.overlaps = Inf, max.iter = 1e5, seed = SEED
    ) +
    scale_colour_gradient(
      low = CONTRIB_LOW, high = CONTRIB_HIGH, limits = contrib_lim, name = "Contribution (%)",
      guide = guide_colourbar(title.vjust = 0.8, barwidth = unit(30, "mm"), barheight = unit(2, "mm"))
    ) +
    coord_equal(xlim = c(-LIM, LIM), ylim = c(-LIM, LIM), expand = FALSE, clip = "off") +
    scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1)) +
    scale_y_continuous(breaks = c(-1, -0.5, 0, 0.5, 1)) +
    labs(x = sprintf("PC%d (%.1f%%)", ax[1], pct_var[ax[1]]),
         y = sprintf("PC%d (%.1f%%)", ax[2], pct_var[ax[2]])) +
    theme_classic(base_size = BASE_PT) +
    theme(
      axis.line       = element_line(linewidth = 0.3, colour = "black"),
      axis.ticks      = element_line(linewidth = 0.3, colour = "black"),
      axis.text       = element_text(colour = "black"),
      legend.key.size = unit(3, "mm"),
      plot.margin     = margin(4, 6, 4, 4)
    )
}

fig <- purrr::map(AXIS_PAIRS, plot_circle) %>%
  wrap_plots(nrow = 1, guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", plot.tag = element_text(size = BASE_PT + 1, face = "bold"))

# --- Save ---------------------------------------------------------------------

save_figure(fig, "FigS2", FIG_WIDTH_MM, FIG_H_MM)

# --- Session ------------------------------------------------------------------

sessionInfo()
