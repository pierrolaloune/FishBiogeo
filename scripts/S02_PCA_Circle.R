# --- S02_PCA_Circle ------------------------------------------------------------

# Correlation circles of the trait PCA (PC1-PC2 and PC3-PC4). PC1 is flipped so
# that species with high PC1 scores have a large body mass (same as S03, X06).

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- readRDS("dataPrepared/pca_trait.rds")

## --- (a) Parameters ----------------------------------------------------------

# Trait names from FISHMORPH (Brosse et al. 2021, Global Ecol Biogeogr);
# body mass is not a FISHMORPH trait
trait_labels <- c(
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
contrib_low  <- "#BDBDBD"
contrib_high <- "#046865"

axis_pairs <- list(c("Comp.1", "Comp.2"), c("Comp.3", "Comp.4"))

base_size <- 7
label_mm  <- 4.5 / .pt
lim       <- 1.5

# --- Trait-axis correlations --------------------------------------------------

pca_obj <- pca_trait$pca_object
sdev    <- pca_obj$sdev
pct_var <- 100 * sdev^2 / sum(sdev^2)

# Scaled traits: correlation = loading x sd of the component
cor_mat <- sweep(unclass(pca_obj$loadings), 2, sdev, "*")
cor_mat[, "Comp.1"] <- -cor_mat[, "Comp.1"]

cor_df <- cor_mat %>%
  as.data.frame() %>%
  tibble::rownames_to_column("trait_code") %>%
  mutate(label = trait_labels[trait_code])

# Contribution (%) of each trait to a plane: squared loadings weighted by the
# eigenvalues of the two axes
contrib_plane <- function(ax) {
  eig <- sdev[ax]^2
  100 * colSums(t(unclass(pca_obj$loadings)[, ax]^2) * eig) / sum(eig)
}

contrib_all <- purrr::map(axis_pairs, contrib_plane)
contrib_lim <- c(0, max(unlist(contrib_all)))

print(cor_df %>% select(label, Comp.1:Comp.4), digits = 2)
print(round(sapply(contrib_all, identity), 1))

circle_df <- tibble(t = seq(0, 2 * pi, length.out = 361)) %>%
  mutate(x = cos(t), y = sin(t))

# --- Figure -------------------------------------------------------------------

make_circle <- function(ax) {
  pc  <- as.integer(sub("Comp.", "", ax, fixed = TRUE))
  df  <- cor_df %>%
    transmute(label, x = .data[[ax[1]]], y = .data[[ax[2]]],
              contrib = contrib_plane(ax)[trait_code])

  # Labels anchored on the arrow tips and pushed outwards; points along the
  # arrows (empty labels) keep the labels off them
  obstacles <- df %>%
    tidyr::expand_grid(f = seq(0, 0.95, by = 0.05)) %>%
    transmute(x = x * f, y = y * f, label = "", nx = 0, ny = 0)

  labels_df <- df %>%
    mutate(r = sqrt(x^2 + y^2), nx = 0.12 * x / r, ny = 0.12 * y / r) %>%
    select(x, y, label, nx, ny) %>%
    bind_rows(obstacles)

  ggplot(df) +
    geom_hline(yintercept = 0, color = "grey70", linewidth = 0.25, linetype = "dashed") +
    geom_vline(xintercept = 0, color = "grey70", linewidth = 0.25, linetype = "dashed") +
    geom_path(data = circle_df, aes(x, y), color = "grey40", linewidth = 0.35) +
    geom_segment(
      aes(x = 0, y = 0, xend = x, yend = y, color = contrib),
      linewidth = 0.5,
      arrow = arrow(length = unit(1.4, "mm"), type = "closed")
    ) +
    ggrepel::geom_text_repel(
      data = labels_df,
      aes(x = x, y = y, label = label),
      nudge_x = labels_df$nx, nudge_y = labels_df$ny,
      size = label_mm, color = "grey15",
      point.size = 0.5, point.padding = 0.05, box.padding = 0.1,
      segment.color = "grey55", segment.size = 0.2, min.segment.length = 0.15,
      xlim = c(-lim, lim), ylim = c(-lim, lim),
      max.overlaps = Inf, max.iter = 1e5, seed = 1
    ) +
    scale_color_gradient(
      low = contrib_low, high = contrib_high, limits = contrib_lim,
      name = "Contribution (%)",
      guide = guide_colorbar(title.vjust = 0.8, barwidth = unit(30, "mm"), barheight = unit(2, "mm"))
    ) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE, clip = "off") +
    scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1)) +
    scale_y_continuous(breaks = c(-1, -0.5, 0, 0.5, 1)) +
    labs(
      x = sprintf("PC%d (%.1f%%)", pc[1], pct_var[pc[1]]),
      y = sprintf("PC%d (%.1f%%)", pc[2], pct_var[pc[2]])
    ) +
    theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.line       = element_line(linewidth = 0.3, color = "black"),
      axis.ticks      = element_line(linewidth = 0.3, color = "black"),
      axis.text       = element_text(color = "black"),
      legend.position = "bottom",
      legend.key.size = unit(3, "mm"),
      plot.margin     = margin(4, 6, 4, 4)
    )
}

p_circle <- purrr::map(axis_pairs, make_circle) %>%
  patchwork::wrap_plots(nrow = 1, guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    plot.tag        = element_text(size = base_size + 1, face = "bold")
  )

print(p_circle)

# --- Save ---------------------------------------------------------------------

out_dir <- "figures/FigS02"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Science double-column width (18 cm)
ggsave(file.path(out_dir, "FigS02_PCA_circle.pdf"), p_circle, width = 18, height = 9.4, units = "cm",
       device = cairo_pdf)
ggsave(file.path(out_dir, "FigS02_PCA_circle.tiff"), p_circle, width = 18, height = 9.4, units = "cm",
       dpi = 600, compression = "lzw", bg = "white")
ggsave(file.path(out_dir, "FigS02_PCA_circle.png"), p_circle, width = 18, height = 9.4, units = "cm",
       dpi = 600, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
