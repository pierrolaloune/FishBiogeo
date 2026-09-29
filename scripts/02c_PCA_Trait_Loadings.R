# --- 02c_PCA_Trait_Loadings ---------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- readRDS("dataPrepared/pca_trait.rds")

## --- (a) Parameters ----------------------------------------------------------

trait_labels <- c(
  elo = "Body elongation (BEl)",
  wid = "Body lateral shape (BLs)",
  es  = "Relative eye size (REs)",
  ep  = "Vertical eye position (VEp)",
  ms  = "Relative maxillary length (RMl)",
  mp  = "Oral gape position (OGp)",
  ps  = "Pectoral fin size (PFs)",
  pp  = "Pectoral fin vertical position (PFv)",
  cs  = "Caudal peduncle throttling (CPt)",
  svl = "Maximum standard body length (SBl)",
  bm  = "Maximum body mass (Bm)"
)

axes_to_plot <- c("Comp.1", "Comp.2", "Comp.3", "Comp.4")
axis_labels  <- c("Comp.1" = "PC1", "Comp.2" = "PC2", "Comp.3" = "PC3", "Comp.4" = "PC4")

pos_col <- "#046865"
neg_col <- "#E53D00"

# --- Loadings -----------------------------------------------------------------

loadings_mat <- unclass(pca_trait$pca_object$loadings)[, axes_to_plot, drop = FALSE]
loadings_mat[, "Comp.1"] <- -loadings_mat[, "Comp.1"]

loadings_df <- loadings_mat %>%
  as.data.frame() %>%
  tibble::rownames_to_column("trait_code") %>%
  pivot_longer(cols = all_of(axes_to_plot), names_to = "axis", values_to = "loading") %>%
  mutate(
    trait = factor(trait_labels[trait_code], levels = rev(unname(trait_labels))),
    axis  = factor(dplyr::recode(axis, !!!axis_labels), levels = unname(axis_labels)),
    sign  = if_else(loading >= 0, "Positive", "Negative")
  )

# --- Figure -------------------------------------------------------------------

p_loadings <- ggplot(loadings_df, aes(x = loading, y = trait, fill = sign)) +
  geom_col(width = 0.68, color = NA) +
  geom_vline(xintercept = 0, color = "grey30", linewidth = 0.4) +
  facet_wrap(~ axis, nrow = 1) +
  scale_fill_manual(values = c(Positive = pos_col, Negative = neg_col), guide = "none") +
  scale_x_continuous(expand = expansion(mult = 0.12)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.spacing      = unit(1.2, "lines"),
    strip.text         = element_text(face = "bold", size = 12),
    axis.text.y        = element_text(size = 10, color = "grey20"),
    axis.text.x        = element_text(size = 8, color = "grey45"),
    axis.ticks.x       = element_line(color = "grey75", linewidth = 0.3),
    panel.border       = element_blank(),
    plot.margin        = margin(10, 14, 10, 10)
  )

print(p_loadings)

# --- Save ---------------------------------------------------------------------

out_dir <- "figures/02c_PCA_Trait_Loadings"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(out_dir, "pca_trait_loadings.png"), p_loadings, width = 11, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "pca_trait_loadings.pdf"), p_loadings, width = 11, height = 4.5, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
