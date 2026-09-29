# --- S02_FRic_vs_Species_Richness ---------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

FD_obs <- read.csv("output/FD_obs_realm_use.csv", stringsAsFactors = FALSE)

## --- (a) Parameters ----------------------------------------------------------

include_full_pool <- TRUE

point_col <- "grey25"
line_col  <- "darkorange"
band_col  <- "darkorange"

out_dir <- "figures/S02_FRic_vs_Species_Richness"
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create("output", showWarnings = FALSE, recursive = TRUE)

## --- (b) Filter --------------------------------------------------------------

plot_df <- FD_obs %>%
  transmute(
    Realm    = str_squish(Realm),
    Usage    = str_squish(Usage),
    FRic     = as.numeric(FRic),
    Richness = as.integer(Richness)
  ) %>%
  filter(if (include_full_pool) TRUE else Usage != "All") %>%
  arrange(Richness)

stopifnot(nrow(plot_df) > 0, !anyNA(plot_df$FRic), !anyNA(plot_df$Richness))

# --- Model --------------------------------------------------------------------

fit  <- lm(FRic ~ Richness, data = plot_df)
sfit <- summary(fit)

r2   <- sfit$r.squared
pval <- unname(pf(sfit$fstatistic[1L], sfit$fstatistic[2L], sfit$fstatistic[3L],
                  lower.tail = FALSE))

print(sfit)

annot_label <- paste0(
  "R^2 == ", sprintf("%.2f", r2), " * ',' ~~ ", fmt_p_label(pval)
)

# --- Figure -------------------------------------------------------------------

p <- ggplot(plot_df, aes(x = Richness, y = FRic)) +
  geom_smooth(
    method = "lm", formula = y ~ x, se = TRUE,
    colour = line_col, fill = band_col,
    linewidth = 0.8, alpha = 0.15
  ) +
  geom_point(
    shape = 21, size = 3, stroke = 0.4,
    fill = point_col, colour = "white", alpha = 0.9
  ) +
  annotate(
    "text",
    x = -Inf, y = Inf, label = annot_label, parse = TRUE,
    hjust = -0.15, vjust = 1.8, size = 4.2, colour = "grey15"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.06))) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.10))) +
  labs(
    x = "Species richness",
    y = "Functional richness (FRic)"
  ) +
  theme_classic(base_size = 13, base_family = "sans") +
  theme(
    axis.line    = element_line(colour = "grey25", linewidth = 0.4),
    axis.ticks   = element_line(colour = "grey25", linewidth = 0.4),
    axis.text    = element_text(colour = "grey20"),
    axis.title   = element_text(colour = "grey10"),
    axis.title.x = element_text(margin = margin(t = 9)),
    axis.title.y = element_text(margin = margin(r = 9)),
    plot.title   = element_blank(),
    plot.margin  = margin(14, 16, 12, 14)
  )

print(p)

# --- Save ---------------------------------------------------------------------

readr::write_csv(plot_df, "output/FRic_vs_species_richness.csv")

ggsave(file.path(out_dir, "S02_FRic_vs_species_richness.pdf"), p,
       width = 6, height = 4.8, bg = "white")
ggsave(file.path(out_dir, "S02_FRic_vs_species_richness.png"), p,
       width = 6, height = 4.8, dpi = 300, bg = "white")

# --- Session ------------------------------------------------------------------

sessionInfo()
