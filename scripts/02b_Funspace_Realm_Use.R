# --- 02b_Funspace_Realm_Use ---------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

pca_trait <- readRDS("dataPrepared/pca_trait.rds")
GloBasinFish_clean <- readRDS("dataPrepared/GloBasinFish_clean.rds")

## --- (a) Parameters ----------------------------------------------------------

usage_cols <- c("Fisheries", "Aquaculture", "Aquarium", "Game fish")

pc_sets <- list(
  PC1PC2 = c(1, 2),
  PC3PC4 = c(3, 4)
)

eco_order <- c(
  "World",
  "Afrotropic",
  "Australasia",
  "Indo-Malay",
  "Nearctic",
  "Neotropic",
  "Palearctic"
)

eco_palette <- eco_palette[eco_order[-1]]

N_DIVISIONS     <- 200
BUILD_THRESHOLD <- 0.999
QUANT_LEVEL     <- 0.95
LOW_N_THRESHOLD <- 10

FILL_ALPHA <- 0.10
LINE_ALPHA <- 0.60
LINEWIDTH  <- 0.7

out_dir <- "figures/02b_Funspace_Realm_Use"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## --- (b) Filter --------------------------------------------------------------

eco_species_all <- GloBasinFish_clean %>%
  mutate(Native_Exotic = tolower(Native_Exotic)) %>%
  filter(
    !is.na(Ecoregion),
    Ecoregion != "",
    Native_Exotic == "native",
    Status_extinct == "null"
  ) %>%
  distinct(Ecoregion, Species)

ecoregions <- eco_order[eco_order %in% unique(eco_species_all$Ecoregion)]

# --- Contours -----------------------------------------------------------------

contour_list   <- list()
n_summary_list <- list()

for (pc_set_name in names(pc_sets)) {
  PCs <- pc_sets[[pc_set_name]]

  for (usage in usage_cols) {
    for (eco in ecoregions) {

      message("Contour: ", pc_set_name, " | ", usage, " | ", eco)

      pca_eco <- read_pca_eco(eco)
      if (is.null(pca_eco)) next

      pca_eco <- flip_pc1(pca_eco)
      pca_sub <- subset_pca_to_ecoregion(pca_eco, eco, eco_species_all)

      built  <- build_funspace_with_n(pca_sub, usage = usage, PCs = PCs,
                                      n_divisions = N_DIVISIONS, threshold = BUILD_THRESHOLD)
      ctr_df <- extract_contour_df(built$fs, quant_level = QUANT_LEVEL)

      n_summary_list[[length(n_summary_list) + 1]] <- tibble(
        PCset = pc_set_name,
        Usage = usage,
        Ecoregion = eco,
        n_used = built$n_used,
        contour_drawn = !is.null(ctr_df),
        low_n_flag = built$n_used < LOW_N_THRESHOLD
      )

      if (is.null(ctr_df)) next

      contour_list[[length(contour_list) + 1]] <- ctr_df %>%
        mutate(
          PCset = pc_set_name,
          Usage = usage,
          Ecoregion = eco,
          n_used = built$n_used,
          low_n_flag = built$n_used < LOW_N_THRESHOLD
        )
    }
  }
}

contours_all <- bind_rows(contour_list)

n_summary <- bind_rows(n_summary_list) %>%
  mutate(
    Usage = factor(Usage, levels = usage_cols),
    Ecoregion = factor(Ecoregion, levels = eco_order)
  ) %>%
  arrange(PCset, Usage, Ecoregion)

# --- Figure -------------------------------------------------------------------

## --- (a) All uses ------------------------------------------------------------

p_pc12 <- plot_contours_overlap(contours_all, "PC1PC2", pc_sets$PC1PC2, usage_cols, eco_order,
                                eco_palette, LOW_N_THRESHOLD, FILL_ALPHA, LINE_ALPHA, LINEWIDTH)
p_pc34 <- plot_contours_overlap(contours_all, "PC3PC4", pc_sets$PC3PC4, usage_cols, eco_order,
                                eco_palette, LOW_N_THRESHOLD, FILL_ALPHA, LINE_ALPHA, LINEWIDTH)

## --- (b) One use -------------------------------------------------------------

individual_panels <- list()

for (pc_set_name in names(pc_sets)) {
  lims <- get_shared_limits(contours_all, pc_set_name)

  for (usage in usage_cols) {
    key <- paste(sanitize_name(usage), pc_set_name, sep = "_")
    individual_panels[[key]] <- plot_usage_contours(
      contours_all, usage, pc_set_name, pc_sets[[pc_set_name]], lims, eco_order,
      eco_palette, LOW_N_THRESHOLD, FILL_ALPHA, LINE_ALPHA, LINEWIDTH
    )
  }
}

individual_panels <- individual_panels[!vapply(individual_panels, is.null, logical(1))]

# --- Save ---------------------------------------------------------------------

saveRDS(contours_all, "output/realm_contours_overlap.rds")
saveRDS(n_summary, "output/realm_contours_n_summary.rds")
readr::write_csv(n_summary, "output/realm_contours_n_summary.csv")

ggsave(file.path(out_dir, "Realm_Contours_Overlap_PC1PC2.png"), p_pc12,
       width = 18, height = 4.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Realm_Contours_Overlap_PC1PC2.pdf"), p_pc12,
       width = 18, height = 4.2, bg = "white")
ggsave(file.path(out_dir, "Realm_Contours_Overlap_PC3PC4.png"), p_pc34,
       width = 18, height = 4.2, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Realm_Contours_Overlap_PC3PC4.pdf"), p_pc34,
       width = 18, height = 4.2, bg = "white")

for (key in names(individual_panels)) {
  ggsave(file.path(out_dir, paste0("Realm_Contours_", key, ".png")),
         individual_panels[[key]], width = 6, height = 5.6, dpi = 300, bg = "white")
  ggsave(file.path(out_dir, paste0("Realm_Contours_", key, ".pdf")),
         individual_panels[[key]], width = 6, height = 5.6, bg = "white")
}

# --- Session ------------------------------------------------------------------

sessionInfo()
