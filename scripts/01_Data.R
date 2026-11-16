# --- 01_Data ------------------------------------------------------------------

# Merges occurrences (Tedesco et al. 2017), morphological traits, taxonomy
# (FISHMORPH) and human uses, and keeps the native, extant species with
# complete traits assigned to a realm. Output: one row per species x realm,
# read by all the other scripts.

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

occurrences <- read.csv("dataPrepared/GloBasinFish.csv", sep = ";", header = TRUE)

traits <- read.table("dataPrepared/TraitFishImputed.txt", header = TRUE, sep = "",
                     stringsAsFactors = FALSE, check.names = FALSE)

pca_trait <- readRDS("dataPrepared/pca_trait.rds")
taxonomy  <- readRDS("dataPrepared/FishMORPH_Traits.rds")

## --- (a) Parameters ----------------------------------------------------------

TRAITS <- c("es", "ep", "ms", "mp", "elo", "wid", "pp", "ps", "cs", "svl", "bm")

# --- Merge --------------------------------------------------------------------

traits_tbl <- traits %>%
  rownames_to_column("Species") %>%
  transmute(sp_key = str_to_lower(str_squish(Species)), across(all_of(TRAITS)))

uses_tbl <- pca_trait$uses %>%
  rownames_to_column("Species") %>%
  transmute(sp_key = str_to_lower(str_squish(Species)),
            across(all_of(colnames(pca_trait$uses)), as.integer))

taxonomy_tbl <- taxonomy %>%
  transmute(Species = str_squish(str_replace_all(Genus.species, "\\.", " ")),
            Order   = as.character(Order),
            Family  = as.character(Family)) %>%
  distinct(Species, .keep_all = TRUE)

# Australasia and Oceania combined (Oceania alone has too few species)
species_realm <- occurrences %>%
  transmute(
    Species        = str_squish(str_replace_all(X6.Fishbase.Valid.Species.Name, "\\.", " ")),
    Realm          = if_else(Ecoregion == "Oceania", "Australasia", Ecoregion),
    Native_Exotic  = X3.Native.Exotic.Status,
    Status_extinct = Status.ext,
    sp_key         = str_to_lower(Species)
  ) %>%
  left_join(traits_tbl, by = "sp_key") %>%
  drop_na(all_of(TRAITS)) %>%
  filter(
    Native_Exotic == "native",
    Status_extinct == "null",
    Realm %in% REALMS,
    Species != ""
  ) %>%
  distinct(Realm, Species, .keep_all = TRUE) %>%
  left_join(uses_tbl, by = "sp_key") %>%
  left_join(taxonomy_tbl, by = "Species") %>%
  select(Realm, Species, Order, Family, all_of(TRAITS), all_of(colnames(pca_trait$uses)))

# Every species must have a PCA position, a TPD and a family
stopifnot(
  all(species_realm$Species %in% rownames(pca_trait$uses)),
  !anyNA(species_realm[, colnames(pca_trait$uses)]),
  !anyNA(species_realm$Family)
)

message(n_distinct(species_realm$Species), " species, ", nrow(species_realm), " species x realm records")

# --- Save ---------------------------------------------------------------------

saveRDS(species_realm, "dataPrepared/species_realm.rds")

# --- Session ------------------------------------------------------------------

sessionInfo()
