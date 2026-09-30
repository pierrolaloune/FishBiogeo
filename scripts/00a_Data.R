# --- 00a_Data -----------------------------------------------------------------

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

GloBasinFish <- read.csv(
  "dataPrepared/GloBasinFish.csv",
  sep = ";",
  header = TRUE
)

TraitFishImputed <- read.table(
  file = "dataPrepared/TraitFishImputed.txt",
  header = TRUE,
  sep = "",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

pca_trait <- readRDS("dataPrepared/pca_trait.rds")

## --- (a) Parameters ----------------------------------------------------------

target_traits <- c("es", "ep", "ms", "mp", "elo", "wid",
                   "pp", "ps", "cs", "svl", "bm")

# --- Occurrence data ----------------------------------------------------------

GloBasinFish_raw <- GloBasinFish %>%
  transmute(
    Basin            = X1.Basin.Name,
    Native_Exotic    = X3.Native.Exotic.Status,
    Species          = str_replace_all(X6.Fishbase.Valid.Species.Name, "\\.", " "),
    Occurence_status = X7.Occurrence.Status,
    Status_extinct   = Status.ext,
    Country          = Country,
    Ecoregion        = Ecoregion
  ) %>%
  mutate(
    Species = str_squish(Species),
    sp_key  = str_to_lower(Species)
  )

# --- Traits -------------------------------------------------------------------

traits_tbl <- TraitFishImputed %>%
  as.data.frame() %>%
  rownames_to_column(var = "Species") %>%
  mutate(
    Species = str_squish(Species),
    sp_key  = str_to_lower(Species)
  ) %>%
  rename(IUCN_trait = IUCN)

GloBasinFish_merged <- GloBasinFish_raw %>%
  left_join(
    traits_tbl %>% select(-Species),
    by = "sp_key"
  ) %>%
  select(-sp_key)

# --- Human uses ---------------------------------------------------------------

uses_tbl <- pca_trait$uses %>%
  rownames_to_column(var = "Species") %>%
  mutate(
    Species     = str_squish(Species),
    Species_key = str_to_lower(Species)
  ) %>%
  rename(
    game_fish = `Game fish`,
    all_uses  = `All uses`
  ) %>%
  mutate(
    across(c(Fisheries, Aquaculture, Aquarium, game_fish, Bait, all_uses),
           ~ as.integer(.x))
  )

GloBasinFish_with_uses <- GloBasinFish_merged %>%
  mutate(Species_key = str_to_lower(str_squish(Species))) %>%
  left_join(
    uses_tbl %>%
      select(Species_key, Fisheries, Aquaculture, Aquarium,
             game_fish, Bait, all_uses),
    by = "Species_key"
  ) %>%
  select(-Species_key)

GloBasinFish_clean <- GloBasinFish_with_uses %>%
  tidyr::drop_na(all_of(target_traits)) %>%
  mutate(
    Ecoregion = if_else(Ecoregion == "Oceania", "Australasia", Ecoregion)
  )

# --- Save ---------------------------------------------------------------------

dir.create("dataPrepared", showWarnings = FALSE, recursive = TRUE)

saveRDS(GloBasinFish_clean, "dataPrepared/GloBasinFish_clean.rds")

# --- Session ------------------------------------------------------------------

sessionInfo()
