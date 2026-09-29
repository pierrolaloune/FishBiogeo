# FishBiogeo

R code and data to compare the morphological functional space of freshwater fish species used by humans (fisheries, aquaculture, aquarium trade, game fishing) across six biogeographic realms: Neotropic, Afrotropic, Indo-Malay, Australasia, Nearctic and Palearctic.

## Structure

```
FishBiogeo/
├── fishBiogeo.Rproj
├── scripts/        analysis scripts and functions
├── dataPrepared/   input data
├── output/         tables and objects written by the scripts
└── figures/        figures written by the scripts, one folder per script
```

All paths are relative to the repository root. Open `fishBiogeo.Rproj`, or set the working directory to the repository root, before running any script.

## Data

All inputs are in `dataPrepared/`. Nothing else is needed.

| File | Content |
|---|---|
| `GloBasinFish.csv` | Occurrences of freshwater fish species in drainage basins, built from the occurrence table of Tedesco et al. (2017), with native/exotic status, extinction status, country and realm (column `Ecoregion`). Semicolon-separated. |
| `TraitFishImputed.txt` | 11 morphological traits (missing values imputed) and IUCN status per species. From Bouchet et al. (2026). |
| `pca_trait.rds` | PCA of the 11 traits for 8,970 species: scores on the first four axes, loadings, and the species × use table (`uses`). From Bouchet et al. (2026). |
| `tpd_trait.rds` | Trait probability density of each species in the four-axis PCA space (`TPDsp` object). From Bouchet et al. (2026). |
| `FishMORPH_Traits.rds` | FISHMORPH database (Brosse et al. 2021), used here for taxonomy (order, family). |
| `FishMORPH_Phylogeny.rds` | Phylogenetic tree matching the FISHMORPH species names (`ape::phylo`, 10,705 tips). |
| `realms_dissolved.rds` | Polygons of the six realms (`sf`), obtained by dissolving the drainage basins of Tedesco et al. (2017) with `build_realms_from_basins()` in `000_Function.R`. |
| `phylopic_manifest.csv` | PhyloPic image chosen for each family (UUID, attribution, licence). |
| `phylopic_silhouettes.rds` | Local copy of these images. PhyloPic is only queried if an image listed in the manifest is missing. |

## Cached null models

Two null models (999 randomisations) are slow to run. Their results are stored in `output/` and are read directly when the files exist:

- `output/SES_FRed_B999.rds`: functional redundancy per realm and use (`01_Functional_Metrics_Realm_Use.R`)
- `output/overlap_ecoregion_ses_pvalues.rds`: functional overlap between realms (`04a_Overlap_Realm.R`)

Delete these files to recompute them. All other null models are recomputed at each run. Every null model uses a fixed seed.

## Requirements

Tested with R 4.3.2 and the following package versions:

| Package | Version | Package | Version |
|---|---|---|---|
| tidyverse | 2.0.0 | future | 1.34.0 |
| patchwork | 1.3.2 | furrr | 0.3.1 |
| cowplot | 1.2.0 | sf | 1.0.20 |
| ggridges | 0.5.7 | rnaturalearth | 1.2.0 |
| ggrepel | 0.9.6 | rnaturalearthdata | 1.0.0 |
| paletteer | 1.7.0 | rphylopic | 1.7.0 |
| funspace | 0.2.2 | grImport2 | 0.3.3 |
| ape | 5.8.1 | moments | 0.14.1 |
| mvtnorm | 1.3.3 | | |

`scripts/000_Library.R` installs missing packages from CRAN and loads them. Every script sources it, together with `scripts/000_Function.R`.

## Running the analysis

From the repository root:

```r
source("scripts/000_Run_All.R")
```

This runs the scripts below in order. They can also be run one at a time in the same order. `00a_LoadData.R` must be run first: it creates `dataPrepared/GloBasinFish_clean.rds`, which most other scripts read.

| Script | Description |
|---|---|
| `00a_LoadData.R` | Merges occurrences, traits and uses, and keeps species with complete traits. |
| `00b_PCA_by_Realm.R` | Splits the global PCA by realm (`output/pca_<realm>.rds`). |
| `01_Functional_Metrics_Realm_Use.R` | FRic, FEve, FDiv and FRed per realm and use, with null models. |
| `02a_PCA_Distribution.R` | Distribution of species along the PCA axes: skewness and kurtosis, mean scores, tests between realms and between uses, null model. |
| `02b_Funspace_Realm_Use.R` | Functional space contours per realm and use. |
| `02c_PCA_Trait_Loadings.R` | Trait loadings on the PCA axes. |
| `02d_Fig_Morphospace_Use_Realm.R` | Combined morphospace figure, built from the outputs of 02a and 02b. |
| `03a_Unique_FRic_Realm_Use.R` | Functional richness unique to each realm, per use, with null model. |
| `03b_Map_FRic_Realm_Use.R` | Map of unique functional richness per realm, with a global null model. Uses the output of 03a. |
| `03d_Unique_Species_Phylo_Realm.R` | Species and family endemism per realm and use, phylogenetic figures. |
| `03e_Top10_Families_Realm_Map.R` | Ten main families of used species per realm, and endemic families with null model. |
| `04a_Overlap_Realm.R` | Functional overlap between realms per use, with null model. |
| `04b_Radar_Overlap_Realm.R` | Mean shared functional space per realm. Uses the output of 04a. |
| `S01_Funspace_Realm_Use.R` | Supplementary figure: functional space per realm and use. |
| `S02_FRic_vs_Species_Richness.R` | Supplementary figure: functional richness against species richness. Uses the output of 01. |
| `S03_Table_Species_Use_Realm.R` | Supplementary tables: species per use and realm, and filtering steps. |
| `S04_Table_Families_Realm.R` | Supplementary tables: family composition per realm and use. |

Tables are written to `output/` and figures to `figures/<script name>/`.

Scripts `X01` to `X04` are exploratory and are not run by `000_Run_All.R`:

- `X01_Phylo_Family_Arcs.R`: main families per use on the phylogeny
- `X02_Cichlidae_Afrotropic_Morphospace.R`: morphospace of Cichlidae in the Afrotropic realm
- `X03_Family_Morphospace_Restriction.R`: morphospace restriction of families per realm
- `X04_Unique_Cells_Funspace_Realm.R`: functional space cells unique to each realm

## References

Bouchet, P. et al. (2026). Code and data: https://github.com/pierrolaloune/FishUsage

Brosse, S. et al. (2021). FISHMORPH: A global database on morphological traits of freshwater fishes. *Global Ecology and Biogeography*, 30, 2330–2336.

Tedesco, P. A. et al. (2017). A global database on freshwater fish species occurrence in drainage basins. *Scientific Data*, 4, 170141.
