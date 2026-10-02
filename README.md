# FishBiogeo

R code and data to compare the morphological functional space of freshwater fish species used by humans across the six biogeographic realms (Neotropic, Afrotropic, Indo-Malay, Australasia, Nearctic, Palearctic). The analysis covers **8,921 native freshwater fish species**, of which **2,322 are used** for fisheries, aquaculture, the aquarium trade or game fishing. It measures how much of the morphospace used species occupy in each realm, how much of it is unique to one realm and how much is shared between realms.

# Repository structure

```
FishBiogeo/
├── fishBiogeo.Rproj                            # RStudio project, sets the working directory
├── dataPrepared/                               # All input data (see Data availability)
├── scripts/
│   ├── 000_Library.R                           # Packages: installs the missing ones, loads all
│   ├── 000_Function.R                          # All functions used by the scripts
│   ├── 000_Run_All.R                           # Runs the whole pipeline in order
│   ├── 00a_Data.R                              # Merges occurrences, traits and uses
│   ├── 00b_PCA_Realm.R                         # Splits the global PCA by realm
│   ├── 01_FD_Metrics.R                         # FRic, FEve, FDiv, FRed per realm x use [LONG]
│   ├── 02a_PC_Scores.R                         # Distribution of species along the PCA axes
│   ├── 02b_Contours.R                          # Functional space contours per realm x use
│   ├── 02c_Loadings.R                          # Trait loadings on the PCA axes
│   ├── 02d_Core.R                              # Morphospace core shared by all realms per use
│   ├── 03a_Unique_FRic.R                       # Functional richness unique to each realm
│   ├── 03b_Map_FRic.R                          # Map of unique functional richness
│   ├── 03c_Families_Use.R                      # Species and family endemism, main families per use
│   ├── 03d_Families_Realm.R                    # Main families (>= 10 used species and > 3%) per realm
│   ├── 04a_Overlap.R                           # Functional overlap between realms [LONG]
│   ├── 04b_Radar.R                             # Mean shared functional space per realm
│   ├── S01_Funspace.R                          # Optional: functional space per realm x use (not in 000_Run_All.R)
│   ├── S02_FRic_Richness.R                     # Supp. figure: FRic vs species richness
│   ├── S03_Species_Table.R                     # Supp. tables: species per use x realm
│   ├── S04_Family_Table.R                      # Supp. tables: families per realm x use
│   ├── S05_Core_PC34.R                         # Supp. figure: morphospace core on PC3-PC4
│   ├── X01_Phylo.R                             # Exploratory: main families on the phylogeny
│   ├── X02_Cichlidae.R                         # Exploratory: Cichlidae in the Afrotropic
│   ├── X03_Family_Restriction.R                # Exploratory: morphospace restriction of families
│   ├── X04_Unique_Cells.R                      # Exploratory: functional cells unique to a realm
│   └── X05_Ridges.R                            # Exploratory: morphospace and PC score densities
├── output/                                     # Tables and R objects written by the scripts
└── figures/                                    # Figures, one folder per script
```

# Data availability

The data used in this study are available on GitHub (https://github.com/pierrolaloune/FishBiogeo). FishMORPH data are available at https://onlinelibrary.wiley.com/doi/10.1111/geb.13395. The occurrence database from Tedesco et al., 2017 is available at https://doi.org/10.6084/m9.figshare.c.3739145. The phylogenetic database from Rabosky et al., 2019 is available at https://doi.org/10.5061/dryad.fc71cp4. FishBase is available at https://www.fishbase.org/. Source data are provided with this paper.

| Dataset | Content | Source / access |
|---|---|---|
| `GloBasinFish.csv` | Occurrences of freshwater fish species in drainage basins, with native/exotic status, extinction status, country and realm (column `Ecoregion`). Semicolon-separated. | Tedesco et al., 2017 |
| `TraitFishImputed.txt` | 11 morphological traits (missing values imputed) and IUCN status per species | Previous study ([FishUsage](https://github.com/pierrolaloune/FishUsage)) |
| `pca_trait.rds` | PCA of the 11 traits for 8,970 species: scores on the first four axes, loadings, and the species x use table (`uses`) | Previous study ([FishUsage](https://github.com/pierrolaloune/FishUsage)) |
| `tpd_trait.rds` | Trait probability density of each species in the four-axis PCA space | Previous study ([FishUsage](https://github.com/pierrolaloune/FishUsage)) |
| `FishMORPH_Traits.rds` | Taxonomy (order, family) of each species | FISHMORPH database |
| `FishMORPH_Phylogeny.rds` | Phylogenetic tree of the species (`ape::phylo`, 10,705 tips), names matching FISHMORPH | Rabosky et al., 2019 |

# Reproducing the analysis

Requires R 4.3 or later (tested with **R 4.3.2** on Windows 11). Follow the steps in order.

## Step 1. Download the repository

With git:

```bash
git clone https://github.com/pierrolaloune/FishBiogeo.git
```

Without git: on the GitHub page, click **Code > Download ZIP** and unzip it. The folder is then called `FishBiogeo-main`, which changes nothing.

## Step 2. Open the project

Double-click `fishBiogeo.Rproj`. RStudio opens with the working directory set to the repository root. All paths in the scripts are relative to this folder.

Without RStudio, set the working directory by hand:

```r
setwd("path/to/FishBiogeo")
```

Check that R finds the data. This must return `TRUE`:

```r
file.exists("dataPrepared/GloBasinFish.csv")
```

Start from an empty session. In RStudio: **Session > Restart R**.

## Step 3. Install the packages

```r
source("scripts/000_Library.R")
```

This installs the missing packages from CRAN with their dependencies, then loads them. The first time, it can take several minutes. If a package cannot be loaded, a warning gives its name.

Versions used for the analysis:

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

## Step 4. Run the whole analysis

```r
source("scripts/000_Run_All.R")
```

The console prints `Running scripts/...` at the start of each script. Messages such as `Picking joint bandwidth of ...` or the `sf` note on planar coordinates are expected. Most scripts run in under a minute.

> **Cached null models [LONG].** The two slowest steps are null models with 999 randomisations. Their results are **stored in** `output/SES_FRed_B999.rds` (script 01) and `output/overlap_ecoregion_ses_pvalues.rds` (script 04a), and the scripts read these files instead of recomputing them. To recompute them from scratch, delete the two files before Step 4. They run in parallel on all CPU cores but two.
>
> **Same results at every run.** Every null model uses a fixed seed.
>
> **No internet needed** once the packages are installed. PhyloPic is only queried if an image listed in `phylopic_manifest.csv` is missing from `phylopic_silhouettes.rds`.

## Step 5 (optional). Run the scripts one by one

Each script loads its own packages, functions and data. It can be run alone once the scripts it depends on have been run at least once.

| Order | Script | Run first |
|---|---|---|
| 1 | `00a_Data.R` | nothing |
| 2 | `00b_PCA_Realm.R` | 00a |
| 3 | `01_FD_Metrics.R` | 00a |
| 4 | `02a_PC_Scores.R` | 00a |
| 5 | `02b_Contours.R` | 00a, 00b |
| 6 | `02c_Loadings.R` | nothing |
| 7 | `02d_Core.R` | 00a, 02b |
| 8 | `03a_Unique_FRic.R` | 00a |
| 9 | `03b_Map_FRic.R` | 00a, 03a |
| 10 | `03c_Families_Use.R` | 00a |
| 11 | `03d_Families_Realm.R` | 00a |
| 12 | `04a_Overlap.R` | 00a |
| 13 | `04b_Radar.R` | 04a |
| 14 | `S02_FRic_Richness.R` | 01 |
| 15 | `S03_Species_Table.R` | nothing |
| 16 | `S04_Family_Table.R` | 00a |
| 17 | `S05_Core_PC34.R` | 00a, 02b |
| | `S01_Funspace.R` (not in `000_Run_All.R`, slow) | 00a, 00b |
| | `X01` to `X05` (not in `000_Run_All.R`) | 00a, plus 00b for X02, 02a and 02b for X05 |

## Step 6. Find the results

Tables and R objects are written to `output/`, figures to `figures/<script name>/`.

| Result | File | Script |
|---|---|---|
| FRic, FEve, FDiv and FRed per realm and use, with SES | `output/Table_Functional_metrics_SES.csv` | 01 |
| Skewness and kurtosis of the PC scores | `output/skew_kurt_PC1_PC2.csv`, `output/skew_kurt_PC3_PC4_supplementary.csv` | 02a |
| Mean PC scores and tests between realms and uses | `output/mean_PC_*.csv` | 02a |
| Functional richness unique to each realm | `output/realm_usage_uniqueness.csv` | 03a |
| Unique functional richness against the global pool | `output/realm_usage_fric_ses.csv` | 03b |
| Morphospace core shared by all realms, and the species in it | `output/morphospace_core_use*.csv`, `output/morphospace_core_species.csv` | 02d |
| Same on PC3-PC4 | `output/morphospace_core_*_PC3PC4.csv` | S05 |
| Species and family endemism | `output/species_endemism_summary.csv`, `output/family_endemism.csv` | 03c |
| Main families per use | `output/top10_families_by_use.csv` | 03c |
| Main and endemic families per realm | `output/top_families_by_realm.csv`, `output/Supplementary_Table_Endemic_Families_byRealm.csv` | 03d |
| Functional overlap between realms | `output/overlap_ecoregion_ses_pvalues.csv` | 04a |
| Species per use and realm, filtering steps | `output/Table_S03_*.csv` | S03 |
| Family composition per realm and use | `output/Supplementary_Table_Families_byRealm*.csv` | S04 |

# Troubleshooting

- `cannot open file 'scripts/000_Library.R'`: the working directory is not the repository root. Go back to Step 2.
- `there is no package called 'missForest'` when `funspace` loads: run `install.packages("missForest")`, then restart R.
- `sf` does not install on macOS or Linux: install GDAL, GEOS and PROJ first (https://r-spatial.github.io/sf/#installing).
- A script stops because a file in `output/` is missing: run the scripts listed in "Run first" (Step 5).

# Contact

**Pierre Bouchet**, CRBE, Université de Toulouse, France

- <pierre.bouchet@utoulouse.fr>
- <pierrebdef@gmail.com>
- https://pierrolaloune.github.io/
