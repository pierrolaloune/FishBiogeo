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
│   ├── 01_Data.R                               # Merges occurrences, traits and uses
│   ├── 02_PCA_Realm.R                          # Splits the global PCA by realm
│   ├── 03_Unique_FRic.R                        # Fig. 1: functional richness unique to each realm, null model Uni
│   ├── 04_Map_FRic.R                           # Fig. 1a-b: map of FRic and uniqueness, null model Glob
│   ├── 05_FD_Metrics.R                         # Table 1: FRic, FEve, FDiv, FRed per realm x use [LONG]
│   ├── 06_Contours.R                           # Fig. 2: functional space contours per realm x use
│   ├── 07_PC_Scores.R                          # Distribution and mean PC scores of used species, null model
│   ├── 08_Core_TPD.R                           # Common core in 4D (TPD), null model and thresholds [LONG]
│   ├── 09_Core.R                               # Fig. 2: common core shared by all realms per use, PC1-PC2 spectra
│   ├── 10_Core_PC34.R                          # Same as Fig. 2 on PC3-PC4
│   ├── 11_Overlap.R                            # Fig. 3: functional overlap between realms [LONG]
│   ├── 12_Families_Realm.R                     # Fig. 4: main families (>= 10 used species and > 3%) per realm
│   ├── 13_PCA_Circle.R                         # Correlation circles of the trait PCA
│   ├── 14_Body_Size.R                          # Body length and mass of used species against their regional pool (SD units)
│   ├── 15_Species_Table.R                      # Species per use x realm
│   └── 16_Family_Table.R                       # Families per realm x use
├── output/                                     # Tables and R objects written by the scripts
└── figures/                                    # Fig1 ... Fig4 and FigS01 ... FigS03 for the paper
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

> **Cached null models [LONG].** The three slowest steps are null models with 999 randomisations. Their results are **stored in** `output/SES_FRed_B999.rds` (script 05), `output/core_tpd_null_B999.rds` (script 08) and `output/overlap_ecoregion_ses_pvalues.rds` (script 11), and the scripts read these files instead of recomputing them. To recompute them from scratch, delete the three files before Step 4. They run in parallel on all CPU cores but two.
>
> **Same results at every run.** Every null model uses a fixed seed.
>
> **P-values of the null models.** All null models use a two-sided permutation P: P = 2 × min[(1 + n null ≥ observed) / (999 + 1), (1 + n null ≤ observed) / (999 + 1)], adjusted with Benjamini-Hochberg within each family of tests. An observed value differs from random when the adjusted P < 0.05; it is higher than random when SES > 0 and lower when SES < 0. Families: the realm x use tests of one metric (four uses together, "All uses" apart) for Fig. 1 and Table 1; the four uses for the core of Fig. 2; the 15 realm pairs of one use for Fig. 3; the six realms for Fig. 4; the six realms of one use and one axis for the mean PC scores (script 07); the four uses of one axis for their dispersion among realms (script 07). The classical tests of script 07 (Kruskal-Wallis, Wilcoxon) are also BH-adjusted.
>
> **No internet needed** once the packages are installed. PhyloPic is only queried if an image listed in `phylopic_manifest.csv` is missing from `phylopic_silhouettes.rds`.

## Step 5 (optional). Run the scripts one by one

Each script loads its own packages, functions and data. It can be run alone once the scripts it depends on have been run at least once.

| Order | Script | Paper | Run first |
|---|---|---|---|
| 1 | `01_Data.R` | | nothing |
| 2 | `02_PCA_Realm.R` | | 01 |
| 3 | `03_Unique_FRic.R` | Fig. 1 | 01 |
| 4 | `04_Map_FRic.R` | Fig. 1a-b | 01, 03 |
| 5 | `05_FD_Metrics.R` | Table 1 | 01 |
| 6 | `06_Contours.R` | Fig. 2 | 01, 02 |
| 7 | `07_PC_Scores.R` | Supplementary | 01 |
| 8 | `08_Core_TPD.R` | Fig. 2 (4D test) | 01 |
| 9 | `09_Core.R` | Fig. 2 | 01, 06, 07, 08 |
| 10 | `10_Core_PC34.R` | Supplementary | 01, 06, 07, 08 |
| 11 | `11_Overlap.R` | Fig. 3 | 01 |
| 12 | `12_Families_Realm.R` | Fig. 4 | 01 |
| 13 | `13_PCA_Circle.R` | Supplementary | nothing |
| 14 | `14_Body_Size.R` | Supplementary | 01 |
| 15 | `15_Species_Table.R` | Supplementary | 01 |
| 16 | `16_Family_Table.R` | Supplementary | 01 |

## Step 6. Find the results

Tables and R objects are written to `output/`. Figures of the paper are written to `figures/Fig1` ... `figures/Fig4` and `figures/FigS01` ... `figures/FigS03`.

| Paper | Result | File | Script |
|---|---|---|---|
| Fig. 1 | Functional richness unique to each realm, null model (Uni) | `output/realm_usage_uniqueness.csv` | 03 |
| Supplementary | Functional richness unique to each realm, null model with draws in each realm's native fauna | `output/realm_usage_fric_uni_regional_table.csv` | 03 |
| Fig. 1 | Realm FRic against the global pool, null model (Glob) | `output/realm_usage_fric_ses.csv` | 04 |
| Table 1 | FRic, FEve, FDiv and FRed per realm and use, null models | `output/Table_Functional_metrics_SES.csv` | 05 |
| Fig. 2 | Morphospace core shared by all realms, and the species in it | `output/morphospace_core_use*.csv`, `output/morphospace_core_species.csv` | 09 |
| Fig. 2 | 4D common core against random draws within each realm, at the 90, 95 and 99% thresholds | `output/morphospace_core_4D_threshold.csv` | 09 (from 08) |
| Fig. 2 | Mean PC1-PC2 scores against random draws within each realm | `output/morphospace_mean_PC_SES_PC1PC2.csv` | 09 (from 07) |
| Supplementary | Same as Fig. 2 on PC3-PC4 | `output/morphospace_*_PC3PC4.csv` | 10 |
| Fig. 3 | Functional overlap between realms, null model | `output/overlap_ecoregion_ses_pvalues.csv` | 11 |
| Fig. 4 | Main and endemic families per realm | `output/top_families_by_realm.csv`, `output/Supplementary_Table_Endemic_Families_byRealm.csv` | 12 |
| Supplementary | Distribution and mean PC scores of used species | `output/skew_kurt_*.csv`, `output/mean_PC_*.csv` | 07 |
| Fig. 2 | Dispersion of the mean PC scores among realms against random draws within each realm | `output/mean_PC_dispersion_null_model.csv` | 07 |
| Supplementary | Body length and mass of used species against their regional pool, in SD units | `output/body_size_z_*.csv` | 14 |
| Supplementary | Species per use x realm | `output/Table_S03_*.csv` | 15 |
| Supplementary | Families per realm x use | `output/Supplementary_Table_Families_byRealm*.csv` | 16 |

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
