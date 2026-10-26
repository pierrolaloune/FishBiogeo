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
│   ├── 01a_Unique_FRic.R                       # Fig. 1: functional richness unique to each realm, null model Uni
│   ├── 01b_Map_FRic.R                          # Fig. 1a-b: map of FRic and uniqueness, null model Glob
│   ├── 02_FD_Metrics.R                         # Table 1: FRic, FEve, FDiv, FRed per realm x use [LONG]
│   ├── 03a_Contours.R                          # Fig. 2: functional space contours per realm x use
│   ├── 03b_Core.R                              # Fig. 2: common core shared by all realms per use, PC1-PC2 spectra
│   ├── 04_Overlap.R                            # Fig. 3: functional overlap between realms [LONG]
│   ├── 05_Families_Realm.R                     # Fig. 4: main families (>= 10 used species and > 3%) per realm
│   ├── S01_Core_PC34.R                         # Fig. S1: same as Fig. 2 on PC3-PC4
│   ├── S02_PC_Scores.R                         # Fig. S2: distribution of used species along the PCA axes
│   ├── S03_Core_TPD.R                          # Common core in 4D (TPD), null model and thresholds [LONG]
│   ├── X01_Phylo.R                             # Not in the paper: main families on the phylogeny
│   ├── X02_Cichlidae.R                         # Not in the paper: Cichlidae in the Afrotropic
│   ├── X03_Family_Restriction.R                # Not in the paper: morphospace restriction of families
│   ├── X04_Unique_Cells.R                      # Not in the paper: functional cells unique to a realm
│   ├── X05_Ridges.R                            # Not in the paper: morphospace and PC score densities
│   ├── X06_Loadings.R                          # Not in the paper: trait loadings on the PCA axes
│   ├── X07_Families_Use.R                      # Not in the paper: species and family endemism, main families per use
│   ├── X08_Radar.R                             # Not in the paper: mean shared functional space per realm
│   ├── X09_Funspace.R                          # Not in the paper: functional space per realm x use (slow)
│   ├── X10_FRic_Richness.R                     # Not in the paper: FRic vs species richness
│   ├── X11_Species_Table.R                     # Not in the paper: species per use x realm
│   └── X12_Family_Table.R                      # Not in the paper: families per realm x use
├── output/                                     # Tables and R objects written by the scripts
└── figures/                                    # Fig1 ... Fig4, FigS1 and FigS2 for the paper; figures/<script name> for X scripts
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

> **Cached null models [LONG].** The three slowest steps are null models with 999 randomisations. Their results are **stored in** `output/SES_FRed_B999.rds` (script 02), `output/S03_core_tpd_null_B999.rds` (script S03) and `output/overlap_ecoregion_ses_pvalues.rds` (script 04), and the scripts read these files instead of recomputing them. To recompute them from scratch, delete the three files before Step 4. They run in parallel on all CPU cores but two.
>
> **Same results at every run.** Every null model uses a fixed seed.
>
> **P-values of the null models.** All null models use a two-sided permutation P: P = 2 × min[(1 + n null ≥ observed) / (999 + 1), (1 + n null ≤ observed) / (999 + 1)], adjusted with Benjamini-Hochberg within each family of tests. An observed value differs from random when the adjusted P < 0.05; it is higher than random when SES > 0 and lower when SES < 0. Families: the realm x use tests of one metric (four uses together, "All uses" apart) for Fig. 1 and Table 1; the four uses for the core of Fig. 2; the 15 realm pairs of one use for Fig. 3; the six realms for Fig. 4; the six realms of one use and one axis for Fig. S2. The classical tests of script S02 (Kruskal-Wallis, Wilcoxon) are also BH-adjusted.
>
> **No internet needed** once the packages are installed. PhyloPic is only queried if an image listed in `phylopic_manifest.csv` is missing from `phylopic_silhouettes.rds`.

## Step 5 (optional). Run the scripts one by one

Each script loads its own packages, functions and data. It can be run alone once the scripts it depends on have been run at least once.

| Order | Script | Paper | Run first |
|---|---|---|---|
| 1 | `00a_Data.R` | | nothing |
| 2 | `00b_PCA_Realm.R` | | 00a |
| 3 | `01a_Unique_FRic.R` | Fig. 1 | 00a |
| 4 | `01b_Map_FRic.R` | Fig. 1a-b | 00a, 01a |
| 5 | `02_FD_Metrics.R` | Table 1 | 00a |
| 6 | `03a_Contours.R` | Fig. 2 | 00a, 00b |
| 7 | `S02_PC_Scores.R` | Fig. S2 | 00a |
| 8 | `S03_Core_TPD.R` | Fig. 2 (4D test) | 00a |
| 9 | `03b_Core.R` | Fig. 2 | 00a, 03a, S02, S03 |
| 10 | `S01_Core_PC34.R` | Fig. S1 | 00a, 03a, S02, S03 |
| 11 | `04_Overlap.R` | Fig. 3 | 00a |
| 12 | `05_Families_Realm.R` | Fig. 4 | 00a |
| | `X01` to `X12` (not in `000_Run_All.R`, not in the paper) | | 00a, plus 00b for X02 and X09, S02 and 03a for X05, 04 for X08, 02 for X10 |

## Step 6. Find the results

Tables and R objects are written to `output/`. Figures of the paper are written to `figures/Fig1` ... `figures/Fig4`, `figures/FigS1` and `figures/FigS2`, those of the X scripts to `figures/<script name>/`.

| Paper | Result | File | Script |
|---|---|---|---|
| Fig. 1 | Functional richness unique to each realm, null model (Uni) | `output/realm_usage_uniqueness.csv` | 01a |
| Fig. 1 | Realm FRic against the global pool, null model (Glob) | `output/realm_usage_fric_ses.csv` | 01b |
| Table 1 | FRic, FEve, FDiv and FRed per realm and use, null models | `output/Table_Functional_metrics_SES.csv` | 02 |
| Fig. 2 | Morphospace core shared by all realms, and the species in it | `output/morphospace_core_use*.csv`, `output/morphospace_core_species.csv` | 03b |
| Fig. 2 | 4D common core against random draws within each realm, at the 90, 95 and 99% thresholds | `output/morphospace_core_4D_threshold.csv` | 03b (from S03) |
| Fig. 2 | Mean PC1-PC2 scores against random draws within each realm | `output/morphospace_mean_PC_SES_PC1PC2.csv` | 03b (from S02) |
| Fig. S1 | Same as Fig. 2 on PC3-PC4 | `output/morphospace_*_PC3PC4.csv` | S01 |
| Fig. 3 | Functional overlap between realms, null model | `output/overlap_ecoregion_ses_pvalues.csv` | 04 |
| Fig. 4 | Main and endemic families per realm | `output/top_families_by_realm.csv`, `output/Supplementary_Table_Endemic_Families_byRealm.csv` | 05 |
| Fig. S2 | Distribution and mean PC scores of used species | `output/skew_kurt_*.csv`, `output/mean_PC_*.csv` | S02 |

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
