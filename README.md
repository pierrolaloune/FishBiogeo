# FishBiogeo

R code for the manuscript:

> Bouchet P., Brosse S. & Toussaint A. Beyond a common core, humans exploit regionally irreplaceable morphologies of freshwater fishes. Submitted to *Science*.

Data sources and methods are described in the manuscript.

## Repository structure

```
FishBiogeo/
├── fishBiogeo.Rproj      RStudio project (sets the working directory)
├── renv.lock             R and package versions
├── dataPrepared/         Input data
├── scripts/
│   ├── 000_Run_All.R     Runs the whole pipeline
│   ├── 000_Library.R     Installs and loads the packages
│   ├── 000_Function.R    Shared parameters and functions
│   └── 01_ ... 12_       Analysis scripts
├── output/               Tables and intermediate R objects
└── figures/              Figures (PDF and PNG)
```

## Pipeline

Every script starts by loading `000_Library.R` and `000_Function.R`, then reads its inputs from `dataPrepared/` or `output/` and writes its results to `output/` and `figures/`.

Script 01 builds the data set (`dataPrepared/species_realm.rds`) read by most of the other scripts. Scripts 06, 07 and 08 produce the inputs of script 09.

```
01_Data ─┬─ 03_Richness_Uniqueness ── 04_Map_Richness      Fig. 1
         ├─ 05_Overlap                                     Fig. 3
         ├─ 06_Contours ─┐
         ├─ 07_PC_Scores ├─ 09_Core                        Fig. 4, fig. S1
         ├─ 08_Core_TPD ─┘
         ├─ 10_Families_Realm                              Fig. 2
         └─ 12_Family_Table                                fig. S3

02_Data_Tables                                             Data tables
11_PCA_Circle                                              fig. S2
```

| Script | Content | Output |
|---|---|---|
| `01_Data.R` | Merges occurrences, traits, taxonomy and uses | Data set |
| `02_Data_Tables.R` | Basins and species per realm, filtering steps | Supplementary tables |
| `03_Richness_Uniqueness.R` | Morphological richness and uniqueness, null models | Fig. 1 values |
| `04_Map_Richness.R` | Map of richness and uniqueness | Fig. 1 |
| `05_Overlap.R` | Overlap between realms, null model | Fig. 3 |
| `06_Contours.R` | Density contours per realm and use | Fig. 4 input |
| `07_PC_Scores.R` | Mean PC scores, null model and *t*-test | Fig. 4 input |
| `08_Core_TPD.R` | Common core in 4D, null model | Fig. 4 input |
| `09_Core.R` | Common core and PC score distributions | Fig. 4, fig. S1 |
| `10_Families_Realm.R` | Main and endemic families per realm | Fig. 2 |
| `11_PCA_Circle.R` | Correlation circles of the trait PCA | fig. S2 |
| `12_Family_Table.R` | Main families per realm and use | fig. S3 |

## Requirements

- R 4.5.2
- Main packages: tidyverse 2.0.0, sf 1.1-3, funspace 0.2.2, future 1.75.0, furrr 0.4.0, patchwork 1.3.2, rphylopic 1.7.0, officer 0.7.7, flextable 0.10.3

The full list of package versions is in `renv.lock`. To install them:

```r
install.packages("renv")
renv::restore()
```

Without `renv`, `000_Library.R` installs the missing packages from CRAN (current versions) the first time a script is run.

## Running the analysis

1. Download the repository (`git clone https://github.com/pierrolaloune/FishBiogeo.git`, or *Code > Download ZIP*).
2. Open `fishBiogeo.Rproj` in RStudio.
3. In a new R session, run:

```r
source("scripts/000_Run_All.R")
```

The full pipeline takes about 15 minutes on a 12-core computer.

To run a single script, run script 01 once first (and scripts 03, or 06 to 08, before 04 or 09).

## Points to watch

- **Working directory.** All paths are relative to the repository root. Without the `.Rproj`, set it with `setwd()`.
- **Script 01 first.** `dataPrepared/species_realm.rds` is not distributed: it is created by script 01.
- **Long null model.** The null model of script 08 is saved in `output/null_core_tpd_B999.rds` and read back on later runs. Delete this file to recompute it (long).
- **Parallel computing.** Script 05 uses all CPU cores but two. Results do not depend on the number of cores.
- **Reproducibility.** All null models use 999 randomisations and a fixed seed (`SEED = 123` in `000_Function.R`): repeated runs give identical results.
- **Overwritten files.** Each run overwrites `output/` and `figures/`.
- **Internet.** Only needed to install packages; the analyses run offline.
- **macOS and Linux.** `sf` needs the GDAL, GEOS and PROJ system libraries ([installation](https://r-spatial.github.io/sf/#installing)).

## Contact

Pierre Bouchet, Centre de Recherche sur la Biodiversité et l'Environnement (CRBE), Université de Toulouse, France
pierre.bouchet@utoulouse.fr · https://pierrolaloune.github.io/
