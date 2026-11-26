# FishBiogeo

R code for the manuscript:

> Bouchet P., Brosse S. & Toussaint A. Beyond a common core, humans exploit regionally irreplaceable morphologies of freshwater fishes. Submitted to *Science*.

Data sources and methods are described in the manuscript and its Supplementary Materials.

## Quick start

1. Download the repository (`git clone https://github.com/pierrolaloune/FishBiogeo.git`, or *Code > Download ZIP*).
2. Open `fishBiogeo.Rproj` in RStudio (R 4.5.2).
3. Install the package versions used for the paper (once):

```r
renv::restore()
```

4. Run the whole analysis (about 5 minutes):

```r
source("scripts/000_Run_All.R")
```

Tables are written to `output/`, figures to `figures/`.

## Repository structure

```
FishBiogeo/
├── fishBiogeo.Rproj     RStudio project
├── renv.lock            R and package versions (with .Rprofile and renv/)
├── dataPrepared/        Input data
├── scripts/             R scripts (see below)
├── output/              Tables (CSV), intermediate objects, logs
└── figures/             Figures (PDF and PNG)
```

## Scripts

| Script | Content | Output |
|---|---|---|
| `000_Run_All.R` | Runs scripts 01 to 12 in order | All outputs |
| `000_Library.R` | Loads the packages, checks their versions | — |
| `000_Function.R` | Shared parameters and functions | — |
| `01_Data.R` | Merges occurrences, traits, taxonomy and uses | `dataPrepared/species_realm.rds` |
| `02_Data_Tables.R` | Basins and species per realm, data filtering | Tables S1, S7 |
| `03_Richness_Uniqueness.R` | Morphological richness and uniqueness, null models | Table S2 |
| `04_Map_Richness.R` | Map of richness and uniqueness | Fig. 1 |
| `05_Overlap.R` | Overlap between realms (Pshared), null model | Fig. 3, Table S5 |
| `06_Contours.R` | 95% density contours per realm and use | Input of 09 |
| `07_PC_Scores.R` | Mean PC scores, null model, *t*-test | Tables S3, S4 |
| `08_Core_TPD.R` | Common core in 4D, null model | Table S6 |
| `09_Core.R` | Common core and PC score distributions | Fig. 4, fig. S3 |
| `10_Families_Realm.R` | Main used families per realm | Fig. 2 |
| `11_PCA_Circle.R` | Correlation circles of the trait PCA | fig. S2 |
| `12_Family_Table.R` | Main families per realm and use | fig. S1, family table |

Script 01 must be run first; script 04 needs 03, and script 09 needs 06, 07 and 08. Output files are named after the figures and tables of the paper (e.g. `figures/Fig4.pdf`, `output/TableS5_overlap.csv`).

## Reproducibility

- **Same results on every run.** All null models use 999 randomisations and a fixed seed (`SEED = 123` in `000_Function.R`). Results do not depend on the number of CPU cores (script 05 runs in parallel).
- **P values.** P = (1 + number of null values below the observed value) / 1000. Lower than random if P < 0.025, higher than random if P > 0.975.
- **Package versions.** `000_Library.R` warns when the R or package versions differ from `renv.lock`.
- **Cached null model.** The null model of script 08 is stored in `output/null_core_tpd_B999.rds` and recomputed automatically (about 1 minute) if its data, parameters or code change.
- **Logs.** The console output of each script, including its `sessionInfo()`, is saved in `output/logs/`.

## Notes

- All paths are relative to the repository root: open the `.Rproj` file, or use `setwd()`.
- Internet is only needed to install the packages.
- `pca_trait.rds` (trait PCA of the 8,970 FishMORPH species) and `tpd_trait.rds` (species TPDs) are provided ready to use.
- On macOS and Linux, `sf` needs the GDAL, GEOS and PROJ system libraries ([installation](https://r-spatial.github.io/sf/#installing)).

## Contact

Pierre Bouchet, Centre de Recherche sur la Biodiversité et l'Environnement (CRBE), Université de Toulouse, France
pierre.bouchet@utoulouse.fr · https://pierrolaloune.github.io/
