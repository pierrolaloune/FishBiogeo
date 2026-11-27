# FishBiogeo

R code for:

> Bouchet P., Brosse S. & Toussaint A. Biogeography and human demand shape exploitation of freshwater fish. *Science* (in press).

The analyses cover 8,921 native freshwater fish species in six biogeographic realms and four human uses (fisheries, aquaculture, aquarium trade, game fishing).

## Run

1. Open `fishBiogeo.Rproj` in RStudio (R 4.5.2).
2. Install the package versions used for the paper (once): `renv::restore()`
3. Run everything (about 5 minutes): `source("scripts/000_Run_All.R")`

Tables go to `output/`, figures to `figures/`, logs to `output/logs/`.

## Scripts

| Script | Output |
|---|---|
| `000_Run_All.R` | Runs scripts 01 to 12 |
| `000_Library.R` | Packages |
| `000_Function.R` | Shared parameters and functions |
| `01_Data.R` | `dataPrepared/species_realm.rds` |
| `02_Data_Tables.R` | Table S1 |
| `03_Richness_Uniqueness.R` | Table S2 |
| `04_Map_Richness.R` | Fig. 1 |
| `05_Families_Realm.R` | Fig. 2 |
| `06_Overlap.R` | Fig. 3, Table S5 |
| `07_PC_Scores.R` | Tables S3, S4 |
| `08_Contours.R` | Contours used by 10 |
| `09_Core_TPD.R` | Table S6 |
| `10_Core.R` | Fig. 4, fig. S3 |
| `11_Families_Use.R` | fig. S1 |
| `12_PCA_Circle.R` | fig. S2 |

Run 01 first. 04 needs 03; 10 needs 07, 08 and 09.

Files are named after the paper: `figures/Fig1.pdf`, `figures/FigS1.pdf`, `output/table_S2.csv`, etc.

## Reproducibility

- Null models: 999 randomisations, fixed seed (`SEED = 123` in `000_Function.R`). Results do not depend on the number of CPU cores.
- P = (1 + number of null values below the observed value + half the ties) / 1000. Lower than random if P < 0.025, higher than random if P > 0.975.
- The null model of `09_Core_TPD.R` is cached in `output/null_core_tpd_B999.rds` and recomputed automatically if its inputs change.

## Data

`dataPrepared/` holds the input data. `pca_trait.rds` (trait PCA) and `tpd_trait.rds` (species TPDs) are provided ready to use. On macOS and Linux, `sf` needs GDAL, GEOS and PROJ ([installation](https://r-spatial.github.io/sf/#installing)).

## Contact

Pierre Bouchet, CRBE, Université de Toulouse, France · pierre.bouchet@utoulouse.fr
