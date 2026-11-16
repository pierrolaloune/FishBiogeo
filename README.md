# FishBiogeo

Data and R code for the manuscript:

> Bouchet P., Brosse S. & Toussaint A. Beyond a common core, humans exploit regionally irreplaceable morphologies of freshwater fishes. Submitted to *Science*.

## Overview

The analysis compares the morphology of the freshwater fish species used by humans across the six biogeographic realms (Afrotropic, Australasia, Indo-Malay, Nearctic, Neotropic, Palearctic). Four uses are considered: fisheries, the aquarium trade, aquaculture and game fishing.

The species pool contains 8,921 native and extant species recorded in 3,034 drainage basins (9,531 species × realm records). Of these, 2,322 species have at least one recorded use, including 31 species used only as bait; 2,291 species are used for at least one of the four uses analysed.

Each species is described by 11 morphological traits. The traits are summarised by the first four axes of a principal component analysis (PCA, 74.0 % of the variance), and the morphological space is described by trait probability densities (TPD) on a grid of 30 cells per axis (810,000 cells). For each realm and use, the scripts compute:

- the morphological richness (MRic) of the used species, as a percentage of the global morphospace of the use;
- the morphological uniqueness (MUn), the part of the realm's morphospace occupied by no other realm;
- the pairwise overlap between realms (P<sub>shared</sub>);
- the common core, the part of the morphospace shared by the six realms;
- the mean position of the used species on each PCA axis.

Each metric is compared with a null model (999 randomisations).

## Repository structure

```
FishBiogeo/
├── fishBiogeo.Rproj      RStudio project; sets the working directory to the repository root
├── renv.lock             R and package versions used for the analyses
├── dataPrepared/         Input data (see Data)
├── scripts/
│   ├── 000_Library.R     Installs missing packages and loads them
│   ├── 000_Function.R    Shared parameters (realms, uses, seed, colours) and functions
│   ├── 000_Run_All.R     Runs scripts 01 to 13 in order
│   ├── 01_ ... 13_       Analysis scripts, in the order of the manuscript (see Scripts and outputs)
│   └── annex/            Analyses not used in the manuscript, kept for reference
├── output/               Tables and R objects written by the scripts
└── figures/              Fig1 to Fig4 and FigS1 to FigS3 (PDF and PNG); Extra/ holds figures not in the manuscript
```

## Data

All input files are in `dataPrepared/`.

| File | Content | Source |
|---|---|---|
| `GloBasinFish.csv` | Occurrences of freshwater fish species in drainage basins, with native/non-native and extinction status, country and realm (column `Ecoregion`). Semicolon-separated. | Tedesco et al. (2017), *Sci. Data* 4, 170141; data: [doi:10.6084/m9.figshare.c.3739145](https://doi.org/10.6084/m9.figshare.c.3739145) |
| `TraitFishImputed.txt` | 11 morphological traits per species (missing values imputed) and IUCN status | FISHMORPH (Brosse et al. 2021, *Glob. Ecol. Biogeogr.* 30, 2330–2336) and FishBase; imputation in Bouchet et al. (2026, *Nat. Commun.* 17, 10697) |
| `pca_trait.rds` | PCA of the 11 traits (8,970 species): scores, loadings, and the species × use table (`uses`) | Bouchet et al. (2026); code: [FishUsage](https://github.com/pierrolaloune/FishUsage) |
| `tpd_trait.rds` | Trait probability density of each species in the four-axis PCA space | Bouchet et al. (2026); code: [FishUsage](https://github.com/pierrolaloune/FishUsage) |
| `FishMORPH_Traits.rds` | Order and family of each species | FISHMORPH (Brosse et al. 2021) |
| `FishMORPH_Phylogeny.rds` | Phylogenetic tree (`ape::phylo`, 10,705 tips) used for trait imputation in Bouchet et al. (2026). Not read by the scripts of this repository. | Rabosky et al. (2018), *Nature* 559, 392–395; data: [doi:10.5061/dryad.fc71cp4](https://doi.org/10.5061/dryad.fc71cp4) |
| `realms_dissolved.rds` | Realm polygons (unions of drainage basins) used for the maps of Fig. 1 and Fig. 4 | Derived from Tedesco et al. (2017) |
| `phylopic_manifest.csv`, `phylopic_silhouettes.rds` | Family silhouettes used in Fig. 4, with their PhyloPic identifiers | [PhyloPic](https://www.phylopic.org); credits and licences in `output/phylopic_credits.csv` |

Human uses were retrieved from FishBase (Froese & Pauly, [www.fishbase.org](https://www.fishbase.org)) as described in Bouchet et al. (2026).

Script 01 merges these files into `dataPrepared/species_realm.rds` (one row per native, extant species × realm), which all the other scripts read. This file is not distributed.

## Requirements

R and the packages listed in `scripts/000_Library.R`. The exact versions used for the analyses (R 4.5.2) are recorded in `renv.lock`. To install them:

```r
install.packages("renv")
renv::restore()
```

Without `renv`, missing packages are installed from CRAN (current versions) the first time a script is run. Both steps need an internet connection; the analyses themselves run offline. On macOS and Linux, `sf` requires the GDAL, GEOS and PROJ system libraries (see [r-spatial.github.io/sf](https://r-spatial.github.io/sf/#installing)).

## Reproducing the analysis

1. Download the repository (`git clone https://github.com/pierrolaloune/FishBiogeo.git`, or *Code > Download ZIP* on GitHub).
2. Open `fishBiogeo.Rproj` in RStudio, or set the working directory to the repository root with `setwd()`. All paths are relative to this folder.
3. Start a new R session and run:

```r
source("scripts/000_Run_All.R")
```

Each script can also be run on its own, provided that the scripts it depends on (column *Requires* below) have been run once.

### Null models

All null models use 999 randomisations and a single seed (`SEED = 123`, set in `000_Function.R`), from which the seed of each randomisation is derived; repeated runs give identical results. The standardised effect size is SES = (observed − mean of the null distribution) / standard deviation of the null distribution. The P value is the position of the observed value in the null distribution, P = (1 + n<sub>null < obs</sub> + n<sub>null = obs</sub> / 2) / (999 + 1). Values of P below 0.025 or above 0.975 indicate an observed value lower or higher than expected by chance. No correction for multiple tests is applied.

The null model of the common core (script 08) is long: it is run once, saved in `output/null_core_tpd_B999.rds` and read back on later runs; delete this file to recompute it. The overlap null model (script 05) runs in parallel on all cores but two; its results do not depend on the number of cores. The full pipeline takes about 15 minutes on a 12-core computer, most of it in script 06.

## Scripts and outputs

Figure numbers refer to the submitted manuscript (Fig.) and its supplementary materials (fig. S). Files whose name starts with `Table_` are the supplementary tables.

| Script | Analysis | Manuscript | Main outputs | Requires |
|---|---|---|---|---|
| `01_Data.R` | Merges occurrences, traits, taxonomy and uses; keeps native, extant species with complete traits | Data | `dataPrepared/species_realm.rds` | – |
| `02_Data_Tables.R` | Basins, species and used species per realm; species excluded at each filtering step | Supplementary tables (data) | `output/Table_realm_summary.csv`, `output/Table_data_*.csv` | – |
| `03_Richness_Uniqueness.R` | MRic and MUn per realm and use; null models drawing in the global pool of the use, in the regional fauna, and against the other realms' fauna | Fig. 1; supplementary table (Uni, Glob) | `output/richness_uniqueness.rds`, `output/Table_richness_uniqueness.csv` | 01 |
| `04_Map_Richness.R` | Map of MRic and MUn, SES | Fig. 1 | `figures/Fig1` | 03 |
| `05_Overlap.R` | Pairwise overlap between realms, null model | Fig. 2; supplementary table (overlap) | `figures/Fig2`, `output/Table_overlap.csv` | 01 |
| `06_Contours.R` | 95 % density contours per realm and use (PC1–PC2, PC3–PC4) | Input of Fig. 3 and fig. S1 | `output/contours.rds` | 01 |
| `07_PC_Scores.R` | Mean PC scores of used species against the regional fauna; one-sample *t*-test of the realm means against 0 | Fig. 3B, fig. S1B; supplementary tables (mean PC scores, *t*-test) | `output/Table_pc_mean_null.csv`, `output/Table_pc_realm_shift_ttest.csv` | 01 |
| `08_Core_TPD.R` | Common core in the four-dimensional TPD space at the 90, 95 and 99 % thresholds, null model | Fig. 3A (values); supplementary table (thresholds) | `output/core_tpd.rds`, `output/Table_core_thresholds.csv` | 01 |
| `09_Core.R` | Common core and PC score distributions, on PC1–PC2 and PC3–PC4 | Fig. 3, fig. S1 | `figures/Fig3`, `figures/FigS1`, `output/core_*.csv` | 06, 07, 08 |
| `10_Families_Realm.R` | Main families of used species per realm (≥ 10 used species and > 3 % of the realm's used species); endemic families | Fig. 4 | `figures/Fig4`, `output/families_top_by_realm.csv` | 01 |
| `11_PCA_Circle.R` | Correlation circles of the trait PCA | fig. S2 | `figures/FigS2` | – |
| `12_Family_Table.R` | Families with the most used species per realm and use | fig. S3 | `figures/FigS3`, `output/Table_families_by_realm_usage.csv` | 01 |
| `13_Body_Size.R` | Body length and mass of used species against their regional fauna (SD units) | – | `output/body_size_z*.csv` | 01 |
| `annex/Functional_metrics.R` | FRic, FEve, FDiv and FRed per realm and use, null models (not used in the manuscript) | – | `output/annex_functional_metrics.csv` | 01 |

Following expert advice, Gobiidae are not counted among the main used families of the Palearctic (scripts 10 and 12).

## Contact

Pierre Bouchet, Centre de Recherche sur la Biodiversité et l'Environnement (CRBE), Université de Toulouse, France
pierre.bouchet@utoulouse.fr · https://pierrolaloune.github.io/
