# Biogeography and human demand shape exploitation of freshwater fish

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24680047.svg)](https://doi.org/10.5281/zenodo.24680047)

This repository is archived in Zenodo: [https://doi.org/10.5281/zenodo.24680047](https://doi.org/10.5281/zenodo.24680047)

**Authors:** Pierre Bouchet, Sébastien Brosse, Aurèle Toussaint
**Journal:** *Science* (in press)
**Contact:** Pierre Bouchet, pierre.bouchet@utoulouse.fr, Centre de Recherche sur la Biodiversité et l'Environnement (CRBE), Université de Toulouse, France

This repository holds the data and R code needed to reproduce every figure and supplementary table of the paper. The study compares the morphology of freshwater fishes used by humans (fisheries, aquaculture, aquarium trade, game fishing) across the six biogeographic realms of the world. It covers 8,921 native species, of which 2,291 are used by humans.

---

## 1. Pipeline structure

```
FishBiogeo/
├── dataPrepared/   Input data (see section 2)
├── scripts/        R scripts, numbered in the order they run
├── output/         Supplementary tables (CSV) and intermediate files
├── figures/        Figures of the paper (PDF and PNG)
├── renv.lock       R and package versions used for the paper
└── fishBiogeo.Rproj
```

### Scripts

| Script | What it does | Produces |
|---|---|---|
| `000_Run_All.R` | Runs the whole pipeline, from 01 to 12 | Everything below |
| `000_Library.R` | Loads the R packages | |
| `000_Function.R` | Shared settings (realms, uses, colours, seed) and functions | |
| `01_Data.R` | Merges occurrences, traits, taxonomy and human uses into one species table | `dataPrepared/species_realm.rds` |
| `02_Data_Tables.R` | Counts basins and species per realm and use, and the species excluded | Table S1 |
| `03_Richness_Uniqueness.R` | Morphological richness and uniqueness of used species, against null models | Table S2 |
| `04_Map_Richness.R` | World map of morphological richness and uniqueness | Fig. 1 |
| `05_Families_Realm.R` | Main families of used species in each realm | Fig. 2 |
| `06_Overlap.R` | Morphological overlap between pairs of realms, against null models | Fig. 3, Table S5 |
| `07_PC_Scores.R` | Mean morphology of used species compared with the regional fauna | Tables S3, S4 |
| `08_Contours.R` | Morphospace contours of each realm and use | Input of script 10 |
| `09_Core_TPD.R` | Morphologies shared by all realms (common core), against null models | Table S6 |
| `10_Core.R` | Common core and distributions of morphological scores | Fig. 4, fig. S3 |
| `11_Families_Use.R` | Main families for each use and realm | fig. S1 |
| `12_PCA_Circle.R` | Contribution of each trait to the morphospace axes | fig. S2 |

Every script starts from the species table built by `01_Data.R`. Three scripts also depend on others: `04` uses the results of `03`, and `10` uses those of `07`, `08` and `09`.

### Outputs

- `figures/`: `Fig1` to `Fig4` and `FigS1` to `FigS3`, each as PDF and PNG.
- `output/`: one CSV per supplementary table (`table_S1a.csv` to `table_S6.csv`), the credits of the fish silhouettes (`phylopic_credits.csv`), and the intermediate files passed between scripts (`.rds`).
- `output/logs/`: what each script printed while it ran.

---

## 2. Data description

All input files are in `dataPrepared/`.

| File | Content | Source |
|---|---|---|
| `GloBasinFish.csv` | Occurrences of freshwater fish species in the drainage basins of the world (110,530 records), with native or non-native status, extinction status and biogeographic realm | Tedesco et al. (2017), *Scientific Data* |
| `TraitFishImputed.txt` | Eleven morphological traits for 8,970 species, linked to locomotion and feeding, with missing values imputed | FishMORPH, Brosse et al. (2021), *Global Ecology and Biogeography*; body length and mass from FishBase |
| `FishMORPH_Traits.rds` | Taxonomy (order, family) of the FishMORPH species | FishMORPH |
| `pca_trait.rds` | Principal component analysis of the eleven traits (the morphospace, 4 axes), and the human uses of each species | This study; uses from FishBase |
| `tpd_trait.rds` | Trait probability density of each species in the 4-axis morphospace | This study (R package `TPD`) |
| `realms_dissolved.rds` | Outlines of the six biogeographic realms, used for the maps | Drainage basins of Tedesco et al. (2017) |
| `phylopic_manifest.csv` | Fish silhouette chosen for each family, with its author and licence | PhyloPic (phylopic.org) |
| `phylopic_silhouettes.rds` | The silhouettes themselves, stored so that no internet connection is needed | PhyloPic |

`species_realm.rds` is not distributed: `01_Data.R` creates it. It lists every native, extant species with its realm, traits, family and uses.

The six realms are the Afrotropic, Australasia, Indo-Malay, the Nearctic, the Neotropic and the Palearctic. A species is counted as used if FishBase records it for at least one of the four uses studied.

Please cite the original sources when reusing these data.

---

## 3. Running guide

**You need** R 4.5.2 and, ideally, RStudio. On macOS and Linux, the `sf` package also needs the GDAL, GEOS and PROJ libraries ([how to install them](https://r-spatial.github.io/sf/#installing)).

1. **Download the repository**: click *Code > Download ZIP* on GitHub and unzip it, or run `git clone https://github.com/pierrolaloune/FishBiogeo.git`.
2. **Open the project**: double-click `fishBiogeo.Rproj`. All paths are relative to this folder.
3. **Install the packages** (only the first time, a few minutes). This installs the exact package versions used for the paper:
   ```r
   renv::restore()
   ```
4. **Run the analysis** (about 7 minutes):
   ```r
   source("scripts/000_Run_All.R")
   ```
5. **Look at the results** in `figures/` and `output/`.

To rerun a single figure or table, run `01_Data.R` once, then the script you need (see the table in section 1).

**Same results every time.** Each null model uses 999 randomisations with a fixed seed, so every run gives the same numbers, whatever the computer.

---

## 4. Licence

[![CC BY-NC 4.0](https://licensebuttons.net/l/by-nc/4.0/88x31.png)](https://creativecommons.org/licenses/by-nc/4.0/)

Unless otherwise stated, the content of this repository, by Pierre Bouchet, Sébastien Brosse and Aurèle Toussaint, is licensed under a [Creative Commons Attribution-NonCommercial 4.0 International licence (CC BY-NC 4.0)](https://creativecommons.org/licenses/by-nc/4.0/).

This licence does not apply to third-party data and images, which remain under their original terms (see section 2 and `output/phylopic_credits.csv`).
