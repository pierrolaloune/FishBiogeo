# --- 000_Run_All --------------------------------------------------------------

# Runs the whole pipeline in order, each script in a fresh environment.
# scripts/annex/ is not part of the pipeline.

pipeline <- c(
  "scripts/01_Data.R",                  # Data set (one row per species x realm)
  "scripts/02_Data_Tables.R",           # Basins, species, used species; data exclusion
  "scripts/03_Richness_Uniqueness.R",   # MRic, MUn and their null models
  "scripts/04_Map_Richness.R",          # Fig. 1
  "scripts/05_Overlap.R",               # Fig. 2
  "scripts/06_Contours.R",              # Density contours, read by 09
  "scripts/07_PC_Scores.R",             # Mean PC scores, null model and t-test, read by 09
  "scripts/08_Core_TPD.R",              # 4D common core [long null model, cached], read by 09
  "scripts/09_Core.R",                  # Fig. 3 and fig. S1
  "scripts/10_Families_Realm.R",        # Fig. 4
  "scripts/11_PCA_Circle.R",            # Fig. S2
  "scripts/12_Family_Table.R",          # Fig. S3 and family tables
  "scripts/13_Body_Size.R"              # Body size of used species vs regional fauna
)

for (script in pipeline) {
  message("Running ", script)
  source(script, local = new.env())
}
