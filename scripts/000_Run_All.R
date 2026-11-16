# --- 000_Run_All --------------------------------------------------------------

pipeline <- c(
  "scripts/01_Data.R",
  "scripts/02_Data_Tables.R",
  "scripts/03_Richness_Uniqueness.R",
  "scripts/04_Map_Richness.R",
  "scripts/05_Overlap.R",
  "scripts/06_Contours.R",
  "scripts/07_PC_Scores.R",
  "scripts/08_Core_TPD.R",
  "scripts/09_Core.R",
  "scripts/10_Families_Realm.R",
  "scripts/11_PCA_Circle.R",
  "scripts/12_Family_Table.R"
)

for (script in pipeline) {
  message("Running ", script)
  source(script, local = new.env())
}
