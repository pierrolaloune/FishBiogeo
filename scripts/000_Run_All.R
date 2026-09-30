# --- 000_Run_All --------------------------------------------------------------

# --- Scripts ------------------------------------------------------------------

pipeline <- c(
  "scripts/00a_Data.R",
  "scripts/00b_PCA_Realm.R",
  "scripts/01_FD_Metrics.R",
  "scripts/02a_PC_Scores.R",
  "scripts/02b_Contours.R",
  "scripts/02c_Loadings.R",
  "scripts/02d_Core.R",
  "scripts/03a_Unique_FRic.R",
  "scripts/03b_Map_FRic.R",
  "scripts/03c_Families_Use.R",
  "scripts/03d_Families_Realm.R",
  "scripts/04a_Overlap.R",
  "scripts/04b_Radar.R",
  "scripts/S02_FRic_Richness.R",
  "scripts/S03_Species_Table.R",
  "scripts/S04_Family_Table.R",
  "scripts/S05_Core_PC34.R"
)

# --- Run ----------------------------------------------------------------------

for (script in pipeline) {
  message("Running ", script)
  source(script, local = new.env())
}
