# --- 000_Run_All --------------------------------------------------------------

# --- Scripts ------------------------------------------------------------------

pipeline <- c(
  "scripts/00a_LoadData.R",
  "scripts/00b_PCA_by_Realm.R",
  "scripts/01_Functional_Metrics_Realm_Use.R",
  "scripts/02a_PCA_Distribution.R",
  "scripts/02b_Funspace_Realm_Use.R",
  "scripts/02c_PCA_Trait_Loadings.R",
  "scripts/02d_Fig_Morphospace_Core_Realm.R",
  "scripts/03a_Unique_FRic_Realm_Use.R",
  "scripts/03b_Map_FRic_Realm_Use.R",
  "scripts/03d_Unique_Species_Phylo_Realm.R",
  "scripts/03e_Top10_Families_Realm_Map.R",
  "scripts/04a_Overlap_Realm.R",
  "scripts/04b_Radar_Overlap_Realm.R",
  "scripts/S01_Funspace_Realm_Use.R",
  "scripts/S02_FRic_vs_Species_Richness.R",
  "scripts/S03_Table_Species_Use_Realm.R",
  "scripts/S04_Table_Families_Realm.R"
)

# --- Run ----------------------------------------------------------------------

for (script in pipeline) {
  message("Running ", script)
  source(script, local = new.env())
}
