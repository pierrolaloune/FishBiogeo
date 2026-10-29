# --- 000_Run_All --------------------------------------------------------------

# --- Scripts ------------------------------------------------------------------

pipeline <- c(
  "scripts/01_Data.R",
  "scripts/02_PCA_Realm.R",
  "scripts/03_Unique_FRic.R",      # Fig. 1
  "scripts/04_Map_FRic.R",         # Fig. 1a-b
  "scripts/05_FD_Metrics.R",       # Table 1
  "scripts/06_Contours.R",         # Fig. 2
  "scripts/07_PC_Scores.R",        # Mean PC null model, read by 09
  "scripts/08_Core_TPD.R",         # 4D core null model, read by 09 [LONG]
  "scripts/09_Core.R",             # Fig. 2
  "scripts/10_Core_PC34.R",        # Fig. 2 on PC3-PC4
  "scripts/11_Overlap.R",          # Fig. 3
  "scripts/12_Families_Realm.R",   # Fig. 4
  "scripts/13_PCA_Circle.R",       # PCA correlation circles
  "scripts/14_Body_Size.R",        # Body size of used species vs regional pool
  "scripts/15_Species_Table.R",    # Species per use x realm
  "scripts/16_Family_Table.R"      # Families per realm x use
)

# --- Run ----------------------------------------------------------------------

for (script in pipeline) {
  message("Running ", script)
  source(script, local = new.env())
}
