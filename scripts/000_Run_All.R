# --- 000_Run_All --------------------------------------------------------------

# --- Scripts ------------------------------------------------------------------

pipeline <- c(
  "scripts/00a_Data.R",
  "scripts/00b_PCA_Realm.R",
  "scripts/01a_Unique_FRic.R",     # Fig. 1
  "scripts/01b_Map_FRic.R",        # Fig. 1a-b
  "scripts/02_FD_Metrics.R",       # Table 1
  "scripts/03a_Contours.R",        # Fig. 2
  "scripts/S02_PCA_Circle.R",      # Fig. S2 (PCA correlation circles)
  "scripts/S03_PC_Scores.R",       # Fig. S3 (mean PC null model, read by 03b)
  "scripts/S04_Core_TPD.R",        # 4D core null model, read by 03b [LONG]
  "scripts/03b_Core.R",            # Fig. 2
  "scripts/S01_Core_PC34.R",       # Fig. S1
  "scripts/04_Overlap.R",          # Fig. 3
  "scripts/05_Families_Realm.R"    # Fig. 4
)

# --- Run ----------------------------------------------------------------------

for (script in pipeline) {
  message("Running ", script)
  source(script, local = new.env())
}
