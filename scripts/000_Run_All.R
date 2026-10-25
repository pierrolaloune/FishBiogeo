# --- 000_Run_All --------------------------------------------------------------

# --- Scripts ------------------------------------------------------------------

pipeline <- c(
  "scripts/00a_Data.R",
  "scripts/00b_PCA_Realm.R",
  "scripts/01a_Unique_FRic.R",     # Fig. 1
  "scripts/01b_Map_FRic.R",        # Fig. 1a-b
  "scripts/02_FD_Metrics.R",       # Table 1
  "scripts/03a_Contours.R",        # Fig. 2
  "scripts/03b_Core.R",            # Fig. 2
  "scripts/04_Overlap.R",          # Fig. 3
  "scripts/05_Families_Realm.R",   # Fig. 4
  "scripts/S01_PC_Scores.R"        # Fig. S1
)

# --- Run ----------------------------------------------------------------------

for (script in pipeline) {
  message("Running ", script)
  source(script, local = new.env())
}
