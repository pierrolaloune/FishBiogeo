# --- 000_Run_All --------------------------------------------------------------

# Each script runs in a new R session (Rscript), so no object, package or option
# is shared between scripts. The console output of each script is written to
# output/logs/ (including its sessionInfo()). The run stops at the first script
# that fails.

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

rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

# Options are not inherited by the new sessions: pass them as environment variables
Sys.setenv(
  FISHBIOGEO_STRICT         = isTRUE(getOption("fishbiogeo.strict", FALSE)),
  FISHBIOGEO_ALLOW_DOWNLOAD = isTRUE(getOption("fishbiogeo.allow_download", FALSE))
)
dir.create("output/logs", recursive = TRUE, showWarnings = FALSE)

for (script in pipeline) {
  log_file <- file.path("output/logs", sub("\\.R$", ".log", basename(script)))
  message(format(Sys.time(), "%H:%M:%S"), "  Running ", script)
  status <- system2(rscript, script, stdout = log_file, stderr = log_file)
  if (!identical(status, 0L)) stop(script, " failed (exit status ", status, "). See ", log_file, call. = FALSE)
}
