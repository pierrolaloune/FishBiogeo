# --- 000_Run_All --------------------------------------------------------------

pipeline <- c(
  "scripts/01_Data.R",
  "scripts/02_Data_Tables.R",
  "scripts/03_Richness_Uniqueness.R",
  "scripts/04_Map_Richness.R",
  "scripts/05_Families_Realm.R",
  "scripts/06_Overlap.R",
  "scripts/07_PC_Scores.R",
  "scripts/08_Contours.R",
  "scripts/09_Core_TPD.R",
  "scripts/10_Core.R",
  "scripts/11_Families_Use.R",
  "scripts/12_PCA_Circle.R"
)

rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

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
