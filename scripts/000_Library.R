# --- 000_Library --------------------------------------------------------------

# Installs the missing packages from CRAN, then loads them. The exact versions
# used for the analyses are recorded in renv.lock (see README).

# --- Packages -----------------------------------------------------------------

required_packages <- c(
  "tidyverse",          # data handling and figures
  "patchwork",          # figure layout
  "ggridges",           # PC score distributions (Fig. 3B)
  "ggrepel",            # labels of the correlation circles (fig. S2)
  "funspace",           # density contours (Fig. 3A)
  "Matrix",             # sparse matrices (overlap null model)
  "future",             # parallel null models
  "furrr",
  "sf",                 # maps and morphospace polygons
  "rnaturalearth",      # land and coastlines (Fig. 1, Fig. 4)
  "rnaturalearthdata",
  "rphylopic",          # family silhouettes (Fig. 4)
  "grImport2",
  "officer",            # Word tables
  "flextable"
)

# --- Installation -------------------------------------------------------------

# Not installed, or installed but not loadable (e.g. a dependency is missing)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  message("Installing: ", paste(missing_packages, collapse = ", "))
  tryCatch(
    install.packages(
      missing_packages,
      repos        = "https://cloud.r-project.org",
      type         = if (.Platform$OS.type == "windows") "binary" else getOption("pkgType"),
      dependencies = TRUE
    ),
    error = function(e) message("Installation failed: ", conditionMessage(e))
  )
}

# --- Loading ------------------------------------------------------------------

load_errors <- list()

for (pkg in required_packages) {
  tryCatch(
    suppressPackageStartupMessages(library(pkg, character.only = TRUE)),
    error = function(e) load_errors[[pkg]] <<- conditionMessage(e)
  )
}

if (length(load_errors) > 0L) {
  warning(
    "Packages not loaded (scripts using them will fail):\n",
    paste0("  - ", names(load_errors), ": ", unlist(load_errors), collapse = "\n"),
    call. = FALSE, immediate. = TRUE
  )
}

# --- Options ------------------------------------------------------------------

sf_use_s2(FALSE)
