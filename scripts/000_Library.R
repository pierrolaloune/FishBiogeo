# --- 000_Library --------------------------------------------------------------

# --- Packages -----------------------------------------------------------------

required_packages <- c(
  "tidyverse",
  "patchwork",
  "ggridges",
  "ggrepel",
  "funspace",
  "Matrix",
  "future",
  "furrr",
  "sf",
  "rnaturalearth",
  "rnaturalearthdata",
  "rphylopic",
  "grImport2",
  "officer",
  "flextable"
)

# --- Reference environment ----------------------------------------------------

# The reference R and package versions are those of renv.lock. The project library is
# activated by .Rprofile (renv); install it once with renv::restore().
# A version difference only gives a warning, unless options(fishbiogeo.strict = TRUE)
# (or the environment variable FISHBIOGEO_STRICT=TRUE, used by 000_Run_All.R),
# in which case it stops the script.

env_problem <- function(...) {
  msg <- paste0(...)
  strict <- getOption("fishbiogeo.strict", as.logical(Sys.getenv("FISHBIOGEO_STRICT", "FALSE")))
  if (isTRUE(strict)) stop(msg, call. = FALSE)
  warning(msg, call. = FALSE, immediate. = TRUE)
}

lock <- if (file.exists("renv.lock") && requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::read_json("renv.lock")
}

if (is.null(lock)) {
  env_problem("renv.lock could not be read: R and package versions are not checked.")
} else {
  if (!identical(as.character(getRversion()), lock$R$Version)) {
    env_problem("R ", getRversion(), " is used, but renv.lock was built with R ", lock$R$Version,
                ". Results may differ.")
  }
  if (!nzchar(Sys.getenv("RENV_PROJECT"))) {
    env_problem("The renv project library is not active (see README): packages come from ",
                .libPaths()[1], ".")
  }
}

# --- Missing packages ---------------------------------------------------------

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop("Missing packages: ", paste(missing_packages, collapse = ", "),
       ".\nInstall the versions of renv.lock with renv::restore() (see README).", call. = FALSE)
}

# --- Package versions ---------------------------------------------------------

if (!is.null(lock)) {
  deps <- tools::package_dependencies(required_packages, db = installed.packages(), recursive = TRUE)
  pkgs_check <- intersect(names(lock$Packages), unique(c(required_packages, unlist(deps))))
  version_diff <- Filter(Negate(is.null), lapply(pkgs_check, function(p) {
    locked    <- lock$Packages[[p]]$Version
    installed <- tryCatch(packageVersion(p), error = function(e) NULL)
    if (is.null(installed) || installed != package_version(locked)) {
      paste0(p, " ", if (is.null(installed)) "absent" else as.character(installed), " (lock: ", locked, ")")
    }
  }))
  if (length(version_diff) > 0L) {
    env_problem(length(version_diff), " package(s) differ from renv.lock: ",
                paste(unlist(version_diff), collapse = ", "))
  }
  rm(deps, pkgs_check, version_diff)
}

# --- Loading ------------------------------------------------------------------

for (pkg in required_packages) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

rm(pkg, lock, missing_packages, env_problem)

# --- Options ------------------------------------------------------------------

# Planar (GEOS) geometry for all sf operations, as used to build the published maps
sf_use_s2(FALSE)
