# --- Functional_metrics (annex) -----------------------------------------------

# Not part of the pipeline (not used in the manuscript); kept for reference.
# Functional richness (FRic), evenness (FEve), divergence (FDiv) and redundancy
# (FRed) of the species of each realm x use, from their TPD (Carmona et al. 2019),
# with null models drawing the species among all native species of the realm.
# Run after scripts 01 to 13 (needs dataPrepared/species_realm.rds).
#
# The FRed null model is long; its results are saved in output/null_FRed_B999.rds
# and read back on later runs. The distributed file was produced by an earlier
# version of the null model: its column Pval is a two-sided P value (with the
# one-sided Plower and Pupper). Delete it to recompute FRed with the P value used
# in the rest of the pipeline.

# --- Packages + functions -----------------------------------------------------

source("scripts/000_Library.R")
source("scripts/000_Function.R")

# --- Data ---------------------------------------------------------------------

species_realm <- read_species_realm()
tpd_trait     <- readRDS("dataPrepared/tpd_trait.rds")

## --- (a) Parameters ----------------------------------------------------------

USAGES_ALL <- c(USAGES, "All uses")   # "All uses" includes the species used only as bait
FRED_FILE  <- sprintf("output/null_FRed_B%d.rds", N_REPS)

# --- Functions ----------------------------------------------------------------

# Community TPD (TPDc) of each row of sampUnit (rows = communities, columns =
# species, values = abundances), sparse version of TPD::TPDc
TPDc_large <- function(TPDs, sampUnit) {
  out <- list(data = TPDs$data, TPDc = list(TPDc = list(), species = list(), abundances = list(),
                                            speciesPerCell = list()))
  out$data$sampUnit <- sampUnit

  for (unit in rownames(sampUnit)) {
    ab <- sampUnit[unit, sampUnit[unit, ] > 0]
    ab <- ab / sum(ab)

    prob  <- numeric(nrow(TPDs$data$evaluation_grid))
    cells <- integer()
    for (sp in names(ab)) {
      m <- TPDs$TPDs[[sp]]
      prob[m[, "notZeroIndex"]] <- prob[m[, "notZeroIndex"]] + m[, "notZeroProb"] * ab[[sp]]
      cells <- c(cells, m[, "notZeroIndex"])
    }

    nz <- which(prob > 0)
    out$TPDc$TPDc[[unit]]           <- cbind(notZeroIndex = nz, notZeroProb = prob[nz])
    out$TPDc$species[[unit]]        <- names(ab)
    out$TPDc$abundances[[unit]]     <- ab
    out$TPDc$speciesPerCell[[unit]] <- table(cells)
  }

  class(out) <- "TPDcomm"
  out
}

# FRic, FEve, FDiv of each community of a TPDc
fd_metrics <- function(tpdc) {
  grid <- as.matrix(tpdc$data$evaluation_grid)

  purrr::imap_dfr(tpdc$TPDc$TPDc, function(m, unit) {
    p  <- m[, "notZeroProb"]
    fv <- grid[m[, "notZeroIndex"], , drop = FALSE]
    rg <- apply(fv, 2, range)
    fv <- sweep(sweep(fv, 2, rg[1, ]), 2, rg[2, ] - rg[1, ], "/")
    d  <- sqrt(rowSums(sweep(fv, 2, colMeans(fv, na.rm = TRUE))^2))
    dm <- mean(d)

    tibble(Usage = unit,
           FRic  = length(p) * tpdc$data$cell_volume,
           FEve  = sum(pmin(p, 1 / length(p))),
           FDiv  = (sum(p * (d - dm)) + dm) / (sum(p * abs(d - dm)) + dm))
  })
}

# Functional redundancy of each community of a TPDc
fred <- function(tpdc) {
  vapply(names(tpdc$TPDc$TPDc), function(unit) {
    m <- tpdc$TPDc$TPDc[[unit]]
    n <- tpdc$TPDc$speciesPerCell[[unit]][as.character(m[, "notZeroIndex"])]
    sum(as.integer(n) * m[, "notZeroProb"]) - 1
  }, numeric(1))
}

# Random community matrix: each row (except keep_row) keeps its number of species,
# drawn among all the species of the matrix
shuffle_rows <- function(sampUnit, keep_row = "All") {
  out <- sampUnit
  for (i in which(rownames(sampUnit) != keep_row)) {
    out[i, ] <- 0
    out[i, sample.int(ncol(sampUnit), sum(sampUnit[i, ] > 0))] <- 1
  }
  out
}

# --- Community matrices and TPDc per realm ------------------------------------

# Rows: uses + "All" (all native species of the realm); columns: species
sampunit_by_realm <- lapply(setNames(REALMS, REALMS), function(r) {
  d   <- species_realm %>% filter(Realm == r)
  mat <- rbind(t(as.matrix(d[, USAGES_ALL])), All = 1)
  colnames(mat) <- d$Species
  mat[rowSums(mat) > 0, , drop = FALSE]
})

tpdc_by_realm <- lapply(sampunit_by_realm, TPDc_large, TPDs = tpd_trait)

# --- Observed metrics ---------------------------------------------------------

fd_obs <- purrr::imap_dfr(tpdc_by_realm, ~ fd_metrics(.x) %>% mutate(Realm = .y, .before = 1)) %>%
  group_by(Realm) %>%
  mutate(FRic_pct = 100 * FRic / FRic[Usage == "All"]) %>%
  ungroup()

# % of the global FRic of the use occupied by the realm
fric_global <- purrr::map_dfr(USAGES_ALL, function(u) {
  cells    <- lapply(tpdc_by_realm, function(x) x$TPDc$TPDc[[u]][, "notZeroIndex"])
  n_global <- length(unique(unlist(cells)))
  tibble(Realm = names(cells), Usage = u, FRic_pct_glob = 100 * lengths(cells) / n_global)
})

# --- FRic null model ----------------------------------------------------------

sp_cells <- species_cells(tpd_trait)

fric_null <- purrr::imap_dfr(sampunit_by_realm, function(mat, r) {
  set.seed(seed_for(r))
  pool <- colnames(mat)
  purrr::map_dfr(setdiff(rownames(mat), "All"), function(u) {
    sp       <- colnames(mat)[mat[u, ] > 0]
    vol      <- tpd_trait$data$cell_volume
    null_val <- replicate(N_REPS, length(cells_of(sample(pool, length(sp)), sp_cells)) * vol)
    perm_stats(length(cells_of(sp, sp_cells)) * vol, null_val) %>%
      transmute(Realm = r, Usage = u, n = length(sp), FRic_SES = SES, FRic_p = Pval)
  })
})

# --- FRed null model ----------------------------------------------------------

if (!file.exists(FRED_FILE)) {
  future::plan(future::multisession, workers = n_workers())
  fred_null <- furrr::future_imap_dfr(sampunit_by_realm, function(mat, r) {
    set.seed(seed_for(r))
    obs      <- fred(tpdc_by_realm[[r]])
    null_mat <- replicate(N_REPS, fred(TPDc_large(tpd_trait, shuffle_rows(mat))))
    purrr::map_dfr(setdiff(names(obs), "All"), function(u) {
      perm_stats(obs[[u]], null_mat[u, ]) %>% mutate(realm = r, usage = u, redundancy = obs[[u]], .before = 1)
    })
  }, .options = furrr::furrr_options(seed = TRUE))
  future::plan(future::sequential)
  saveRDS(fred_null, FRED_FILE)
}

fred_null <- readRDS(FRED_FILE) %>%
  transmute(Realm = realm, Usage = usage, FRed = redundancy, FRed_SES = SES, FRed_p = Pval)

# --- Table --------------------------------------------------------------------

table_fd <- fd_obs %>%
  filter(Usage != "All") %>%
  left_join(fric_global, by = c("Realm", "Usage")) %>%
  left_join(fric_null, by = c("Realm", "Usage")) %>%
  left_join(fred_null, by = c("Realm", "Usage")) %>%
  mutate(Realm = factor(Realm, levels = REALMS), Usage = factor(Usage, levels = USAGES_ALL)) %>%
  arrange(Realm, Usage) %>%
  select(Realm, Usage, n, FRic, FRic_pct, FRic_pct_glob, FRic_SES, FRic_p, FEve, FDiv, FRed, FRed_SES, FRed_p)

print(table_fd, n = Inf, width = Inf)

# --- Save ---------------------------------------------------------------------

write_csv(table_fd, "output/annex_functional_metrics.csv", na = "")

# --- Session ------------------------------------------------------------------

sessionInfo()
