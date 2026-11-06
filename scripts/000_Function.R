# --- 000_Function -------------------------------------------------------------

# --- Palettes -----------------------------------------------------------------

eco_palette <- c(
  "Afrotropic"  = "#618B25",
  "Australasia" = "#E4733B",
  "Indo-Malay"  = "#E8C547",
  "Nearctic"    = "#4D6CFA",
  "Neotropic"   = "#66101F",
  "Palearctic"  = "#046865"
)

# --- TPD ----------------------------------------------------------------------

TPDsMean_large <- function(species, means, sds, alpha = 0.95, samples = NULL,
                           trait_ranges = NULL, n_divisions = NULL, tolerance = 0.05) {
  means <- as.matrix(means)
  dimensions <- ncol(means)
  if (dimensions > 4) {
    stop("No more than 4 dimensions are supported at this time; reduce the number of dimensions")
  }
  sds <- as.matrix(sds)
  if (all(dim(means) != dim(sds))) {
    stop("'means' and 'sds' must have the same dimensions")
  }
  if (length(species) != nrow(means)) {
    stop("The length of 'species' does not match the number of rows of 'means' and 'sds'")
  }
  if (any(is.na(means)) | any(is.na(sds)) | any(is.na(species))) {
    stop("NA values are not allowed in 'means', 'sds' or 'species'")
  }
  if (is.null(samples)) {
    species_base <- species
    if (length(unique(species_base)) == 1) {
      type <- "One population_One species"
    } else {
      type <- "One population_Multiple species"
    }
  } else {
    if (length(samples) != nrow(means)) {
      stop("The length of 'samples' does not match the number of rows of 'means' and 'sds'")
    }
    if (any(is.na(samples))) {
      stop("NA values are not allowed in 'samples'")
    }
    species_base <- paste(species, samples, sep = ".")
    if (length(unique(species)) == 1) {
      type <- "Multiple populations_One species"
    } else {
      type <- "Multiple populations_Multiple species"
    }
  }
  if (is.null(trait_ranges)) {
    trait_ranges <- rep(5, dimensions)
  }
  if (class(trait_ranges) != "list") {
    trait_ranges_aux <- trait_ranges
    trait_ranges <- list()
    for (dimens in 1:dimensions) {
      max_aux <- max(means[, dimens] + trait_ranges_aux[dimens] * sds[, dimens])
      min_aux <- min(means[, dimens] - trait_ranges_aux[dimens] * sds[, dimens])
      trait_ranges[[dimens]] <- c(min_aux, max_aux)
    }
  }
  if (is.null(n_divisions)) {
    n_divisions_choose <- c(1000, 200, 50, 25)
    n_divisions <- n_divisions_choose[dimensions]
  }
  grid_evaluate <- list()
  edge_length <- list()
  cell_volume <- 1
  for (dimens in 1:dimensions) {
    grid_evaluate[[dimens]] <- seq(
      from = trait_ranges[[dimens]][1],
      to   = trait_ranges[[dimens]][2],
      length = n_divisions
    )
    edge_length[[dimens]] <- grid_evaluate[[dimens]][2] - grid_evaluate[[dimens]][1]
    cell_volume <- cell_volume * edge_length[[dimens]]
  }
  evaluation_grid <- expand.grid(grid_evaluate)
  if (is.null(colnames(means))) {
    names(evaluation_grid) <- paste0("Trait.", 1:dimensions)
  } else {
    names(evaluation_grid) <- colnames(means)
  }
  if (dimensions == 1) {
    evaluation_grid <- as.matrix(evaluation_grid)
  }
  results <- list()
  results$data <- list(
    evaluation_grid = evaluation_grid,
    cell_volume = cell_volume,
    edge_length = edge_length,
    species = species,
    means = means,
    sds = sds,
    populations = if (is.null(samples)) NA else species_base,
    alpha = alpha,
    pop_means = list(),
    pop_sds = list(),
    pop_sigma = list(),
    dimensions = dimensions,
    type = type,
    method = "mean"
  )
  results$TPDs <- list()
  for (spi in 1:length(unique(species_base))) {
    if (spi == 1) {
      message(paste0("------- Calculating densities for ", type, " -----------\n"))
    }
    selected_rows <- which(species_base == unique(species_base)[spi])
    results$data$pop_means[[spi]] <- means[selected_rows, ]
    results$data$pop_sds[[spi]] <- sds[selected_rows, ]
    names(results$data$pop_means)[spi] <- names(results$data$pop_sds)[spi] <- unique(species_base)[spi]
    if (dimensions > 1) {
      results$data$pop_sigma[[spi]] <- diag(results$data$pop_sds[[spi]]^2)
      multNormAux <- mvtnorm::dmvnorm(
        x = evaluation_grid,
        mean = results$data$pop_means[[spi]],
        sigma = results$data$pop_sigma[[spi]]
      )
      multNormAux <- multNormAux / sum(multNormAux)
      extract_alpha <- function(x) {
        alphaSpace_aux <- x[order(x, decreasing = TRUE)]
        greater_prob <- alphaSpace_aux[which(cumsum(alphaSpace_aux) > alpha)[1]]
        x[x < greater_prob] <- 0
        x <- x / sum(x)
        return(x)
      }
      if (alpha < 1) {
        multNormAux <- extract_alpha(multNormAux)
      }
      notZeroIndex <- which(multNormAux != 0)
      notZeroProb  <- multNormAux[notZeroIndex]
      results$TPDs[[spi]] <- cbind(notZeroIndex, notZeroProb)
    }
    if (dimensions == 1) stop("This function is intended for > 1 dimension")
  }
  names(results$TPDs) <- unique(species_base)
  class(results) <- "TPDsp"
  return(results)
}

TPD_by_ecoregion <- function(fish_df,
                             global_TPDsp,
                             ecoregion_col = "Ecoregion",
                             species_col = "Species",
                             min_species = 10,
                             verbose = TRUE) {
  stopifnot(is.data.frame(fish_df))
  stopifnot(ecoregion_col %in% colnames(fish_df))
  stopifnot(species_col %in% colnames(fish_df))
  ecoregions <- unique(fish_df[[ecoregion_col]])
  ecoregions <- ecoregions[!is.na(ecoregions) & ecoregions != ""]
  out <- vector("list", length(ecoregions))
  names(out) <- ecoregions
  for (eco in ecoregions) {
    sp_eco <- fish_df %>%
      filter(.data[[ecoregion_col]] == eco) %>%
      pull(.data[[species_col]]) %>%
      unique()
    sp_eco <- sp_eco[!is.na(sp_eco) & sp_eco != ""]
    keep <- intersect(sp_eco, names(global_TPDsp$TPDs))
    if (length(keep) < min_species) {
      if (verbose) message("Skipping ecoregion '", eco, "' (n = ", length(keep), ")")
      out[[eco]] <- NULL
      next
    }
    if (verbose) message("Processing ecoregion: ", eco, " (n = ", length(keep), ")")
    out[[eco]] <- subset_TPDsp_by_species(global_TPDsp, keep)
  }
  out <- out[!vapply(out, is.null, logical(1))]
  out
}

subset_TPDsp_by_species <- function(global_TPDsp, species_keep) {
  if (!inherits(global_TPDsp, "TPDsp")) stop("global_TPDsp must be of class 'TPDsp'")
  species_keep <- unique(species_keep)
  species_keep <- species_keep[!is.na(species_keep) & species_keep != ""]
  available <- names(global_TPDsp$TPDs)
  keep <- intersect(species_keep, available)
  if (length(keep) == 0) {
    stop("No species from species_keep found in global_TPDsp$TPDs")
  }
  out <- global_TPDsp
  out$TPDs <- out$TPDs[keep]
  if (!is.null(out$data$species)) {
    idx <- which(out$data$species %in% keep)
    out$data$species <- out$data$species[idx]
    if (!is.null(out$data$means)) out$data$means <- out$data$means[idx, , drop = FALSE]
    if (!is.null(out$data$sds)) out$data$sds <- out$data$sds[idx, , drop = FALSE]
  }
  if (!is.null(out$data$pop_means)) out$data$pop_means <- out$data$pop_means[keep]
  if (!is.null(out$data$pop_sds)) out$data$pop_sds <- out$data$pop_sds[keep]
  if (!is.null(out$data$pop_sigma)) out$data$pop_sigma <- out$data$pop_sigma[keep]
  class(out) <- "TPDsp"
  out
}

# --- TPDc ---------------------------------------------------------------------

function_matrice_EU <- function(fish_df, uses_df, ecoregion_col = "Ecoregion",
                                species_col = "Species", drop_empty_ecoregions = TRUE,
                                drop_empty_usages = TRUE) {
  stopifnot(is.data.frame(fish_df))
  stopifnot(is.data.frame(uses_df))
  stopifnot(ecoregion_col %in% colnames(fish_df))
  stopifnot(species_col %in% colnames(fish_df))

  if (is.null(rownames(uses_df))) {
    stop("uses_df must have species names as rownames.")
  }

  ecoregions <- unique(fish_df[[ecoregion_col]])
  ecoregions <- ecoregions[!is.na(ecoregions) & ecoregions != ""]

  out <- vector("list", length(ecoregions))
  names(out) <- ecoregions

  for (eco in ecoregions) {
    sp_eco <- fish_df %>%
      filter(.data[[ecoregion_col]] == eco) %>%
      pull(.data[[species_col]]) %>%
      unique()
    sp_eco <- sp_eco[!is.na(sp_eco) & sp_eco != ""]
    sp_eco <- intersect(sp_eco, rownames(uses_df))

    if (length(sp_eco) == 0) {
      out[[eco]] <- NULL
      next
    }

    u <- uses_df[sp_eco, , drop = FALSE]
    u[] <- lapply(u, function(col) as.numeric(col))
    u[is.na(u)] <- 0

    mat <- t(as.matrix(u))
    mat <- rbind(mat, setNames(rep(1, ncol(mat)), colnames(mat)))
    rownames(mat)[nrow(mat)] <- "All"

    if (drop_empty_usages) {
      keep_rows <- rowSums(mat, na.rm = TRUE) > 0
      mat <- mat[keep_rows, , drop = FALSE]
    }

    if (drop_empty_ecoregions && nrow(mat) == 0) {
      out[[eco]] <- NULL
    } else {
      out[[eco]] <- mat
    }
  }

  if (drop_empty_ecoregions) {
    out <- out[!vapply(out, is.null, logical(1))]
  }

  out
}

TPDc_large <- function(TPDs, sampUnit) {
  sampUnit <- as.matrix(sampUnit)

  stopifnot(
    !is.null(colnames(sampUnit)),
    !is.null(rownames(sampUnit)),
    !anyNA(colnames(sampUnit)),
    !anyNA(rownames(sampUnit)),
    inherits(TPDs, "TPDsp")
  )

  nz <- which(sampUnit > 0, arr.ind = TRUE)
  samples <- rownames(sampUnit)[nz[, 1]]
  species <- colnames(sampUnit)[nz[, 2]]
  abundances <- sampUnit[nz]

  results <- list()
  results$data <- TPDs$data
  results$data$sampUnit <- sampUnit

  results$TPDc <- list(
    TPDc = vector("list", length(unique(samples))),
    species = vector("list", length(unique(samples))),
    abundances = vector("list", length(unique(samples))),
    speciesPerCell = vector("list", length(unique(samples)))
  )

  names_units <- unique(samples)

  for (i in seq_along(names_units)) {
    sel <- samples == names_units[i]
    sp_i <- species[sel]
    ab_i <- abundances[sel] / sum(abundances[sel])

    RTPDs <- numeric(nrow(results$data$evaluation_grid))
    cellsOcc <- integer()

    TPDs_aux <- TPDs$TPDs[sp_i]

    for (j in seq_along(TPDs_aux)) {
      cells <- TPDs_aux[[j]][, "notZeroIndex"]
      probs <- TPDs_aux[[j]][, "notZeroProb"] * ab_i[j]
      RTPDs[cells] <- RTPDs[cells] + probs
      cellsOcc <- c(cellsOcc, cells)
    }

    nz_cells <- which(RTPDs > 0)

    results$TPDc$TPDc[[i]] <- cbind(
      notZeroIndex = nz_cells,
      notZeroProb  = RTPDs[nz_cells]
    )
    results$TPDc$species[[i]] <- sp_i
    results$TPDc$abundances[[i]] <- ab_i
    results$TPDc$speciesPerCell[[i]] <- table(cellsOcc)
  }

  names(results$TPDc$TPDc) <- names_units
  names(results$TPDc$species) <- names_units
  names(results$TPDc$abundances) <- names_units
  names(results$TPDc$speciesPerCell) <- names_units

  class(results) <- "TPDcomm"
  results
}

Calc_FRich <- function(x) {
  cell_volume <- x$data$cell_volume

  if (inherits(x, "TPDcomm")) {
    TPDs <- x$TPDc$TPDc
  } else if (inherits(x, "TPDsp")) {
    TPDs <- x$TPDs
  } else {
    stop("Input must be TPDcomm or TPDsp")
  }

  vapply(TPDs, function(TPD) {
    length(TPD[, "notZeroIndex"]) * cell_volume
  }, numeric(1))
}

compute_TPDc_by_eco <- function(TPD_by_eco,
                                community_mats_by_eco,
                                verbose = TRUE) {
  ecos <- intersect(names(community_mats_by_eco), names(TPD_by_eco))
  ecos <- ecos[!is.na(ecos) & ecos != ""]
  out <- vector("list", length(ecos))
  names(out) <- ecos
  for (eco in ecos) {
    if (verbose) message("Computing TPDc for ecoregion: ", eco)
    mat <- community_mats_by_eco[[eco]]
    sp_keep <- intersect(colnames(mat), names(TPD_by_eco[[eco]]$TPDs))
    mat2 <- mat[, sp_keep, drop = FALSE]
    if (ncol(mat2) == 0) {
      warning("No species overlap for ecoregion '", eco, "' between matrix and TPDsp")
      out[[eco]] <- NULL
      next
    }
    out[[eco]] <- TPDc_large(TPDs = TPD_by_eco[[eco]], sampUnit = mat2)
  }
  out <- out[!vapply(out, is.null, logical(1))]
  out
}

build_group_matrix <- function(species_vec, group_name = "tmp") {
  matrix(1L, nrow = 1, ncol = length(species_vec),
         dimnames = list(group_name, species_vec))
}

fric_and_cells <- function(species_vec, tpd_trait) {
  tpdc <- TPDc_large(TPDs = tpd_trait, sampUnit = build_group_matrix(species_vec))
  list(
    FRic  = unname(Calc_FRich(tpdc)),
    cells = as.integer(tpdc$TPDc$TPDc[[1]][, "notZeroIndex"])
  )
}

fric_cells <- function(species_vec, sp_indices, cell_volume) {
  length(unique(unlist(sp_indices[species_vec], use.names = FALSE))) * cell_volume
}

# --- FRic, FEve, FDiv ---------------------------------------------------------

FD_sparse <- function(TPDc) {
  stopifnot(inherits(TPDc, "TPDcomm"))
  grid <- as.matrix(TPDc$data$evaluation_grid)
  cell_volume <- TPDc$data$cell_volume

  purrr::imap_dfr(TPDc$TPDc$TPDc, function(TPD, usage) {
    p <- TPD[, "notZeroProb"]
    n_cells <- length(p)

    fv <- grid[TPD[, "notZeroIndex"], , drop = FALSE]
    rng <- apply(fv, 2, range)
    fv <- sweep(sweep(fv, 2, rng[1, ]), 2, rng[2, ] - rng[1, ], "/")
    cog_dist <- sqrt(rowSums(sweep(fv, 2, colMeans(fv, na.rm = TRUE))^2))
    mean_dist <- mean(cog_dist)

    tibble::tibble(
      Usage = usage,
      FRic = n_cells * cell_volume,
      FEve = sum(pmin(p, 1 / n_cells)),
      FDiv = (sum(p * (cog_dist - mean_dist)) + mean_dist) /
        (sum(p * abs(cog_dist - mean_dist)) + mean_dist)
    )
  })
}

FD_by_realm <- function(TPDc_by_eco) {
  purrr::imap_dfr(TPDc_by_eco, function(TPDc, realm) {
    dplyr::mutate(FD_sparse(TPDc), Realm = realm, .before = 1)
  })
}

fric_pct_global <- function(TPDc_by_eco) {
  vols <- vapply(TPDc_by_eco, function(x) x$data$cell_volume, numeric(1))
  stopifnot(all(abs(vols - vols[1]) < 1e-12))

  cells <- purrr::imap_dfr(TPDc_by_eco, function(TPDc, realm) {
    tibble::tibble(
      Realm = realm,
      Usage = names(TPDc$TPDc$TPDc),
      cells = lapply(TPDc$TPDc$TPDc, function(TPD) TPD[, "notZeroIndex"])
    )
  })

  cells %>%
    dplyr::group_by(Usage) %>%
    dplyr::mutate(n_global = length(unique(unlist(cells)))) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(Realm, Usage, FRic_pct_glob = 100 * lengths(cells) / n_global)
}

richness_by_realm <- function(TPDc_by_eco) {
  purrr::imap_dfr(TPDc_by_eco, function(TPDc, realm) {
    tibble::tibble(
      Realm    = realm,
      Usage    = names(TPDc$TPDc$abundances),
      Richness = vapply(TPDc$TPDc$abundances, function(a) sum(a > 0), integer(1))
    )
  })
}

# --- Redundancy ---------------------------------------------------------------

redundancy_large <- function(TPDc) {
  if (!inherits(TPDc, "TPDcomm")) {
    stop("TPDc must be an object of class 'TPDcomm'.")
  }

  usages <- names(TPDc$TPDc$TPDc)

  map_dfr(usages, function(u) {
    tpd_sparse <- TPDc$TPDc$TPDc[[u]]
    sp_per_cell <- TPDc$TPDc$speciesPerCell[[u]]
    abund <- TPDc$TPDc$abundances[[u]]

    richness <- sum(abund > 0)

    idx <- as.integer(tpd_sparse[, 1])
    prob <- as.numeric(tpd_sparse[, 2])

    M_map <- as.integer(sp_per_cell)
    names(M_map) <- names(sp_per_cell)

    M <- M_map[as.character(idx)]
    M[is.na(M)] <- 0L

    redundancy <- sum(M * prob) - 1

    redundancyRelative <- if (richness > 1) {
      (redundancy / (richness - 1)) * 100
    } else {
      NA_real_
    }

    tibble(
      usage = u,
      richness = richness,
      redundancy = redundancy,
      redundancyRelative = redundancyRelative,
      n_cells_nonzero = length(idx)
    )
  })
}

redundancy_by_realm <- function(TPDc_by_eco) {
  if (!is.list(TPDc_by_eco)) stop("TPDc_by_eco must be a list of TPDcomm objects.")

  imap_dfr(TPDc_by_eco, function(tpd_realm, realm_name) {
    res <- redundancy_large(tpd_realm)
    mutate(res, realm = realm_name, .before = 1)
  })
}

get_n_cores_minus2 <- function(n_cores = NULL, reserve = 2L) {
  if (!is.null(n_cores)) return(as.integer(max(1L, n_cores)))

  avail <- parallel::detectCores(logical = TRUE)
  if (is.na(avail) || avail < 1) avail <- 1L

  as.integer(max(1L, avail - as.integer(reserve)))
}

realm_seed_from_name <- function(seed, realm_name) {
  s <- sum(utf8ToInt(realm_name))
  as.integer((seed + 1000L * s) %% .Machine$integer.max)
}

coerce_redundancy_tbl <- function(x) {
  if (is.data.frame(x)) return(as_tibble(x))
  if (is.list(x) && !is.null(x$redundancy) && !is.null(names(x$redundancy))) {
    return(tibble(
      usage = names(x$redundancy),
      redundancy = as.numeric(x$redundancy),
      richness = as.integer(x$richness[names(x$redundancy)]),
      redundancyRelative = as.numeric(x$redundancyRelative[names(x$redundancy)])
    ))
  }
  stop("Unknown output format from redundancy_large(). Please adapt coerce_redundancy_tbl().")
}

randomize_sampUnit_keep_rowsums <- function(sampUnit, keep_row = "All") {
  stopifnot(is.matrix(sampUnit))
  stopifnot(!is.null(rownames(sampUnit)))
  stopifnot(!is.null(colnames(sampUnit)))
  rn <- rownames(sampUnit)
  cn <- colnames(sampUnit)
  sampUnit_bin <- 0 + (sampUnit > 0)
  out <- matrix(0L, nrow = nrow(sampUnit_bin), ncol = ncol(sampUnit_bin),
                dimnames = list(rn, cn))
  row_sums <- rowSums(sampUnit_bin)
  for (i in seq_len(nrow(sampUnit_bin))) {
    if (!is.null(keep_row) && rn[i] == keep_row) {
      out[i, ] <- sampUnit_bin[i, ]
    } else {
      n_i <- row_sums[i]
      if (n_i == 0) next
      chosen <- sample.int(ncol(sampUnit_bin), size = n_i, replace = FALSE)
      out[i, chosen] <- 1L
    }
  }
  out
}

run_null_FRed_one_realm <- function(realm_name,
                                    TPDs_realm,
                                    TPDc_realm_obs,
                                    B = 99,
                                    keep_row = "All",
                                    seed = 123,
                                    verbose = TRUE) {
  stopifnot(inherits(TPDs_realm, "TPDsp"))
  stopifnot(inherits(TPDc_realm_obs, "TPDcomm"))

  set.seed(seed)

  sampUnit_obs <- as.matrix(TPDc_realm_obs$data$sampUnit)

  if (!all(colnames(sampUnit_obs) %in% names(TPDs_realm$TPDs))) {
    missing <- setdiff(colnames(sampUnit_obs), names(TPDs_realm$TPDs))
    stop("Realm '", realm_name, "': TPDs missing species: ", paste(missing, collapse = " / "))
  }
  if (!is.null(keep_row) && !(keep_row %in% rownames(sampUnit_obs))) {
    stop("Realm '", realm_name, "': keep_row = '", keep_row, "' not found in rownames(sampUnit).")
  }

  obs_tbl <- coerce_redundancy_tbl(redundancy_large(TPDc_realm_obs))
  stopifnot(all(c("usage", "redundancy", "richness") %in% names(obs_tbl)))

  obs_vec <- obs_tbl$redundancy
  names(obs_vec) <- obs_tbl$usage

  usages <- rownames(sampUnit_obs)

  null_mat <- matrix(
    NA_real_, nrow = length(usages), ncol = B,
    dimnames = list(usages, paste0("iter_", seq_len(B)))
  )

  if (verbose) message("Realm: ", realm_name, " | running B = ", B, " null iterations")

  for (b in seq_len(B)) {
    if (verbose && (b %% max(1, floor(B / 10)) == 0)) {
      message("  iter ", b, "/", B)
    }

    sampUnit_null <- randomize_sampUnit_keep_rowsums(sampUnit_obs, keep_row = keep_row)
    TPDc_null <- TPDc_large(TPDs = TPDs_realm, sampUnit = sampUnit_null)
    r_null_tbl <- coerce_redundancy_tbl(redundancy_large(TPDc_null))

    null_mat[usages, b] <- r_null_tbl$redundancy[match(usages, r_null_tbl$usage)]
  }

  ses_tbl <- perm_stats_tbl(obs_vec = obs_vec, null_mat = null_mat)

  dplyr::left_join(
    ses_tbl,
    dplyr::select(obs_tbl, usage, richness, redundancy, redundancyRelative),
    by = "usage"
  ) |>
    dplyr::mutate(realm = realm_name, .before = 1)
}

run_null_FRed_all_realms <- function(TPD_by_eco,
                                     TPDc_by_eco,
                                     B = 99,
                                     keep_row = "All",
                                     seed = 123,
                                     verbose = TRUE,
                                     n_cores = NULL,
                                     reserve_cores = 2L) {
  stopifnot(is.list(TPD_by_eco), is.list(TPDc_by_eco))

  realms <- intersect(names(TPD_by_eco), names(TPDc_by_eco))
  if (length(realms) == 0) stop("No matching realm names between TPD_by_eco and TPDc_by_eco.")

  n_workers <- get_n_cores_minus2(n_cores = n_cores, reserve = reserve_cores)

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)

  future::plan(future::multisession, workers = n_workers)

  if (verbose) {
    message("Parallel realms: ", length(realms), " | workers = ", n_workers,
            " | B per realm (sequential) = ", B)
  }

  furrr::future_map_dfr(
    realms,
    function(realm_name) {
      realm_seed <- realm_seed_from_name(seed = seed, realm_name = realm_name)

      run_null_FRed_one_realm(
        realm_name = realm_name,
        TPDs_realm = TPD_by_eco[[realm_name]],
        TPDc_realm_obs = TPDc_by_eco[[realm_name]],
        B = B,
        keep_row = keep_row,
        seed = realm_seed,
        verbose = verbose
      )
    },
    .options = furrr::furrr_options(seed = TRUE)
  )
}

# --- SES and P ----------------------------------------------------------------

# P = position of the observed value in the null distribution:
# P = (1 + #null < obs + #null == obs / 2) / (B + 1), ties counted for half.
# P > 0.975 = higher than random, P < 0.025 = lower than random.

null_significant <- function(p, alpha = 0.05) {
  !is.na(p) & (p < alpha / 2 | p > 1 - alpha / 2)
}

null_direction <- function(p, alpha = 0.05) {
  dplyr::case_when(
    is.na(p)                       ~ NA_character_,
    !null_significant(p, alpha)    ~ "Not different from random",
    p > 0.5                        ~ "Higher than random",
    TRUE                           ~ "Lower than random"
  )
}

perm_stats <- function(obs, rand, probs = c(0.025, 0.975)) {
  rand <- as.numeric(rand)
  rand <- rand[is.finite(rand)]
  B <- length(rand)

  mean_null <- if (B > 0) mean(rand) else NA_real_
  sd_null   <- if (B > 1) stats::sd(rand) else NA_real_

  ses <- if (!is.finite(obs) || B < 2 || !is.finite(sd_null) || sd_null == 0) {
    NA_real_
  } else {
    (obs - mean_null) / sd_null
  }

  if (B > 0) {
    ci <- as.numeric(stats::quantile(rand, probs = probs, na.rm = TRUE, names = FALSE, type = 7))
    ci025 <- ci[1]
    ci975 <- ci[2]
  } else {
    ci025 <- NA_real_
    ci975 <- NA_real_
  }

  if (!is.finite(obs) || B < 1) {
    p_val <- NA_real_
  } else {
    p_val <- (1 + sum(rand < obs) + sum(rand == obs) / 2) / (B + 1)
  }

  tibble::tibble(
    Observed = obs,
    MeanRd   = mean_null,
    SdRd     = sd_null,
    CI025Rd  = ci025,
    CI975Rd  = ci975,
    SES      = ses,
    Pval     = p_val,
    Nreps    = B
  )
}

perm_stats_tbl <- function(obs_vec, null_mat, probs = c(0.025, 0.975)) {
  stopifnot(is.matrix(null_mat))
  stopifnot(!is.null(rownames(null_mat)))

  usages <- rownames(null_mat)
  stopifnot(all(usages %in% names(obs_vec)))

  obs <- obs_vec[usages]

  stats_list <- lapply(usages, function(u) {
    perm_stats(obs = obs[[u]], rand = null_mat[u, ], probs = probs)
  })

  out <- dplyr::bind_rows(stats_list)
  dplyr::mutate(out, usage = usages, .before = 1)
}

angle_deg <- function(u, v) {
  nu <- sqrt(sum(u^2)); nv <- sqrt(sum(v^2))
  if (!is.finite(nu) || !is.finite(nv) || nu == 0 || nv == 0) return(NA_real_)
  cosang <- sum(u * v) / (nu * nv)
  cosang <- max(-1, min(1, cosang))
  acos(cosang) * 180 / pi
}

# --- FRic null models ---------------------------------------------------------

extract_species_cells <- function(TPDs_object) {
  cell_vol <- TPDs_object$data$cell_volume
  species_cell_indices <- lapply(TPDs_object$TPDs, function(x) x[, "notZeroIndex"])
  list(indices = species_cell_indices, vol = cell_vol)
}

fast_fric_from_pool <- function(pool_species, n_sample, species_indices_list, cell_volume) {
  if (length(pool_species) < n_sample) return(NA_real_)
  sampled_sp <- sample(pool_species, n_sample, replace = FALSE)
  all_cells <- unlist(species_indices_list[sampled_sp], use.names = FALSE)
  length(unique(all_cells)) * cell_volume
}

compute_ses_one_row <- function(ecoregion, usage, n_sp, fric_obs, pool_vec, n_reps,
                                species_indices_list, cell_volume) {
  if (is.na(n_sp) || n_sp <= 0 || length(pool_vec) < n_sp || !is.finite(fric_obs)) {
    return(tibble::tibble(
      Ecoregion = ecoregion, Usage = usage, N_sp = n_sp,
      Pool_size = length(pool_vec),
      FRic_obs = fric_obs,
      FRic_null_mean = NA_real_, FRic_null_sd = NA_real_,
      SES_FRic = NA_real_, Pval = NA_real_, Nreps = 0L,
      FRic_null_values = list(NA_real_)
    ))
  }

  null_vals <- replicate(
    n_reps,
    fast_fric_from_pool(pool_vec, n_sp, species_indices_list, cell_volume)
  )

  ps <- perm_stats(obs = fric_obs, rand = null_vals)

  tibble::tibble(
    Ecoregion = ecoregion,
    Usage = usage,
    N_sp = n_sp,
    Pool_size = length(pool_vec),
    FRic_obs = fric_obs,
    FRic_null_mean = ps$MeanRd,
    FRic_null_sd = ps$SdRd,
    SES_FRic = ps$SES,
    Pval = ps$Pval,
    Nreps = ps$Nreps,
    FRic_null_values = list(null_vals)
  )
}

run_null_FRic_by_realm <- function(TPDc_by_eco, TPDsp, B = 999, seed = 123) {
  sp_cells <- extract_species_cells(TPDsp)

  purrr::imap_dfr(TPDc_by_eco, function(TPDc, realm) {
    set.seed(realm_seed_from_name(seed, realm))
    species <- TPDc$TPDc$species
    pool <- species[["All"]]
    usages <- setdiff(names(species), "All")

    purrr::map_dfr(usages, function(u) {
      compute_ses_one_row(
        ecoregion = realm,
        usage = u,
        n_sp = length(species[[u]]),
        fric_obs = length(TPDc$TPDc$TPDc[[u]][, "notZeroIndex"]) * TPDc$data$cell_volume,
        pool_vec = pool,
        n_reps = B,
        species_indices_list = sp_cells$indices,
        cell_volume = sp_cells$vol
      )
    })
  }) %>%
    dplyr::transmute(Realm = Ecoregion, Usage, n = N_sp, Pool_size,
                     FRic_null_mean, FRic_null_sd,
                     FRic_SES = SES_FRic, FRic_p = Pval, Nreps)
}

# Species used for u are pooled across realms and randomly reassigned to
# realms (same number per realm): uniqueness expected if every realm drew on
# the same worldwide set of used morphologies.
# realm_pools: if given, each realm draws in its own pool instead of sp_global_u
null_unique_one_usage <- function(u, eco_usage, sp_global_u, realms_present,
                                  sp_indices, n_reps = 999, seed = 123,
                                  realm_pools = NULL) {
  n_sp_realm <- purrr::map_int(realms_present, function(n) {
    length(unique(eco_usage$Species[eco_usage$Usage == u & eco_usage$Ecoregion == n]))
  })
  names(n_sp_realm) <- realms_present

  null_mat <- matrix(NA_real_, nrow = length(realms_present), ncol = n_reps,
                     dimnames = list(realms_present, NULL))

  set.seed(realm_seed_from_name(seed, u))

  for (b in seq_len(n_reps)) {
    draws <- purrr::map(realms_present, function(n) {
      pool_n <- if (is.null(realm_pools)) sp_global_u else realm_pools[[n]]
      sample(pool_n, n_sp_realm[[n]], replace = FALSE)
    })
    names(draws) <- realms_present
    cells_by_realm <- purrr::map(draws, ~ unique(unlist(sp_indices[.x], use.names = FALSE)))

    for (n in realms_present) {
      cells_n     <- cells_by_realm[[n]]
      cells_other <- unique(unlist(cells_by_realm[setdiff(realms_present, n)], use.names = FALSE))
      null_mat[n, b] <- 100 * length(setdiff(cells_n, cells_other)) / length(cells_n)
    }
  }

  tibble::tibble(
    Realm     = realms_present,
    Usage     = u,
    null_mean = rowMeans(null_mat, na.rm = TRUE),
    null_sd   = apply(null_mat, 1, sd, na.rm = TRUE),
    null_vals = purrr::map(realms_present, ~ null_mat[.x, ])
  )
}

# Uniqueness against the whole fauna of the other realms: share of the cells
# filled by the used species of realm n that no native species (used or not)
# of any other realm occupies. Null: same number of species drawn from realm
# n's own pool; the reference (other realms' fauna) is independent of use.
null_unique_vs_fauna <- function(u, eco_usage, realm_pools, sp_indices,
                                 n_reps = 999, seed = 123) {
  realms_present <- intersect(names(realm_pools), unique(eco_usage$Ecoregion[eco_usage$Usage == u]))
  cells_fauna    <- purrr::map(realm_pools, ~ unique(unlist(sp_indices[.x], use.names = FALSE)))

  share_unique <- function(sp, cells_other) {
    cells_n <- unique(unlist(sp_indices[sp], use.names = FALSE))
    100 * length(setdiff(cells_n, cells_other)) / length(cells_n)
  }

  purrr::map_dfr(realms_present, function(n) {
    sp_used     <- unique(eco_usage$Species[eco_usage$Usage == u & eco_usage$Ecoregion == n])
    cells_other <- unique(unlist(cells_fauna[setdiff(names(realm_pools), n)], use.names = FALSE))

    set.seed(realm_seed_from_name(seed, paste0(u, "_", n, "_fauna")))
    null_vals <- vapply(
      seq_len(n_reps),
      function(b) share_unique(sample(realm_pools[[n]], length(sp_used), replace = FALSE), cells_other),
      numeric(1)
    )

    perm_stats(obs = share_unique(sp_used, cells_other), rand = null_vals) %>%
      dplyr::transmute(
        Realm = n, Usage = u, n_sp = length(sp_used), n_pool = length(realm_pools[[n]]),
        pct_unique_fauna = Observed, null_mean_fauna = MeanRd,
        null_CI025_fauna = CI025Rd, null_CI975_fauna = CI975Rd,
        SES_fauna = SES, P_fauna = Pval
      )
  })
}

null_fric_global_pool <- function(eco_usage, use_order, realms, sp_indices, cell_volume,
                                  n_reps = 999, seed = 123) {
  purrr::map_dfr(use_order, function(u) {

    pool_u      <- unique(eco_usage$Species[eco_usage$Usage == u])
    fric_global <- fric_cells(pool_u, sp_indices, cell_volume)

    purrr::map_dfr(realms, function(r) {

      sp_r <- unique(eco_usage$Species[eco_usage$Usage == u & eco_usage$Ecoregion == r])
      n_r  <- length(sp_r)
      obs  <- 100 * fric_cells(sp_r, sp_indices, cell_volume) / fric_global

      set.seed(realm_seed_from_name(seed, paste0(u, "_", r)))
      null_vals <- vapply(
        seq_len(n_reps),
        function(b) 100 * fric_cells(sample(pool_u, n_r, replace = FALSE), sp_indices, cell_volume) / fric_global,
        numeric(1)
      )

      perm_stats(obs = obs, rand = null_vals) %>%
        dplyr::transmute(
          Realm = r, Usage = u, n_sp = n_r, n_pool = length(pool_u),
          pct_FRic_obs = Observed, pct_FRic_null_mean = MeanRd, pct_FRic_null_sd = SdRd,
          pct_FRic_CI025 = CI025Rd, pct_FRic_CI975 = CI975Rd,
          SES_FRic = SES, P_FRic = Pval, Nreps
        )
    })
  })
}

# --- Overlap ------------------------------------------------------------------

dissim_large <- function(x = NULL) {
  if (inherits(x, "TPDcomm")) {
    TPDType <- "Communities"
    TPDc <- x
  } else if (inherits(x, "TPDsp")) {
    TPDType <- "Populations"
    TPDs <- x
  } else {
    stop("x must be an object of class TPDcomm or TPDsp")
  }

  results <- list()

  Calc_dissim <- function(x) {
    results_samp <- list()

    if (TPDType == "Communities") {
      TPD <- x$TPDc$TPDc
      names_aux <- names(x$TPDc$TPDc)
    }
    if (TPDType == "Populations") {
      TPD <- x$TPDs
      names_aux <- names(x$TPDs)
    }

    n <- length(TPD)
    results_samp$dissimilarity <- matrix(NA, ncol = n, nrow = n, dimnames = list(names_aux, names_aux))
    results_samp$P_shared      <- matrix(NA, ncol = n, nrow = n, dimnames = list(names_aux, names_aux))
    results_samp$P_non_shared  <- matrix(NA, ncol = n, nrow = n, dimnames = list(names_aux, names_aux))

    for (i in 1:n) {
      TPD_i <- TPD[[i]]
      for (j in 1:n) {
        if (i > j) {
          TPD_j <- TPD[[j]]
          commonTPD <- rbind(TPD_i, TPD_j)
          duplicatedCells <- names(which(table(commonTPD[, "notZeroIndex"]) == 2))
          doubleTPD <- commonTPD[which(commonTPD[, "notZeroIndex"] %in% duplicatedCells), ]

          O_aux <- sum(tapply(doubleTPD[, "notZeroProb"], doubleTPD[, "notZeroIndex"], min))
          A_aux <- sum(tapply(doubleTPD[, "notZeroProb"], doubleTPD[, "notZeroIndex"], max)) - O_aux

          only_in_i_aux <- which(TPD_i[, "notZeroIndex"] %in% setdiff(TPD_i[, "notZeroIndex"], TPD_j[, "notZeroIndex"]))
          B_aux <- sum(TPD_i[only_in_i_aux, "notZeroProb"])

          only_in_j_aux <- which(TPD_j[, "notZeroIndex"] %in% setdiff(TPD_j[, "notZeroIndex"], TPD_i[, "notZeroIndex"]))
          C_aux <- sum(TPD_j[only_in_j_aux, "notZeroProb"])

          results_samp$dissimilarity[i, j] <- results_samp$dissimilarity[j, i] <- 1 - O_aux

          if (results_samp$dissimilarity[j, i] == 0) {
            results_samp$P_non_shared[i, j] <- NA
            results_samp$P_non_shared[j, i] <- NA
            results_samp$P_shared[i, j] <- NA
            results_samp$P_shared[j, i] <- NA
          } else {
            results_samp$P_non_shared[i, j] <- results_samp$P_non_shared[j, i] <- (2 * min(B_aux, C_aux)) / (A_aux + 2 * min(B_aux, C_aux))
            results_samp$P_shared[i, j] <- results_samp$P_shared[j, i] <- 1 - results_samp$P_non_shared[i, j]
          }
        }
        if (i == j) {
          results_samp$dissimilarity[i, j] <- 0
        }
      }
    }
    results_samp
  }

  if (TPDType == "Communities") {
    message("Computing dissimilarities between ", length(TPDc$TPDc$TPDc), " communities.")
    results$communities <- Calc_dissim(TPDc)
  }
  if (TPDType == "Populations") {
    message("Computing dissimilarities between ", length(TPDs$TPDs), " populations.")
    results$populations <- Calc_dissim(TPDs)
  }

  class(results) <- "OverlapDiss"
  results
}

build_sampUnit_for_usage <- function(dat, usage_col, valid_species, all_required_species) {
  comm_long <- dat %>%
    select(Species, Ecoregion, all_of(usage_col)) %>%
    filter(!is.na(Ecoregion), Ecoregion != "") %>%
    filter(Species %in% valid_species) %>%
    filter(.data[[usage_col]] == 1) %>%
    distinct(Ecoregion, Species) %>%
    mutate(Present = 1)
  if (nrow(comm_long) == 0) {
    message("Usage '", usage_col, "': no records after filtering (returning NULL).")
    return(NULL)
  }
  sampUnit_df <- comm_long %>%
    pivot_wider(
      names_from  = Species,
      values_from = Present,
      values_fill = 0
    ) %>%
    rename(Community_ID = Ecoregion)

  sampUnit_mat <- as.matrix(sampUnit_df %>% select(-Community_ID))
  rownames(sampUnit_mat) <- sampUnit_df$Community_ID
  missing_species <- setdiff(all_required_species, colnames(sampUnit_mat))
  if (length(missing_species) > 0) {
    zero_mat <- matrix(
      0,
      nrow = nrow(sampUnit_mat),
      ncol = length(missing_species),
      dimnames = list(rownames(sampUnit_mat), missing_species)
    )
    sampUnit_mat <- cbind(sampUnit_mat, zero_mat)
  }
  sampUnit_mat <- sampUnit_mat[, all_required_species, drop = FALSE]
  rs <- rowSums(sampUnit_mat)
  if (any(rs == 0)) {
    message("Usage '", usage_col, "': dropping ", sum(rs == 0), " empty ecoregion(s).")
    sampUnit_mat <- sampUnit_mat[rs > 0, , drop = FALSE]
  }
  if (nrow(sampUnit_mat) < 2) {
    message("Usage '", usage_col, "': <2 non-empty communities; dissimilarity may be trivial.")
  }
  sampUnit_mat
}

p_non_shared_to_long <- function(P_non_shared, usage_col) {
  if (is.null(P_non_shared)) {
    return(tibble(
      Usage = character(),
      Community_1 = character(),
      Community_2 = character(),
      P_non_shared = numeric()
    ))
  }
  if (inherits(P_non_shared, "dist")) {
    m <- as.matrix(P_non_shared)
    out <- as.data.frame(as.table(m), stringsAsFactors = FALSE)
    colnames(out) <- c("Community_1", "Community_2", "P_non_shared")
  } else if (is.matrix(P_non_shared)) {
    out <- as.data.frame(as.table(P_non_shared), stringsAsFactors = FALSE)
    colnames(out) <- c("Community_1", "Community_2", "P_non_shared")
  } else if (is.data.frame(P_non_shared)) {
    out <- as_tibble(P_non_shared)
    if (!all(c("Community_1", "Community_2", "P_non_shared") %in% names(out))) {
      out <- out %>% mutate(Usage = usage_col, .before = 1)
      return(out)
    }
  } else {
    stop("Unsupported P_non_shared type: ", paste(class(P_non_shared), collapse = ", "))
  }
  as_tibble(out) %>%
    mutate(Usage = usage_col, .before = 1)
}

p_shared_to_long <- function(P_shared = NULL, P_non_shared = NULL, usage_col) {
  if (is.null(P_shared)) {
    if (is.null(P_non_shared)) {
      return(tibble(
        Usage = character(),
        Community_1 = character(),
        Community_2 = character(),
        P_shared = numeric()
      ))
    }
    P_shared <- P_non_shared
    compute_from_nonshared <- TRUE
  } else {
    compute_from_nonshared <- FALSE
  }
  if (inherits(P_shared, "dist")) {
    m <- as.matrix(P_shared)
    out <- as.data.frame(as.table(m), stringsAsFactors = FALSE)
    colnames(out) <- c("Community_1", "Community_2", "P_shared")
  } else if (is.matrix(P_shared)) {
    out <- as.data.frame(as.table(P_shared), stringsAsFactors = FALSE)
    colnames(out) <- c("Community_1", "Community_2", "P_shared")
  } else if (is.data.frame(P_shared)) {
    out <- as_tibble(P_shared)
    if (!all(c("Community_1", "Community_2", "P_shared") %in% names(out))) {
      out <- out %>% mutate(Usage = usage_col, .before = 1)
      return(out)
    }
  } else {
    stop("Unsupported P_shared type: ", paste(class(P_shared), collapse = ", "))
  }
  out <- as_tibble(out) %>%
    mutate(P_shared = as.numeric(P_shared))
  if (compute_from_nonshared) {
    out <- out %>%
      mutate(P_shared = 1 - P_shared)
  }

  out %>%
    mutate(Usage = usage_col, .before = 1)
}

# Proportion of shared space of two TPDc given as dense probability vectors
# over the same cells (same formulas as dissim_large)
pair_overlap_dense <- function(a, b) {
  both <- a > 0 & b > 0
  O    <- sum(pmin(a[both], b[both]))
  A    <- sum(pmax(a[both], b[both])) - O
  B    <- sum(a[a > 0 & !both])
  C    <- sum(b[b > 0 & !both])
  if (1 - O == 0) return(c(P_shared = NA_real_, P_non_shared = NA_real_))
  p_non_shared <- (2 * min(B, C)) / (A + 2 * min(B, C))
  c(P_shared = 1 - p_non_shared, P_non_shared = p_non_shared)
}

# Pairwise null model in the global pool of the use: for each realm pair, the
# k species shared by the two realms, then the nA - k and nB - k species found
# in only one of them, are drawn without replacement among the species used
# worldwide. Richness of both realms and number of shared species are fixed.
run_null_overlap_one_usage <- function(usage_name,
                                       sampUnit_obs,
                                       TPDs,
                                       B = 999,
                                       seed = 123,
                                       verbose = TRUE) {
  stopifnot(is.matrix(sampUnit_obs), inherits(TPDs, "TPDsp"))

  tpdc_obs      <- TPDc_large(TPDs = TPDs, sampUnit = sampUnit_obs)
  dissim_obs    <- dissim_large(tpdc_obs)
  obs_shared    <- dissim_obs$communities$P_shared
  obs_nonshared <- dissim_obs$communities$P_non_shared

  realms <- rownames(sampUnit_obs)
  if (length(realms) < 2) {
    return(list(usage = usage_name, obs_tbl = tibble::tibble(), null_tbl = tibble::tibble()))
  }
  pairs <- utils::combn(realms, 2, simplify = FALSE)

  obs_tbl <- purrr::map_dfr(pairs, function(p) {
    tibble::tibble(
      Community_1      = p[1],
      Community_2      = p[2],
      P_shared_obs     = obs_shared[p[1], p[2]],
      P_non_shared_obs = obs_nonshared[p[1], p[2]]
    )
  })

  # Species x cell probabilities of the global pool, restricted to the cells it
  # occupies (sparse, cells x species)
  pool    <- colnames(sampUnit_obs)[colSums(sampUnit_obs) > 0]
  tpd_sp  <- TPDs$TPDs[pool]
  cells   <- unlist(lapply(tpd_sp, function(x) x[, "notZeroIndex"]), use.names = FALSE)
  cell_id <- match(cells, sort(unique(cells)))
  M <- Matrix::sparseMatrix(
    i = cell_id,
    j = rep(seq_along(pool), vapply(tpd_sp, nrow, integer(1))),
    x = unlist(lapply(tpd_sp, function(x) x[, "notZeroProb"]), use.names = FALSE)
  )

  sp_obs <- lapply(realms, function(r) which(sampUnit_obs[r, pool] > 0))
  names(sp_obs) <- realms
  pair_n <- lapply(pairs, function(p) {
    c(nA = length(sp_obs[[p[1]]]), nB = length(sp_obs[[p[2]]]),
      k  = length(intersect(sp_obs[[p[1]]], sp_obs[[p[2]]])))
  })

  if (verbose) {
    message("Usage: ", usage_name, " | running B = ", B,
            " null iterations (", length(pairs), " realm pairs, pool = ",
            length(pool), " species)")
  }

  null_list <- furrr::future_map(seq_len(B), function(b) {
    purrr::map2_dfr(pairs, pair_n, function(p, n) {
      # draw[1:k] shared, then nA - k in A only, then nB - k in B only
      draw <- sample.int(length(pool), n[["nA"]] + n[["nB"]] - n[["k"]])
      sp_a <- draw[seq_len(n[["nA"]])]
      sp_b <- draw[c(seq_len(n[["k"]]), n[["nA"]] + seq_len(n[["nB"]] - n[["k"]]))]
      ov   <- pair_overlap_dense(
        Matrix::rowSums(M[, sp_a, drop = FALSE]) / n[["nA"]],
        Matrix::rowSums(M[, sp_b, drop = FALSE]) / n[["nB"]]
      )
      tibble::tibble(
        Community_1  = p[1],
        Community_2  = p[2],
        P_shared     = ov[["P_shared"]],
        P_non_shared = ov[["P_non_shared"]]
      )
    })
  }, .options = furrr::furrr_options(seed = seed))

  null_tbl <- dplyr::bind_rows(null_list, .id = "iter")

  list(usage = usage_name, obs_tbl = obs_tbl, null_tbl = null_tbl)
}

summarize_null_overlap <- function(res) {
  usage    <- res$usage
  obs_tbl  <- res$obs_tbl
  null_tbl <- res$null_tbl

  if (nrow(obs_tbl) == 0) return(tibble::tibble())

  purrr::pmap_dfr(obs_tbl, function(Community_1, Community_2, P_shared_obs, P_non_shared_obs) {
    null_pair <- dplyr::filter(
      null_tbl,
      Community_1 == !!Community_1,
      Community_2 == !!Community_2
    )

    stats_shared    <- perm_stats(obs = P_shared_obs,     rand = null_pair$P_shared)
    stats_nonshared <- perm_stats(obs = P_non_shared_obs, rand = null_pair$P_non_shared)

    dplyr::bind_rows(
      dplyr::mutate(stats_shared,    Metric = "P_shared",     .before = 1),
      dplyr::mutate(stats_nonshared, Metric = "P_non_shared", .before = 1)
    ) %>%
      dplyr::mutate(
        Usage       = usage,
        Community_1 = Community_1,
        Community_2 = Community_2,
        .before = 1
      )
  })
}

run_null_overlap_all_usages <- function(target_uses,
                                        results_by_usage,
                                        TPDs,
                                        B = 999,
                                        seed = 123,
                                        n_cores = NULL,
                                        reserve_cores = 2L,
                                        verbose = TRUE) {
  n_workers <- get_n_cores_minus2(n_cores = n_cores, reserve = reserve_cores)

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = n_workers)

  if (verbose) {
    message("Overlap null model | usages = ", length(target_uses),
            " | workers = ", n_workers, " | B per usage = ", B)
  }

  purrr::map_dfr(target_uses, function(u) {
    sampUnit_obs <- results_by_usage[[u]]$sampUnit
    if (is.null(sampUnit_obs)) return(NULL)

    usage_seed <- realm_seed_from_name(seed = seed, realm_name = u)

    res <- run_null_overlap_one_usage(
      usage_name   = u,
      sampUnit_obs = sampUnit_obs,
      TPDs         = TPDs,
      B            = B,
      seed         = usage_seed,
      verbose      = verbose
    )
    summarize_null_overlap(res)
  })
}

# --- PCA ----------------------------------------------------------------------

sanitize_name <- function(x) {
  x <- gsub("[/\\\\:*?\"<>|]", "_", x)
  x <- gsub("\\s+", "_", x)
  x
}

read_pca_eco <- function(ecoregion) {
  file_path <- file.path("output", paste0("pca_", sanitize_name(ecoregion), ".rds"))
  if (!file.exists(file_path)) return(NULL)
  readRDS(file_path)
}

flip_pc1 <- function(pca_obj) {
  if (!is.null(pca_obj$pca_object$scores) && ncol(pca_obj$pca_object$scores) >= 1) {
    pca_obj$pca_object$scores[, 1] <- -pca_obj$pca_object$scores[, 1]
  }
  if (!is.null(pca_obj$pca_object$loadings) && ncol(pca_obj$pca_object$loadings) >= 1) {
    pca_obj$pca_object$loadings[, 1] <- -pca_obj$pca_object$loadings[, 1]
  }
  if (!is.null(pca_obj$traits_scores) && "Comp.1" %in% names(pca_obj$traits_scores)) {
    pca_obj$traits_scores$Comp.1 <- -pca_obj$traits_scores$Comp.1
  }
  pca_obj
}

subset_pca_to_species <- function(pca_obj, species_keep) {
  species_keep <- intersect(species_keep, rownames(pca_obj$pca_object$scores))
  if (length(species_keep) == 0) return(NULL)

  pca_obj$traits_scaled <- pca_obj$traits_scaled[species_keep, , drop = FALSE]
  pca_obj$traits_scores <- pca_obj$traits_scores[species_keep, , drop = FALSE]
  pca_obj$uses <- pca_obj$uses[species_keep, , drop = FALSE]
  pca_obj$pca_object$scores <- pca_obj$pca_object$scores[species_keep, , drop = FALSE]
  pca_obj$pca_object$n.obs <- nrow(pca_obj$pca_object$scores)

  pca_obj
}

subset_pca_to_ecoregion <- function(pca_obj, ecoregion, eco_species_all) {
  eco_species <- eco_species_all %>%
    filter(Ecoregion == ecoregion) %>%
    pull(Species) %>%
    unique()

  subset_pca_to_species(pca_obj, eco_species)
}

create_pca_ecoregion <- function(ecoregion, pca_trait, fish_df) {
  species_in_ecoregion <- fish_df %>%
    filter(Ecoregion == ecoregion) %>%
    pull(Species)
  traits_scaled_eco <- pca_trait$traits_scaled[rownames(pca_trait$traits_scaled) %in% species_in_ecoregion, , drop = FALSE]
  traits_scores_eco <- pca_trait$traits_scores[rownames(pca_trait$traits_scores) %in% species_in_ecoregion, , drop = FALSE]
  uses_eco <- pca_trait$uses[rownames(pca_trait$uses) %in% species_in_ecoregion, , drop = FALSE]
  pca_scores_eco <- pca_trait$pca_object$scores[rownames(pca_trait$pca_object$scores) %in% species_in_ecoregion, , drop = FALSE]

  pca_eco <- list(
    traits_scaled = traits_scaled_eco,
    pca_object = list(
      sdev = pca_trait$pca_object$sdev,
      loadings = pca_trait$pca_object$loadings,
      center = pca_trait$pca_object$center,
      scale = pca_trait$pca_object$scale,
      n.obs = nrow(traits_scaled_eco),
      scores = pca_scores_eco,
      call = pca_trait$pca_object$call
    ),
    dimensions_used = pca_trait$dimensions_used,
    variance_explained = numeric(0),
    loadings = pca_trait$loadings,
    traits_scores = traits_scores_eco,
    uses = uses_eco
  )

  class(pca_eco$pca_object) <- "princomp"
  pca_eco
}

# --- Distribution tests -------------------------------------------------------

test_skew_kurt <- function(x, min_n = 20) {
  x <- x[is.finite(x)]
  n <- length(x)

  enough_n  <- n >= min_n
  has_var   <- n >= 2 && stats::sd(x) > 0
  can_run   <- n >= 8 && has_var

  reason <- if (!has_var) {
    "zero variance"
  } else if (n < 8) {
    "n < 8 (below hard minimum for agostino.test/anscombe.test)"
  } else if (!enough_n) {
    paste0("n < ", min_n, " (below recommended minimum for reliable inference)")
  } else {
    NA_character_
  }

  skewness_val <- NA_real_
  kurtosis_val <- NA_real_
  skew_p <- NA_real_
  kurt_p <- NA_real_

  if (can_run) {
    skewness_val <- moments::skewness(x)
    kurtosis_val <- moments::kurtosis(x) - 3
    skew_p <- tryCatch(moments::agostino.test(x)$p.value, error = function(e) NA_real_)
    kurt_p <- tryCatch(moments::anscombe.test(x)$p.value, error = function(e) NA_real_)
  }

  skew_shape <- dplyr::case_when(
    is.na(skew_p) ~ NA_character_,
    skew_p < 0.05 & skewness_val > 0 ~ "Right-tailed (positively skewed)",
    skew_p < 0.05 & skewness_val < 0 ~ "Left-tailed (negatively skewed)",
    TRUE ~ "Symmetric"
  )

  kurt_shape <- dplyr::case_when(
    is.na(kurt_p) ~ NA_character_,
    kurt_p < 0.05 & kurtosis_val > 0 ~ "Heavy-tailed (leptokurtic)",
    kurt_p < 0.05 & kurtosis_val < 0 ~ "Light-tailed (platykurtic)",
    TRUE ~ "Normal-tailed (mesokurtic)"
  )

  tibble(
    n = n,
    skewness = skewness_val,
    excess_kurtosis = kurtosis_val,
    agostino_p = skew_p,
    anscombe_p = kurt_p,
    skew_shape = skew_shape,
    kurt_shape = kurt_shape,
    valid_test = can_run & enough_n,
    caveat = reason
  )
}

fmt_p <- function(p) {
  dplyr::case_when(
    is.na(p)  ~ NA_character_,
    p < 0.001 ~ "< 0.001",
    TRUE      ~ formatC(p, format = "f", digits = 3)
  )
}

fmt_p_label <- function(p) {
  if (p < 0.001) {
    "P < 0.001"
  } else {
    sprintf("P == %s", format(round(p, 3), nsmall = 3))
  }
}

.kw_on_grp <- function(d) {
  d   <- d %>% filter(is.finite(score_plot))
  grp <- droplevels(factor(d$grp))
  k   <- nlevels(grp)
  n   <- length(grp)

  if (k < 2L || n < (k + 1L) || stats::sd(d$score_plot) == 0) {
    return(tibble(
      k = k, n = n, H = NA_real_, df = NA_real_,
      Pval = NA_real_, eta2_H = NA_real_
    ))
  }

  kt <- stats::kruskal.test(d$score_plot, grp)
  H  <- unname(kt$statistic)

  tibble(
    k      = k,
    n      = n,
    H      = H,
    df     = unname(kt$parameter),
    Pval   = kt$p.value,
    eta2_H = (H - k + 1) / (n - k)
  )
}

.pairwise_wilcox_on_grp <- function(d, min_n = 20) {
  d   <- d %>% filter(is.finite(score_plot))
  lev <- levels(droplevels(factor(d$grp)))
  if (length(lev) < 2L) return(tibble())

  purrr::map_dfr(utils::combn(lev, 2L, simplify = FALSE), function(pr) {
    x <- d$score_plot[d$grp == pr[1]]
    y <- d$score_plot[d$grp == pr[2]]

    out <- tibble(
      group1      = pr[1],
      group2      = pr[2],
      n1          = length(x),
      n2          = length(y),
      mean1       = if (length(x)) mean(x) else NA_real_,
      mean2       = if (length(y)) mean(y) else NA_real_,
      delta_mean  = if (length(x) && length(y)) mean(x) - mean(y) else NA_real_,
      Pval        = NA_real_,
      cliff_delta = NA_real_
    )

    if (length(x) < min_n || length(y) < min_n) return(out)

    wt <- suppressWarnings(stats::wilcox.test(x, y, exact = FALSE))
    W  <- unname(wt$statistic)

    out$Pval        <- wt$p.value
    out$cliff_delta <- 2 * W / (length(x) * length(y)) - 1
    out
  })
}

.cliff_label <- function(d) {
  a <- abs(d)
  dplyr::case_when(
    is.na(a)  ~ NA_character_,
    a < 0.147 ~ "negligible",
    a < 0.330 ~ "small",
    a < 0.474 ~ "medium",
    TRUE      ~ "large"
  )
}

# --- Funspace -----------------------------------------------------------------

build_funspace_for_plot_fast <- function(pca_sub, usage, PCs, n_divisions = 200,
                                         threshold = 0.999, min_used_species = 3) {
  if (is.null(pca_sub)) return(NULL)
  if (!usage %in% colnames(pca_sub$uses)) return(NULL)

  gv <- pca_sub$uses[[usage]]
  gv <- factor(ifelse(gv == 1, 1, 0), levels = c(0, 1))

  if (sum(gv == 1, na.rm = TRUE) < min_used_species) return(NULL)

  funspace(
    x = pca_sub$pca_object,
    group.vec = gv,
    PCs = PCs,
    n_divisions = n_divisions,
    threshold = threshold
  )
}

build_funspace_with_n <- function(pca_sub, usage, PCs, n_divisions = 200, threshold = 0.999) {
  if (is.null(pca_sub) || !usage %in% colnames(pca_sub$uses)) {
    return(list(fs = NULL, n_used = 0L))
  }

  gv <- pca_sub$uses[[usage]]
  gv <- factor(ifelse(gv == 1, 1, 0), levels = c(0, 1))
  n_used <- sum(gv == "1", na.rm = TRUE)

  if (n_used < 2) return(list(fs = NULL, n_used = n_used))

  fs_obj <- tryCatch(
    funspace(
      x = pca_sub$pca_object,
      group.vec = gv,
      PCs = PCs,
      n_divisions = n_divisions,
      threshold = threshold
    ),
    error = function(e) NULL
  )

  list(fs = fs_obj, n_used = n_used)
}

build_funspace_from_points <- function(coords, trait_ranges, PCs = c(1, 2),
                                       n_divisions = 200, threshold = 0.999, min_n = 5) {
  if (is.null(coords) || nrow(coords) < min_n) return(NULL)
  tryCatch(
    funspace(
      x = coords,
      PCs = PCs,
      n_divisions = n_divisions,
      threshold = threshold,
      trait_ranges = trait_ranges
    ),
    error = function(e) NULL
  )
}

extract_contour_df <- function(fs_obj, quant_level = 0.95) {
  if (is.null(fs_obj)) return(NULL)

  grid <- fs_obj$parameters$evaluation_grid
  x_seq <- sort(unique(grid[, 1]))
  y_seq <- sort(unique(grid[, 2]))
  z <- fs_obj$groups[["1"]]$images$noThreshold.quantiles
  if (is.null(z)) return(NULL)

  cl <- grDevices::contourLines(x = x_seq, y = y_seq, z = z, levels = quant_level)
  if (length(cl) == 0) return(NULL)

  purrr::imap_dfr(cl, function(ln, i) {
    tibble(piece = i, x = ln$x, y = ln$y)
  })
}

cells_to_pc_coords <- function(cell_idx, evaluation_grid, pc_cols = c("Comp.1", "Comp.2")) {
  if (length(cell_idx) == 0) return(NULL)
  coords <- evaluation_grid[cell_idx, pc_cols, drop = FALSE]
  colnames(coords) <- c("PC1", "PC2")
  as.matrix(coords)
}

get_global_limits_from_pca_trait <- function(
    pca_trait, PCs,
    pad_frac = 0.06,
    center_x0 = TRUE,
    center_y0 = FALSE
) {
  sc <- pca_trait$pca_object$scores
  x <- sc[, PCs[1]]
  y <- sc[, PCs[2]]

  rx <- range(x, finite = TRUE)
  ry <- range(y, finite = TRUE)

  dx <- diff(rx); if (!is.finite(dx) || dx == 0) dx <- 1
  dy <- diff(ry); if (!is.finite(dy) || dy == 0) dy <- 1

  rx <- rx + c(-1, 1) * dx * pad_frac
  ry <- ry + c(-1, 1) * dy * pad_frac

  if (center_x0) {
    Mx <- max(abs(rx), finite = TRUE)
    rx <- c(-Mx, Mx)
  }
  if (center_y0) {
    My <- max(abs(ry), finite = TRUE)
    ry <- c(-My, My)
  }

  list(xlim = rx, ylim = ry)
}

make_square_limits <- function(lims, center_x0 = TRUE) {
  dx <- diff(lims$xlim)
  dy <- diff(lims$ylim)
  M  <- max(dx, dy)

  cx <- if (center_x0) 0 else mean(lims$xlim)
  cy <- mean(lims$ylim)

  lims$xlim <- cx + c(-0.5, 0.5) * M
  lims$ylim <- cy + c(-0.5, 0.5) * M
  lims
}

get_pretty_ticks <- function(lims, n = 5) {
  list(
    x = pretty(lims$xlim, n = n),
    y = pretty(lims$ylim, n = n)
  )
}

get_shared_limits <- function(contours_all, pc_set_name, pad_frac = 0.05) {
  dat <- contours_all %>% filter(PCset == pc_set_name)

  rx <- range(dat$x, finite = TRUE)
  ry <- range(dat$y, finite = TRUE)

  dx <- diff(rx); if (!is.finite(dx) || dx == 0) dx <- 1
  dy <- diff(ry); if (!is.finite(dy) || dy == 0) dy <- 1

  list(
    xlim = rx + c(-1, 1) * dx * pad_frac,
    ylim = ry + c(-1, 1) * dy * pad_frac
  )
}

plot_one_usage_global_axes <- function(fs_obj, title_txt, lims, ticks, show_axes = FALSE,
                                       colors, pnt_col,
                                       quant_plot = TRUE, quant_col = "grey20", quant_lwd = 1,
                                       pnt = TRUE, pnt_pch = 19, pnt_cex = 0.2,
                                       global_contour_col = "grey40",
                                       global_contour_lwd = 0.6,
                                       global_contour_lty = 2) {
  if (is.null(fs_obj)) {
    graphics::plot.new()
    if (nzchar(title_txt)) graphics::title(main = title_txt, cex.main = 0.7)
    return(invisible(NULL))
  }

  plot(
    fs_obj,
    type = "groups",
    which.group = "1",
    quant.plot = quant_plot,
    quant.col = quant_col,
    quant.lwd = quant_lwd,
    colors = colors,
    ncolors = 250,
    pnt = pnt,
    pnt.pch = pnt_pch,
    pnt.cex = pnt_cex,
    pnt.col = pnt_col,
    arrows = FALSE,
    axis.title = FALSE,
    globalContour = TRUE,
    globalContour.lwd = global_contour_lwd,
    globalContour.lty = global_contour_lty,
    globalContour.col = global_contour_col,
    xlim = lims$xlim,
    ylim = lims$ylim,
    asp = 1
  )

  if (nzchar(title_txt)) graphics::title(main = title_txt, cex.main = 0.7)

  graphics::axis(1, at = ticks$x, labels = if (show_axes) TRUE else FALSE, tick = TRUE)
  graphics::axis(2, at = ticks$y, labels = if (show_axes) TRUE else FALSE, tick = TRUE)
}

draw_funspace_group_custom <- function(obj, which.group = "1",
                                       pal, xlim, ylim,
                                       draw_points = TRUE,
                                       pnt.col = rgb(0, 0, 0, 0.01),
                                       globalContour = TRUE,
                                       globalContour.quant = NULL,
                                       globalContour.lty = 3,
                                       globalContour.col = "black",
                                       globalContour.lwd = 1,
                                       quant.plot = TRUE,
                                       quant = NULL,
                                       quant.lty = 1,
                                       quant.col = "grey30",
                                       quant.lwd = 1.2,
                                       quant.labels = FALSE,
                                       asp = 1) {
  grid <- obj$parameters$evaluation_grid
  im   <- obj$groups[[which.group]]$images$TPD.quantiles
  imNo <- obj$groups[[which.group]]$images$noThreshold.quantiles
  thrs <- obj$parameters$threshold
  if (is.null(globalContour.quant)) globalContour.quant <- thrs

  pal_rev <- rev(pal)
  ncolors <- length(pal_rev)
  lo <- max(1, round(1 + (min(im, na.rm = TRUE)) * ncolors / thrs))
  hi <- min(ncolors, round((max(im, na.rm = TRUE)) * ncolors / thrs))
  pal_ex <- pal_rev[lo:hi]

  x_seq <- unique(grid[, 1])
  y_seq <- unique(grid[, 2])

  image(x = x_seq, y = y_seq, z = im,
        col = pal_ex, xaxs = "i", yaxs = "i",
        xlab = "", ylab = "", axes = FALSE, main = "",
        xlim = xlim, ylim = ylim, asp = asp)
  box()

  if (globalContour && !is.null(obj$global$images$noThreshold.quantiles)) {
    contour(x = x_seq, y = y_seq, z = obj$global$images$noThreshold.quantiles,
            levels = globalContour.quant, lwd = globalContour.lwd,
            lty = globalContour.lty, col = globalContour.col,
            drawlabels = FALSE, add = TRUE)
  }

  if (quant.plot) {
    if (is.null(quant)) quant <- c(min(thrs, 0.99), 0.5, 0.25)
    contour(x = x_seq, y = y_seq, z = imNo,
            levels = quant, lwd = quant.lwd, lty = quant.lty,
            col = quant.col, drawlabels = quant.labels, add = TRUE)
  }

  if (draw_points) {
    pts_idx <- which(obj$parameters$group.vec == which.group)
    if (length(pts_idx)) {
      points(obj$parameters$pcs[pts_idx, 1:2], pch = 19, cex = 0.5, col = pnt.col)
    }
  }

  invisible(NULL)
}

draw_unique_funspace_panel <- function(fs_unique, fs_full, points_xy, point_col,
                                       xlim, ylim, pal, ncolors = 250,
                                       quant_level = 0.95,
                                       contour_col = "grey30", contour_lwd = 0.7,
                                       contour_lty = 2,
                                       pnt_cex = 0.35, pnt_alpha = 0.55) {
  if (is.null(fs_unique)) {
    graphics::plot.new()
    return(invisible(NULL))
  }

  tryCatch({
    grid <- fs_unique$parameters$evaluation_grid
    x_seq <- sort(unique(grid[, 1]))
    y_seq <- sort(unique(grid[, 2]))
    im   <- fs_unique$global$images$TPD.quantiles
    thrs <- fs_unique$parameters$threshold

    pal_full <- grDevices::colorRampPalette(pal)(ncolors)
    pal_rev  <- rev(pal_full)
    lo <- max(1, round(1 + (min(im, na.rm = TRUE)) * ncolors / thrs))
    hi <- min(ncolors, round((max(im, na.rm = TRUE)) * ncolors / thrs))
    pal_ex <- pal_rev[lo:hi]

    image(
      x = x_seq, y = y_seq, z = im, col = pal_ex,
      xaxs = "i", yaxs = "i", xlab = "", ylab = "", axes = FALSE, main = "",
      xlim = xlim, ylim = ylim, asp = 1
    )
    box(col = "grey55")

    if (!is.null(fs_full)) {
      grid_f <- fs_full$parameters$evaluation_grid
      xf <- sort(unique(grid_f[, 1]))
      yf <- sort(unique(grid_f[, 2]))
      zf <- fs_full$global$images$noThreshold.quantiles
      contour(
        x = xf, y = yf, z = zf, levels = quant_level,
        lwd = contour_lwd, lty = contour_lty,
        col = contour_col, drawlabels = FALSE, add = TRUE
      )
    }

    if (!is.null(points_xy) && nrow(points_xy) > 0) {
      graphics::points(
        points_xy, pch = 19, cex = pnt_cex,
        col = grDevices::adjustcolor(point_col, alpha.f = pnt_alpha)
      )
    }
  }, error = function(e) {
    graphics::plot.new()
    graphics::title(sub = "plot failed", cex.sub = 0.6, col.sub = "grey50")
  })

  invisible(NULL)
}

draw_unique_cells_grid <- function(fs_store, realm_order, usage_order, palette,
                                   lims, ticks, pal) {
  nR <- length(realm_order)
  nC <- length(usage_order)
  lay <- matrix(seq_len(nR * nC), nrow = nR, ncol = nC, byrow = TRUE)

  graphics::layout(lay, widths = rep(1, nC), heights = rep(1, nR))

  for (r in seq_along(realm_order)) {
    realm <- realm_order[r]

    for (c in seq_along(usage_order)) {
      u <- usage_order[c]
      entry <- fs_store[[u]][[realm]]

      draw_unique_funspace_panel(
        fs_unique = if (is.null(entry)) NULL else entry$fs_unique,
        fs_full   = if (is.null(entry)) NULL else entry$fs_full,
        points_xy = if (is.null(entry)) NULL else entry$points_xy,
        point_col = palette[[realm]],
        xlim = lims$xlim, ylim = lims$ylim,
        pal = pal
      )

      if (r == 1) graphics::title(main = u, cex.main = 0.85)
      if (c == 1) {
        graphics::mtext(realm, side = 2, line = 1.4, las = 0, cex = 0.7,
                        col = palette[[realm]], font = 2)
      }
      if (r == nR && c == 1) {
        graphics::axis(1, at = ticks$x, cex.axis = 0.6, tick = TRUE)
        graphics::axis(2, at = ticks$y, cex.axis = 0.6, tick = TRUE)
      }
    }
  }

  graphics::mtext("PC1", side = 1, outer = TRUE, line = 0.6, cex = 0.95)
  graphics::mtext("PC2", side = 2, outer = TRUE, line = 0.6, cex = 0.95)
}

draw_all_realms_funspace <- function(pca_trait, eco_species_all, ecoregions, usage_cols,
                                     PCs, lims, ticks, colors, pnt_col, fs_args = list()) {
  nR <- length(ecoregions)
  nC <- length(usage_cols)
  lay <- matrix(seq_len(nR * nC), nrow = nR, ncol = nC, byrow = TRUE)

  graphics::layout(lay, widths = rep(1, nC), heights = rep(1, nR))

  for (r in seq_along(ecoregions)) {
    eco <- ecoregions[r]
    pca_eco <- read_pca_eco(eco)

    if (is.null(pca_eco)) {
      for (c in seq_along(usage_cols)) {
        graphics::plot.new()
        if (r == 1) graphics::title(main = usage_cols[c], cex.main = 0.7)
        if (c == 1) graphics::mtext(eco, side = 2, line = 1.2, las = 1, cex = 0.6)
      }
      next
    }

    pca_eco <- flip_pc1(pca_eco)
    pca_sub <- subset_pca_to_ecoregion(pca_eco, eco, eco_species_all)

    fs_list <- vector("list", length(usage_cols))
    names(fs_list) <- usage_cols
    for (u in usage_cols) {
      fs_list[[u]] <- tryCatch(
        do.call(build_funspace_for_plot_fast, c(list(pca_sub = pca_sub, usage = u, PCs = PCs), fs_args)),
        error = function(e) NULL
      )
    }

    for (c in seq_along(usage_cols)) {
      u <- usage_cols[c]

      plot_one_usage_global_axes(
        fs_obj = fs_list[[u]],
        title_txt = if (r == 1) u else "",
        lims = lims,
        ticks = ticks,
        show_axes = (r == nR && c == 1),
        colors = colors,
        pnt_col = pnt_col
      )

      if (c == 1) {
        graphics::mtext(eco, side = 2, line = 2, las = 1, cex = 0.65)
      }
    }
  }

  graphics::mtext("ALL ecoregions", side = 3, outer = TRUE, line = 0.4, cex = 1.1, font = 2)
  graphics::mtext(paste0("PC ", PCs[1]), side = 1, outer = TRUE, line = 0.6, cex = 0.95)
  graphics::mtext(paste0("PC ", PCs[2]), side = 2, outer = TRUE, line = 0.6, cex = 0.95)
}

# --- Figures: PC score distribution -------------------------------------------

make_ridges <- function(df_long_in, world_long_in, axis_levels, realm_levels,
                        use_order, palette, world_y_offset = 0.5, base_size = 12,
                        ridge_linewidth = 0.5, world_linewidth = 0.5,
                        core_bands = NULL, band_fill = "grey80", band_alpha = 0.6) {
  band_layer <- if (!is.null(core_bands)) {
    geom_rect(
      data = core_bands %>%
        mutate(use = factor(use, levels = use_order), axis = factor(axis, levels = axis_levels)),
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      inherit.aes = FALSE, fill = band_fill, alpha = band_alpha
    )
  }

  df_ridges <- df_long_in %>%
    mutate(
      realm = factor(as.character(realm), levels = realm_levels),
      use = factor(use, levels = use_order),
      axis = factor(axis, levels = axis_levels)
    )

  world_ridges <- world_long_in %>%
    mutate(
      realm = factor("World", levels = realm_levels),
      use = factor(use, levels = use_order),
      axis = factor(axis, levels = axis_levels),
      y_num = length(realm_levels) + world_y_offset
    )

  ggplot() +
    band_layer +
    ggridges::geom_density_ridges(
      data = df_ridges,
      aes(x = score_plot, y = fct_rev(realm), fill = realm),
      alpha = 0.90,
      scale = 1.8,
      rel_min_height = 0.01,
      color = "white",
      linewidth = ridge_linewidth
    ) +
    ggridges::geom_density_ridges(
      data = world_ridges,
      aes(x = score_plot, y = y_num),
      fill = NA,
      color = "grey55",
      linetype = "dashed",
      scale = 1.8,
      rel_min_height = 0.01,
      linewidth = world_linewidth
    ) +
    facet_grid(axis ~ use, scales = "fixed") +
    scale_fill_manual(values = palette, drop = FALSE) +
    scale_y_discrete(
      labels = function(x) ifelse(x == "World", "", x),
      expand = expansion(add = c(0.6, 1.4))
    ) +
    labs(x = "PC score", y = NULL) +
    theme_minimal(base_size = base_size) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      strip.text = element_text(face = "bold"),
      panel.spacing = unit(0.9, "lines")
    )
}

make_p3_panel <- function(axis_lvl, show_use_strip, show_x_axis,
                          plot_df, world_means, direction_df, palette) {
  p <- ggplot(
    plot_df %>% filter(axis == axis_lvl),
    aes(x = mean, y = realm, color = realm)
  ) +
    geom_vline(xintercept = 0, color = "grey85", linewidth = 0.3) +
    geom_vline(
      data = world_means %>% filter(axis == axis_lvl),
      aes(xintercept = world_mean),
      linetype = "dashed",
      color = "grey40",
      linewidth = 0.5
    ) +
    geom_linerange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.7) +
    geom_point(aes(fill = point_fill), shape = 21, size = 2.2, stroke = 0.8) +
    geom_point(
      data = direction_df %>% filter(axis == axis_lvl),
      aes(shape = tri_shape),
      position = position_nudge(y = 0.32),
      size = 1.6,
      fill = "black",
      color = "black",
      show.legend = FALSE
    ) +
    scale_shape_identity() +
    facet_grid(axis ~ use, scales = "fixed") +
    scale_color_manual(values = palette, drop = FALSE) +
    scale_fill_manual(values = palette, na.value = "white", drop = FALSE, guide = "none") +
    labs(x = if (show_x_axis) "Mean PC score (95% CI)" else NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold"),
      panel.spacing = unit(0.9, "lines")
    )

  if (!show_use_strip) p <- p + theme(strip.text.x = element_blank())
  if (!show_x_axis)    p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

  p
}

make_p3_group <- function(axes_subset, plot_df, world_means, direction_df, palette) {
  purrr::map(
    axes_subset,
    ~ make_p3_panel(
      .x,
      show_use_strip = .x == axes_subset[1],
      show_x_axis    = .x == axes_subset[length(axes_subset)],
      plot_df        = plot_df,
      world_means    = world_means,
      direction_df   = direction_df,
      palette        = palette
    )
  ) %>%
    patchwork::wrap_plots(ncol = 1) +
    patchwork::plot_annotation(
      caption = "Filled point = different from the null model (P > 0.975 or P < 0.025); ▲ higher / ▼ lower than expected.",
      theme = theme(plot.caption = element_text(size = 9, color = "grey40", hjust = 0))
    )
}

# --- Figures: funspace contours -----------------------------------------------

plot_contours_overlap <- function(contours_all, pc_set_name, PCs, usage_levels,
                                  eco_levels, palette, low_n_threshold = 10,
                                  fill_alpha = 0.10, line_alpha = 0.60, linewidth = 0.7) {
  dat <- contours_all %>%
    filter(PCset == pc_set_name) %>%
    mutate(
      Usage = factor(Usage, levels = usage_levels),
      Ecoregion = factor(Ecoregion, levels = eco_levels),
      low_n_label = if_else(low_n_flag, paste0("Low n (< ", low_n_threshold, ")"), "n ≥ 10"),
      low_n_label = factor(low_n_label, levels = c("n ≥ 10", paste0("Low n (< ", low_n_threshold, ")")))
    )

  ggplot(dat, aes(x = x, y = y, group = interaction(Ecoregion, piece))) +
    geom_polygon(
      aes(fill = Ecoregion, colour = Ecoregion, linetype = low_n_label),
      alpha = fill_alpha,
      linewidth = linewidth
    ) +
    scale_fill_manual(values = palette, name = "Realm") +
    scale_colour_manual(values = palette, name = "Realm") +
    scale_alpha_manual(values = c(line_alpha, line_alpha * 0.6), guide = "none") +
    scale_linetype_manual(values = c("solid", "22"), name = NULL) +
    facet_wrap(~ Usage, nrow = 1) +
    coord_equal() +
    labs(title = "", x = paste0("PC", PCs[1]), y = paste0("PC", PCs[2])) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      strip.text = element_text(face = "bold", size = 11),
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 12)
    )
}

plot_usage_contours <- function(contours_all, usage_name, pc_set_name, PCs, lims,
                                eco_levels, palette, low_n_threshold = 10,
                                fill_alpha = 0.10, line_alpha = 0.60, linewidth = 0.7) {
  dat <- contours_all %>%
    filter(PCset == pc_set_name, Usage == usage_name) %>%
    mutate(
      Ecoregion = factor(Ecoregion, levels = eco_levels),
      low_n_label = if_else(low_n_flag, paste0("Low n (< ", low_n_threshold, ")"), "n ≥ 10"),
      low_n_label = factor(low_n_label, levels = c("n ≥ 10", paste0("Low n (< ", low_n_threshold, ")")))
    )

  if (nrow(dat) == 0) return(NULL)

  ggplot(dat, aes(x = x, y = y, group = interaction(Ecoregion, piece))) +
    geom_polygon(
      aes(fill = Ecoregion, colour = Ecoregion, linetype = low_n_label),
      alpha = fill_alpha,
      linewidth = linewidth
    ) +
    scale_fill_manual(values = palette, name = "Realm", drop = FALSE) +
    scale_colour_manual(values = palette, name = "Realm", drop = FALSE) +
    scale_alpha_manual(values = c(line_alpha, line_alpha * 0.6), guide = "none") +
    scale_linetype_manual(values = c("solid", "22"), name = NULL, drop = FALSE) +
    coord_equal(xlim = lims$xlim, ylim = lims$ylim) +
    labs(x = paste0("PC", PCs[1]), y = paste0("PC", PCs[2])) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      legend.position = "none"
    )
}

# --- Figures: morphospace composite -------------------------------------------

measure_panel_area <- function(plot, width_mm, height_mm) {
  grDevices::pdf(NULL, width = width_mm / 25.4, height = height_mm / 25.4)
  on.exit(grDevices::dev.off(), add = TRUE)

  gt  <- patchwork::patchworkGrob(plot)
  col <- gt$layout$l[gt$layout$name == "panel-area"][1]
  w   <- grid::convertWidth(gt$widths, "mm", valueOnly = TRUE)

  list(
    left_mm  = sum(w[seq_len(col - 1)]),
    width_mm = width_mm - sum(w[-col])
  )
}

plot_morphospace_row <- function(contours_all, pc_set_name, usage_levels, eco_levels, palette,
                                 xlim, ylim, pos, style, trait_labels, label_x) {
  per_use <- function(df, uses = usage_levels) {
    tidyr::expand_grid(Usage = factor(uses, levels = usage_levels), df)
  }

  dat <- contours_all %>%
    filter(PCset == pc_set_name) %>%
    mutate(
      Usage     = factor(Usage, levels = usage_levels),
      Ecoregion = factor(Ecoregion, levels = eco_levels),
      low_n     = factor(low_n_flag, levels = c(FALSE, TRUE))
    )

  titles  <- tibble(Usage = factor(usage_levels, levels = usage_levels), label = usage_levels)
  y_ticks <- per_use(tibble(y = pos$y_ticks, label = formatC(pos$y_ticks, format = "f", digits = 1)))
  x_ticks <- per_use(tibble(x = pos$x_ticks, label = as.character(pos$x_ticks)))
  x_title <- per_use(tibble(label = "PC1"))
  y_title <- per_use(tibble(label = "PC2"), usage_levels[-1])

  trait_use <- factor(usage_levels[1], levels = usage_levels)

  arrow_path <- tibble(
    Usage = trait_use,
    x = c(pos$axis_x, pos$axis_x, pos$arrow_x_end),
    y = c(pos$arrow_y_end, pos$axis_y, pos$axis_y)
  )

  trait_text <- tibble(
    Usage = trait_use,
    x     = c(label_x, label_x, pos$axis_x, pos$right_label_x),
    y     = c(pos$top_label_y, pos$axis_y, pos$axis_y - pos$label_gap, pos$axis_y - pos$label_gap),
    vjust = c(0, 0, 1, 1),
    label = unlist(trait_labels[c("top", "bottom", "left", "right")], use.names = FALSE)
  )

  ggplot() +
    geom_polygon(
      data = dat,
      aes(x = x, y = y, group = interaction(Ecoregion, piece),
          fill = Ecoregion, colour = Ecoregion, linetype = low_n),
      alpha = style$fill_alpha,
      linewidth = style$contour_linewidth
    ) +
    geom_path(
      data = arrow_path,
      aes(x = x, y = y),
      colour = style$arrow_col,
      linewidth = style$arrow_linewidth,
      linejoin = "mitre",
      arrow = grid::arrow(angle = 40, length = unit(style$arrow_head_mm, "mm"),
                          ends = "both", type = "open")
    ) +
    geom_text(data = titles, aes(x = pos$title_x, y = pos$title_y, label = label),
              hjust = 0, fontface = "bold", size = style$title_pt / .pt) +
    geom_text(data = y_ticks, aes(x = pos$y_tick_x, y = y, label = label),
              hjust = 1, size = style$tick_pt / .pt, colour = style$tick_col) +
    geom_text(data = x_ticks, aes(x = x, y = pos$x_tick_y, label = label),
              size = style$tick_pt / .pt, colour = style$tick_col) +
    geom_text(data = x_title, aes(x = pos$x_title_x, y = pos$x_title_y, label = label),
              size = style$tick_pt / .pt, colour = style$tick_col) +
    geom_text(data = y_title, aes(x = pos$axis_x, y = 0, label = label),
              angle = 90, size = style$tick_pt / .pt, colour = style$tick_col) +
    geom_text(data = trait_text, aes(x = x, y = y, label = label, vjust = vjust),
              hjust = 0, lineheight = 0.95, size = style$label_pt / .pt, colour = style$label_col) +
    scale_fill_manual(values = palette, drop = FALSE) +
    scale_colour_manual(values = palette, drop = FALSE) +
    scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "22"), drop = FALSE) +
    facet_wrap(~ Usage, nrow = 1, drop = FALSE) +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE, clip = "off") +
    theme_void() +
    theme(
      legend.position = "none",
      strip.text = element_blank()
    )
}

# --- Figures: morphospace core ------------------------------------------------

polygons_only <- function(geom) {
  if (length(geom) == 0 || all(sf::st_is_empty(geom))) {
    return(sf::st_sfc(sf::st_multipolygon()))
  }
  if (any(sf::st_geometry_type(geom) == "GEOMETRYCOLLECTION")) {
    geom <- sf::st_collection_extract(geom, "POLYGON")
  }
  sf::st_union(geom)
}

contours_to_sf <- function(ctr_df) {
  rings <- split(ctr_df[, c("x", "y")], ctr_df$piece) %>%
    purrr::map(function(p) {
      xy <- as.matrix(p)
      if (!identical(xy[1, ], xy[nrow(xy), ])) xy <- rbind(xy, xy[1, ])
      if (nrow(xy) < 4) return(NULL)
      sf::st_make_valid(sf::st_sfc(sf::st_polygon(list(xy))))
    }) %>%
    purrr::compact()

  if (length(rings) == 0) return(NULL)

  # Nested contour pieces are holes: even-odd fill via symmetric difference
  polygons_only(sf::st_make_valid(Reduce(sf::st_sym_difference, rings)))
}

sfc_to_polygon_df <- function(geom) {
  if (length(geom) == 0 || all(sf::st_is_empty(geom))) {
    return(tibble(x = numeric(), y = numeric(), poly = numeric(), ring = numeric()))
  }
  xy <- sf::st_coordinates(sf::st_cast(geom, "MULTIPOLYGON"))
  tibble(x = xy[, "X"], y = xy[, "Y"], poly = xy[, "L2"], ring = xy[, "L1"])
}

compute_morphospace_core <- function(contours_all, pc_set_name, usage_levels, realm_levels) {
  dat <- contours_all %>% filter(PCset == pc_set_name, Ecoregion %in% realm_levels)

  per_use <- purrr::map(usage_levels, function(u) {
    d_u <- dat %>% filter(Usage == u)

    realm_geom <- purrr::map(realm_levels, ~ {
      d_r <- d_u %>% filter(Ecoregion == .x)
      if (nrow(d_r) == 0) NULL else contours_to_sf(d_r)
    })
    names(realm_geom) <- realm_levels
    realm_geom <- purrr::compact(realm_geom)

    if (length(realm_geom) < length(realm_levels)) {
      warning(u, ": no contour for ",
              paste(setdiff(realm_levels, names(realm_geom)), collapse = ", "),
              "; core computed on the remaining realms", call. = FALSE)
    }

    core      <- polygons_only(Reduce(sf::st_intersection, realm_geom))
    union_all <- polygons_only(Reduce(sf::st_union, realm_geom))
    non_core  <- purrr::map(realm_geom, ~ polygons_only(sf::st_difference(.x, core)))

    area_core  <- as.numeric(sf::st_area(core))
    area_union <- as.numeric(sf::st_area(union_all))

    realm_tbl <- tibble(
      Usage         = u,
      Realm         = names(realm_geom),
      area_realm    = purrr::map_dbl(realm_geom, ~ as.numeric(sf::st_area(.x))),
      area_non_core = purrr::map_dbl(non_core, ~ as.numeric(sf::st_area(.x)))
    ) %>%
      left_join(distinct(d_u, Realm = Ecoregion, n_used), by = "Realm") %>%
      mutate(pct_realm_in_core = 100 * area_core / area_realm)

    list(
      use = tibble(
        Usage      = u,
        n_realms   = length(realm_geom),
        area_core  = area_core,
        area_union = area_union,
        pct_core   = 100 * area_core / area_union
      ),
      realm    = realm_tbl,
      core     = sfc_to_polygon_df(core) %>% mutate(Usage = u),
      non_core = purrr::imap_dfr(non_core, ~ sfc_to_polygon_df(.x) %>% mutate(Realm = .y)) %>%
        mutate(Usage = u),
      core_sf  = core
    )
  })

  out <- purrr::map(c(use = "use", realm = "realm", core = "core", non_core = "non_core"),
                    ~ bind_rows(purrr::map(per_use, .x)))
  out$core_sf <- setNames(purrr::map(per_use, "core_sf"), usage_levels)
  out
}

# Core area (% of the union) from one contour data frame per realm; NA if a contour is missing
core_pct_from_contours <- function(ctr_list) {
  if (any(vapply(ctr_list, is.null, logical(1)))) return(NA_real_)
  geoms <- purrr::map(ctr_list, contours_to_sf)
  if (any(vapply(geoms, is.null, logical(1)))) return(NA_real_)

  core      <- polygons_only(Reduce(sf::st_intersection, geoms))
  union_all <- polygons_only(Reduce(sf::st_union, geoms))
  100 * as.numeric(sf::st_area(core)) / as.numeric(sf::st_area(union_all))
}

# 95% contour of n_draw species drawn at random among all species of pca_sub (used or not)
random_realm_contour <- function(pca_sub, n_draw, PCs, n_divisions = 200,
                                 threshold = 0.999, quant_level = 0.95) {
  sp <- rownames(pca_sub$pca_object$scores)
  pca_sub$uses <- data.frame(random = as.integer(sp %in% sample(sp, n_draw)), row.names = sp)
  built <- build_funspace_with_n(pca_sub, "random", PCs, n_divisions, threshold)
  extract_contour_df(built$fs, quant_level)
}

# pca_realm: one PCA object per realm (all native species);
# n_used: one named vector per use (n used species per realm)
run_null_core <- function(pca_realm, n_used, PCs, B = 999, seed = 123,
                          n_divisions = 200, threshold = 0.999, quant_level = 0.95,
                          n_cores = NULL, reserve_cores = 2L) {
  n_workers <- get_n_cores_minus2(n_cores = n_cores, reserve = reserve_cores)

  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::multisession, workers = n_workers)

  purrr::imap_dfr(n_used, function(n_r, u) {
    message("Core null model | ", u, " | workers = ", n_workers, " | B = ", B)

    null_vals <- furrr::future_map_dbl(seq_len(B), function(b) {
      ctr_list <- purrr::map(names(n_r), ~ random_realm_contour(
        pca_realm[[.x]], n_r[[.x]], PCs, n_divisions, threshold, quant_level
      ))
      core_pct_from_contours(ctr_list)
    }, .options = furrr::furrr_options(seed = realm_seed_from_name(seed, u)))

    tibble::tibble(Usage = u, null_vals = list(null_vals))
  })
}

flag_in_core <- function(points_df, core_sf) {
  # points_df: one row per Usage x point (x, y); in_core = inside the core of its use
  purrr::map_dfr(names(core_sf), function(u) {
    d_u <- points_df %>% filter(Usage == u)
    if (nrow(d_u) == 0) return(d_u %>% mutate(in_core = logical()))
    pts <- sf::st_as_sf(d_u, coords = c("x", "y"), remove = FALSE)
    d_u %>% mutate(in_core = lengths(sf::st_intersects(pts, core_sf[[u]])) > 0)
  })
}

# --- TPD core -----------------------------------------------------------------

# Species TPD cells on the 4D grid (c4) and projected on PC1 x PC2 (c2)
tpd_species_cells <- function(tpd_trait) {
  n_div <- length(unique(tpd_trait$data$evaluation_grid[, 1]))
  lapply(tpd_trait$TPDs, function(m) {
    i <- m[, "notZeroIndex"]
    list(
      c4 = i,
      c2 = ((i - 1) %% n_div) + n_div * (((i - 1) %/% n_div) %% n_div) + 1,
      p  = m[, "notZeroProb"]
    )
  })
}

# Smallest set of cells holding a share q of the probability
tpd_hdr_cells <- function(p, cells, q) {
  o  <- order(p, decreasing = TRUE)
  cs <- cumsum(p[o]) / sum(p)
  cells[o[seq_len(which(cs >= q - 1e-12)[1])]]
}

# TPDc of a species set (equal weights) -> quantile cells, named "<space> <quant>"
tpd_realm_hdr <- function(species, sp_cells, quants) {
  x <- sp_cells[species]
  p <- unlist(lapply(x, `[[`, "p"), use.names = FALSE)

  out <- list()
  for (space in c("c4", "c2")) {
    agg <- rowsum(p, unlist(lapply(x, `[[`, space), use.names = FALSE), reorder = FALSE)
    for (qn in names(quants)) {
      out[[paste(space, qn)]] <- tpd_hdr_cells(agg[, 1], as.integer(rownames(agg)), quants[[qn]])
    }
  }
  out
}

# Core (% of the union) from one tpd_realm_hdr() output per realm
tpd_core_pct <- function(hdr_list) {
  keys <- names(hdr_list[[1]])
  vapply(keys, function(k) {
    s <- lapply(hdr_list, `[[`, k)
    100 * length(Reduce(intersect, s)) / length(unique(unlist(s)))
  }, numeric(1))
}

# Null model in the global pool of the use (as the overlap null model): the
# species TPDs are permuted among the species used worldwide for the use, the
# species x realm table of the use being fixed. Richness of each realm and the
# number of species shared by any set of realms are kept.
# used: one list per use, each a named list (realm) of used species
run_null_core_tpd <- function(used, sp_cells, quants, B = 999, seed = 123) {
  purrr::imap(used, function(sp_r, u) {
    pool <- unique(unlist(sp_r, use.names = FALSE))
    message("TPD core null model | ", u, " | pool = ", length(pool), " species | B = ", B)
    set.seed(realm_seed_from_name(seed, u))
    t(replicate(B, {
      swap <- setNames(sample(pool), pool)
      tpd_core_pct(lapply(sp_r, function(s) tpd_realm_hdr(unname(swap[s]), sp_cells, quants)))
    }))
  })
}

plot_morphospace_core <- function(core_obj, usage_name, palette, lims, style) {
  non_core <- core_obj$non_core %>%
    filter(Usage == usage_name) %>%
    mutate(Realm = factor(Realm, levels = names(palette)))
  core <- core_obj$core %>% filter(Usage == usage_name)

  ggplot() +
    geom_polygon(
      data = non_core,
      aes(x = x, y = y, group = interaction(Realm, poly), subgroup = ring,
          fill = Realm, colour = Realm),
      alpha = style$non_core_alpha,
      linewidth = style$non_core_linewidth
    ) +
    geom_polygon(
      data = core,
      aes(x = x, y = y, group = poly, subgroup = ring),
      fill = style$core_fill,
      colour = style$core_col,
      linewidth = style$core_linewidth
    ) +
    scale_fill_manual(values = palette, drop = FALSE) +
    scale_colour_manual(values = scales::alpha(palette, style$non_core_line_alpha), drop = FALSE) +
    coord_equal(xlim = lims$xlim, ylim = lims$ylim, expand = FALSE, clip = "off")
}

core_axis_intervals <- function(core_df, axis_names = c(x = "PC1", y = "PC2")) {
  # Projection of each core piece on each axis, overlapping intervals merged
  merge_intervals <- function(lo, hi) {
    o   <- order(lo)
    lo  <- lo[o]
    hi  <- hi[o]
    grp <- cumsum(c(TRUE, lo[-1] > cummax(hi)[-length(hi)]))
    tibble(xmin = as.numeric(tapply(lo, grp, min)), xmax = as.numeric(tapply(hi, grp, max)))
  }

  core_df %>%
    pivot_longer(c(x, y), names_to = "coord", values_to = "value") %>%
    mutate(axis = unname(axis_names[coord])) %>%
    group_by(use = Usage, axis, poly) %>%
    summarise(lo = min(value), hi = max(value), .groups = "drop") %>%
    group_by(use, axis) %>%
    reframe(merge_intervals(lo, hi))
}

measure_fixed_extent <- function(plot, width_mm, height_mm = width_mm) {
  grDevices::pdf(NULL, width = width_mm / 25.4, height = height_mm / 25.4)
  on.exit(grDevices::dev.off(), add = TRUE)

  # "null" units (free panels) convert to 0: only fixed sizes are summed
  gt <- patchwork::patchworkGrob(plot)
  list(
    width_mm  = sum(grid::convertWidth(gt$widths, "mm", valueOnly = TRUE)),
    height_mm = sum(grid::convertHeight(gt$heights, "mm", valueOnly = TRUE))
  )
}

# --- Figures: common core + PC spectra ----------------------------------------

# Square limits centred on 0, shared by both axes (a shifted morphospace stays shifted)
get_centered_limits <- function(contours_all, pc_set_name, pad_frac = 0.05) {
  dat <- contours_all %>% filter(PCset == pc_set_name)
  m   <- max(abs(c(dat$x, dat$y)), na.rm = TRUE) * (1 + pad_frac)
  list(xlim = c(-m, m), ylim = c(-m, m))
}

# 4D core test (08) written under each morphospace
core_stats_label <- function(pct, ses, p) {
  ses_txt <- ifelse(is.finite(ses), sprintf("%.1f", ses), "n.a.")
  p_txt   <- ifelse(p < 0.001, "P < 0.001", paste("P =", fmt_p(p)))
  sprintf("Core 4D = %.2f%%\nSES = %s   %s", pct, ses_txt, p_txt)
}

# Ridges of one use (rows = axes), x limits of the morphospace, vertical line on 0
# and a small triangle at the right end of the ridges whose mean differs from the null model
plot_core_ridges_use <- function(df_long_in, world_long_in, use_name, axis_levels, realm_levels,
                                 palette, lims, core_bands, mean_ses, style, base_size = 6) {
  p <- make_ridges(
    df_long_in    %>% filter(use == use_name, axis %in% axis_levels),
    world_long_in %>% filter(use == use_name, axis %in% axis_levels),
    axis_levels, realm_levels, use_name, palette,
    base_size = base_size, ridge_linewidth = style$ridge_linewidth,
    world_linewidth = style$world_linewidth,
    core_bands = if (!is.null(core_bands)) core_bands %>% filter(use == use_name),
    band_fill = style$band_fill, band_alpha = style$band_alpha
  ) +
    geom_vline(xintercept = 0, linetype = style$zero_linetype,
               colour = style$zero_col, linewidth = style$zero_linewidth) +
    scale_x_continuous(expand = expansion(0)) +
    coord_cartesian(xlim = lims$xlim, clip = "off")

  # Right end of each ridge as drawn (first ridge layer = realms; realm read from its fill),
  # ignoring the thin tails below 5% of the ridge height
  built  <- ggplot_build(p)
  i_rdg  <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomDensityRidges"), logical(1)))[1]
  ridge_end <- built$data[[i_rdg]] %>%
    left_join(built$layout$layout %>% select(PANEL, axis), by = "PANEL") %>%
    transmute(realm = names(palette)[match(fill, palette)], axis = as.character(axis), x, density) %>%
    group_by(realm, axis) %>%
    summarise(x_end = max(x[density >= 0.05 * max(density)]), .groups = "drop")

  tri <- mean_ses %>%
    filter(use == use_name, axis %in% axis_levels) %>%
    left_join(ridge_end, by = c("realm", "axis")) %>%
    mutate(
      x_tri = pmin(x_end + style$tri_dx, lims$xlim[2] + style$tri_dx),
      use   = factor(use, levels = use_name),
      axis  = factor(axis, levels = axis_levels),
      realm = factor(realm, levels = realm_levels)
    )

  p +
    geom_point(
      data = tri,
      aes(x = x_tri, y = fct_rev(realm), fill = realm, shape = tri_shape),
      position = position_nudge(y = style$tri_nudge),
      size = style$tri_size, stroke = style$tri_stroke, colour = style$tri_col,
      inherit.aes = FALSE
    ) +
    scale_shape_identity()
}

# Realm colours (contour lines) + common core, drawn as a compact key column
plot_realm_legend <- function(palette, core_style, text_pt = 6, line_len = 0.5,
                              linewidth = 0.5, key_size = 2, gap = 1.4, pad = 4) {
  n     <- length(palette)
  lines <- tibble(label = names(palette), y = -seq_len(n), colour = unname(palette))
  core  <- tibble(label = "Common core", y = -(n + gap))

  ggplot() +
    geom_segment(data = lines, aes(x = 0, xend = line_len, y = y, yend = y, colour = I(colour)),
                 linewidth = linewidth) +
    geom_point(data = core, aes(x = line_len / 2, y = y), shape = 22, size = key_size, stroke = 0.3,
               fill = core_style$core_fill, colour = core_style$core_col) +
    geom_text(data = bind_rows(lines, core), aes(x = line_len + 0.3, y = y, label = label),
              hjust = 0, size = text_pt / .pt, colour = "grey20") +
    # pad: empty rows split above and below to keep the keys close together
    coord_cartesian(xlim = c(0, 5), ylim = c(-(n + gap) - 0.5 - pad / 2, -0.5 + pad / 2),
                    expand = FALSE, clip = "off") +
    theme_void()
}

# --- Figures: uniqueness ------------------------------------------------------

plot_usage_uniqueness <- function(df, usage_name, palette, col_shared = "grey88") {
  df_u <- df %>%
    filter(Usage == usage_name) %>%
    mutate(Realm = fct_reorder(Realm, pct_total, .desc = TRUE))

  bar_width <- 0.62

  ggplot(df_u, aes(x = Realm)) +
    geom_col(aes(y = pct_total), fill = col_shared,
             width = bar_width, color = "white", linewidth = 0.4) +
    geom_col(aes(y = pct_unique, fill = Realm),
             width = bar_width, color = "white", linewidth = 0.4) +
    geom_text(
      aes(y = pct_total, label = paste0(round(pct_total, 1), "%")),
      vjust = -0.6, size = 3.6, fontface = "bold", color = "grey20"
    ) +
    geom_text(
      aes(y = pct_unique, label = paste0(round(pct_unique_realm, 1), "%")),
      vjust = -0.5, size = 3, color = "grey15"
    ) +
    scale_fill_manual(values = palette, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    labs(x = NULL, y = "FRic (%)") +
    theme_minimal(base_size = 13, base_family = "sans") +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey93", linewidth = 0.35),
      axis.text.x  = element_text(color = "grey20", face = "bold", size = 11),
      axis.text.y  = element_text(color = "grey40"),
      axis.title.y = element_text(color = "grey30", size = 10.5, margin = margin(r = 8)),
      plot.margin  = margin(14, 18, 10, 10)
    )
}

build_realms_from_basins <- function(path, realm_names) {
  st_read(path, quiet = TRUE) %>%
    st_make_valid() %>%
    mutate(Realm = if_else(Ecoregion == "Oceania", "Australasia", Ecoregion)) %>%
    filter(Realm %in% realm_names) %>%
    st_simplify(preserveTopology = TRUE, dTolerance = 0.05) %>%
    group_by(Realm) %>%
    summarise(.groups = "drop") %>%
    st_make_valid()
}

build_realms_from_countries <- function() {
  ne_countries(scale = "medium", returnclass = "sf") %>%
    mutate(Realm = case_when(
      continent == "Oceania"                                            ~ "Australasia",
      subregion %in% c("South-Eastern Asia", "Southern Asia")           ~ "Indo-Malay",
      subregion == "Northern America"                                   ~ "Nearctic",
      subregion %in% c("Central America", "South America", "Caribbean") ~ "Neotropic",
      continent == "Africa" & subregion != "Northern Africa"            ~ "Afrotropic",
      continent %in% c("Europe", "Asia", "Africa")                      ~ "Palearctic",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(Realm)) %>%
    st_make_valid() %>%
    group_by(Realm) %>%
    summarise(.groups = "drop")
}

plot_realm_bars <- function(df, realm_name, palette, use_order, y_max,
                            col_shared = "grey88", bar_width = 0.6, label_sz = 2.6) {
  df_r <- df %>% filter(Realm == realm_name)
  col_r <- palette[[realm_name]]
  col_strip_txt <- if (realm_name == "Indo-Malay") "grey15" else "white"

  ggplot(df_r) +
    facet_wrap(~ Realm) +
    geom_col(aes(x = x_use, y = pct_total), fill = col_shared,
             width = bar_width, color = "white", linewidth = 0.3) +
    geom_col(aes(x = x_use, y = pct_unique), fill = col_r,
             width = bar_width, color = "white", linewidth = 0.3) +
    geom_text(aes(x = x_use, y = pct_total, label = paste0(round(pct_total, 1), "%")),
              vjust = -0.6, size = label_sz, fontface = "bold", color = "grey20") +
    geom_text(aes(x = x_use, y = pct_total, label = paste0("n = ", n_sp)),
              vjust = -2.1, size = label_sz, color = "grey40") +
    geom_text(aes(x = x_use, y = pct_unique, label = paste0(round(pct_unique_realm, 1), "%")),
              vjust = -0.5, size = label_sz * 0.9, color = "grey15") +
    scale_x_continuous(breaks = seq_along(use_order), labels = use_order,
                       expand = expansion(add = 0.5)) +
    scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = "% of global") +
    theme_minimal(base_size = 12) +
    theme(
      legend.position    = "none",
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x        = element_text(face = "bold", size = 7.5, color = "grey20"),
      axis.text.y        = element_text(size = 9),
      axis.title.y       = element_text(size = 10),
      strip.background   = element_rect(fill = col_r, color = NA),
      strip.text         = element_text(face = "bold", size = 11, color = col_strip_txt,
                                        margin = margin(3, 0, 3, 0)),
      plot.background    = element_rect(fill = "white", color = NA),
      plot.margin        = margin(4, 6, 4, 4)
    )
}

panel_title <- function(txt) {
  ggplot() +
    labs(title = txt) +
    theme_void() +
    theme(
      plot.title  = element_text(family = "Arial", face = "bold", size = 10, hjust = 0),
      plot.margin = margin(2, 2, 2, 2)
    )
}

# SES lollipops per realm x use; one symbol per null model (df$Model), the
# models of a realm offset vertically. Filled symbol = P > 0.975 or P < 0.025.
plot_ses_models <- function(df, palette, palette_dark, use_order,
                            shapes = c(Global = 21, Realm = 22),
                            offset = 0.18, col_stem = "grey75") {
  realm_lv <- rev(names(palette))
  models   <- intersect(names(shapes), unique(df$Model))

  df <- df %>%
    mutate(
      Significant = null_significant(P),
      point_fill  = if_else(Significant, as.character(Realm), NA_character_),
      y           = match(as.character(Realm), realm_lv) +
                      offset * (length(models) + 1 - 2 * match(Model, models)),
      Realm       = factor(Realm, levels = realm_lv),
      Usage       = factor(Usage, levels = use_order)
    )

  ggplot(df, aes(x = SES, y = y, color = Realm, shape = Model)) +
    geom_vline(xintercept = 0, color = "grey60", linewidth = 0.3) +
    geom_segment(aes(x = 0, xend = SES, yend = y), color = col_stem,
                 linewidth = 0.35, lineend = "round", na.rm = TRUE) +
    geom_point(aes(fill = point_fill), size = 2.2, stroke = 0.8, na.rm = TRUE) +
    facet_grid(. ~ Usage, scales = "fixed") +
    scale_y_continuous(breaks = seq_along(realm_lv), labels = realm_lv,
                       expand = expansion(add = 0.5)) +
    scale_shape_manual(values = shapes) +
    scale_color_manual(values = palette_dark, drop = FALSE) +
    scale_fill_manual(values = palette, na.value = "white", drop = FALSE, guide = "none") +
    labs(x = "SES", y = NULL) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "none",
      panel.grid      = element_blank(),
      strip.text      = element_text(face = "bold"),
      panel.spacing   = unit(2, "lines")
    )
}

# --- Phylogeny and families ---------------------------------------------------

classify_family_endemism <- function(species_master, species_realm_long, usage_col, usage_label) {
  sp_u <- species_master %>%
    filter(.data[[usage_col]] == 1, !is.na(Family), Family != "")

  usage_total <- n_distinct(sp_u$Species)

  fam_totals <- sp_u %>%
    group_by(Family) %>%
    summarise(Order = dplyr::first(Order), n_species = n_distinct(Species), .groups = "drop")

  fam_realm <- sp_u %>%
    select(Species, Family) %>%
    inner_join(species_realm_long, by = "Species") %>%
    distinct(Species, Family, Realm) %>%
    count(Family, Realm, name = "n_species_realm") %>%
    left_join(fam_totals, by = "Family") %>%
    mutate(pct_realm = 100 * n_species_realm / n_species)

  fam_realm %>%
    group_by(Family) %>%
    summarise(
      Order              = dplyr::first(Order),
      n_species          = dplyr::first(n_species),
      n_realms           = dplyr::n(),
      dominant_realm     = Realm[which.max(pct_realm)],
      pct_dominant_realm = max(pct_realm),
      pct_top2_realms    = sum(sort(pct_realm, decreasing = TRUE)[1:2], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Usage              = usage_label,
      pct_of_pool        = round(100 * n_species / usage_total, 1),
      pct_dominant_realm = round(pct_dominant_realm, 1),
      category = dplyr::case_when(
        n_realms == 6              ~ "cosmopolitan",
        pct_dominant_realm == 100  ~ "endemic",
        pct_dominant_realm >= 90   ~ "near-endemic",
        pct_top2_realms    >= 90   ~ "restricted",
        n_realms >= 3              ~ "widespread",
        TRUE                       ~ "restricted"
      )
    ) %>%
    select(Usage, Family, Order, n_species, pct_of_pool, n_realms,
           dominant_realm, pct_dominant_realm, category)
}

classify_species_endemism <- function(species_master, species_realm_long, usage_col, usage_label) {
  species_master %>%
    filter(.data[[usage_col]] == 1) %>%
    select(Species, Order, Family) %>%
    inner_join(species_realm_long, by = "Species") %>%
    group_by(Species, Order, Family) %>%
    summarise(
      n_realms = dplyr::n(),
      Realms   = paste(sort(as.character(Realm)), collapse = ", "),
      .groups  = "drop"
    ) %>%
    mutate(
      Usage    = usage_label,
      category = dplyr::case_when(
        n_realms == 1 ~ "endemic",
        n_realms == 2 ~ "restricted",
        n_realms == 6 ~ "cosmopolitan",
        TRUE          ~ "widespread"
      )
    ) %>%
    select(Usage, Species, Family, Order, n_realms, Realms, category)
}

build_use_tree_data <- function(usage_col, species_master, species_realm_dot, phylo, realm_order) {
  sp_u <- species_master %>% filter(.data[[usage_col]] == 1)

  tips_target <- intersect(phylo$tip.label, sp_u$Species_dot)
  if (length(tips_target) < 2) return(NULL)

  tree_u <- ape::keep.tip(phylo, tips_target)

  tip_meta <- sp_u %>%
    filter(Species_dot %in% tips_target) %>%
    select(Species, Species_dot, Order, Family)

  tip_realms <- species_realm_dot %>%
    filter(Species_dot %in% tips_target) %>%
    mutate(Realm = factor(Realm, levels = realm_order))

  list(tree = tree_u, tip_meta = tip_meta, tip_realms = tip_realms,
       n_tips = length(tips_target))
}

get_phylogram_coords <- function(tree) {
  tmp <- tempfile(fileext = ".png")
  grDevices::png(tmp)
  ape::plot.phylo(tree, type = "phylogram", show.tip.label = FALSE, plot = TRUE)
  pp <- get("last_plot.phylo", envir = get(".PlotPhyloEnv", envir = asNamespace("ape")))
  grDevices::dev.off()
  unlink(tmp)
  pp
}

build_dendro_segments <- function(tree, pp) {
  edge <- tree$edge
  xx <- pp$xx
  yy <- pp$yy

  radial_df <- data.frame(
    x0 = xx[edge[, 1]], y0 = yy[edge[, 2]],
    x1 = xx[edge[, 2]], y1 = yy[edge[, 2]]
  )

  parents <- unique(edge[, 1])
  arc_df <- do.call(rbind, lapply(parents, function(p) {
    ch <- edge[edge[, 1] == p, 2]
    data.frame(x = xx[p], y0 = min(yy[ch]), y1 = max(yy[ch]))
  }))

  list(radial = radial_df, arc = arc_df)
}

build_group_arcs <- function(tips_df, Ntip, r_arc0, track_step, label_gap,
                             min_n = 5, grp_col = "Order") {
  grp_tips <- tips_df %>%
    filter(!is.na(.data[[grp_col]]), .data[[grp_col]] != "")

  if (nrow(grp_tips) == 0) {
    return(list(arcs = NULL, labels = NULL, r_max_used = r_arc0))
  }

  grp_summary <- grp_tips %>%
    group_by(.data[[grp_col]]) %>%
    summarise(y0 = min(y) - 0.15, y1 = max(y) + 0.15, n_grp = dplyr::n(), .groups = "drop") %>%
    filter(n_grp > min_n) %>%
    arrange(y0)

  if (nrow(grp_summary) == 0) {
    return(list(arcs = NULL, labels = NULL, r_max_used = r_arc0))
  }

  level_end <- numeric(0)
  level     <- integer(nrow(grp_summary))
  for (i in seq_len(nrow(grp_summary))) {
    lvl <- which(grp_summary$y0[i] > level_end)[1]
    if (is.na(lvl)) {
      level_end <- c(level_end, grp_summary$y1[i])
      lvl <- length(level_end)
    } else {
      level_end[lvl] <- grp_summary$y1[i]
    }
    level[i] <- lvl
  }
  grp_summary$level <- level
  n_levels <- length(level_end)

  grp_summary <- grp_summary %>%
    mutate(
      x     = r_arc0 + (level - 1) * track_step,
      y_mid = (y0 + y1) / 2,
      phi   = 360 * y_mid / (Ntip + 1),
      angle = ifelse(phi > 180, 270 - phi, 90 - phi),
      hjust = ifelse(phi > 180, 1, 0)
    )

  list(
    arcs       = grp_summary %>% select(all_of(grp_col), x, y0, y1, level),
    labels     = grp_summary %>% mutate(x = x + label_gap) %>%
                 select(Group = all_of(grp_col), x, y_mid, angle, hjust, level),
    r_max_used = r_arc0 + (n_levels - 1) * track_step + label_gap
  )
}

build_tree_gg <- function(use_data, realm_order, palette, min_n = 5, grp_col = "Order") {
  tree_u <- use_data$tree
  pp     <- get_phylogram_coords(tree_u)
  segs   <- build_dendro_segments(tree_u, pp)
  Ntip   <- pp$Ntip

  tips_df <- data.frame(
    Species_dot = tree_u$tip.label,
    x = pp$xx[seq_len(Ntip)],
    y = pp$yy[seq_len(Ntip)]
  ) %>%
    left_join(use_data$tip_meta, by = "Species_dot")

  r_max <- max(pp$xx, na.rm = TRUE)

  ring_w    <- r_max * 0.018
  ring_gap  <- r_max * 0.004
  ring_base <- r_max * 1.01

  ring_df <- tips_df %>%
    select(Species_dot, y) %>%
    inner_join(use_data$tip_realms, by = "Species_dot") %>%
    mutate(x = ring_base + (as.integer(Realm) - 0.5) * (ring_w + ring_gap))

  r_rings    <- ring_base + length(realm_order) * (ring_w + ring_gap)
  r_arc0     <- r_rings + r_max * 0.015
  track_step <- r_max * 0.022
  label_gap  <- r_max * 0.025

  grp <- build_group_arcs(tips_df, Ntip, r_arc0 = r_arc0,
                          track_step = track_step, label_gap = label_gap,
                          min_n = min_n, grp_col = grp_col)

  r_lab <- if (!is.null(grp$r_max_used)) grp$r_max_used else r_arc0

  p <- ggplot() +
    geom_segment(data = segs$radial, aes(x = x0, y = y0, xend = x1, yend = y1),
                 color = "grey50", linewidth = 0.2) +
    geom_segment(data = segs$arc, aes(x = x, y = y0, xend = x, yend = y1),
                 color = "grey50", linewidth = 0.2) +
    geom_tile(
      data = ring_df,
      aes(x = x, y = y, fill = Realm),
      width = ring_w, height = 1
    )

  if (!is.null(grp$arcs)) {
    p <- p +
      geom_segment(data = grp$arcs, aes(x = x, y = y0, xend = x, yend = y1),
                   colour = "grey30", linewidth = 1, lineend = "butt")
  }
  if (!is.null(grp$labels) && nrow(grp$labels) > 0) {
    p <- p +
      geom_text(data = grp$labels,
                aes(x = x, y = y_mid, label = Group, angle = angle, hjust = hjust),
                colour = "grey30", size = 3.2)
  }

  p +
    scale_fill_manual(values = palette, drop = FALSE, guide = "none") +
    scale_x_continuous(limits = c(0, r_lab)) +
    scale_y_continuous(limits = c(0, Ntip + 1)) +
    coord_polar(theta = "y", clip = "off") +
    theme_void(base_size = 13) +
    theme(
      legend.position = "none",
      plot.margin     = margin(20, 70, 20, 70)
    )
}

build_bar_gg <- function(df, species_realm_long, realm_order, palette,
                         grp = "Family", top_n = 10, sil_grobs = NULL,
                         sil_gap = 0.13, sil_w = 0.2, sil_h = 0.7) {
  df <- df %>% filter(!is.na(.data[[grp]]), .data[[grp]] != "")
  total <- nrow(df)

  top_groups <- df %>%
    count(.data[[grp]], name = "n") %>%
    arrange(desc(n)) %>%
    slice_head(n = top_n) %>%
    pull(.data[[grp]])

  df_top <- df %>% filter(.data[[grp]] %in% top_groups)

  group_totals <- df_top %>%
    count(.data[[grp]], name = "n_group") %>%
    mutate(
      grp_lab   = factor(.data[[grp]], levels = rev(top_groups)),
      pct_total = 100 * n_group / total
    )

  seg_df <- df_top %>%
    select(Species, all_of(grp)) %>%
    inner_join(species_realm_long, by = "Species") %>%
    count(.data[[grp]], Realm, name = "n_pres") %>%
    group_by(across(all_of(grp))) %>%
    mutate(pct_of_group = 100 * n_pres / sum(n_pres)) %>%
    ungroup() %>%
    left_join(group_totals %>% select(all_of(grp), pct_total), by = grp) %>%
    mutate(
      grp_lab      = factor(.data[[grp]], levels = rev(top_groups)),
      Realm        = factor(Realm, levels = realm_order),
      pct_of_total = pct_total * pct_of_group / 100
    )

  seg_df <- seg_df %>%
    group_by(grp_lab) %>%
    arrange(desc(Realm), .by_group = TRUE) %>%
    mutate(
      x_end = cumsum(pct_of_total),
      x_mid = x_end - pct_of_total / 2
    ) %>%
    ungroup()

  lab_df <- seg_df %>%
    filter(pct_of_group >= 10) %>%
    mutate(lab_txt = paste0(round(pct_of_group), "%"))

  x_max   <- max(group_totals$pct_total)
  x_upper <- if (is.null(sil_grobs)) 0.14 else sil_gap + sil_w + 0.02

  sil_layers <- NULL
  if (!is.null(sil_grobs)) {
    sil_df <- group_totals %>%
      mutate(sil_key = as.character(.data[[grp]]), y = as.integer(grp_lab)) %>%
      filter(sil_key %in% names(sil_grobs))

    sil_layers <- purrr::map(seq_len(nrow(sil_df)), function(i) {
      annotation_custom(
        sil_grobs[[sil_df$sil_key[i]]],
        xmin = sil_df$pct_total[i] + sil_gap * x_max,
        xmax = sil_df$pct_total[i] + (sil_gap + sil_w) * x_max,
        ymin = sil_df$y[i] - sil_h / 2,
        ymax = sil_df$y[i] + sil_h / 2
      )
    })
  }

  ggplot(seg_df, aes(x = pct_of_total, y = grp_lab, fill = Realm)) +
    geom_col(width = 0.6, color = "white", linewidth = 0.3, show.legend = TRUE) +
    ggrepel::geom_text_repel(
      data = lab_df,
      aes(x = x_mid, y = grp_lab, label = lab_txt),
      inherit.aes = FALSE,
      direction = "x", nudge_y = 0.4, size = 2.4, colour = "grey30",
      segment.colour = "grey60", segment.size = 0.2,
      min.segment.length = 0, box.padding = 0.08, point.padding = 0,
      max.overlaps = Inf, seed = 42
    ) +
    geom_text(
      data = group_totals,
      aes(x = pct_total, y = grp_lab, label = paste0(round(pct_total, 1), "%")),
      inherit.aes = FALSE, hjust = -0.15, size = 3.5, fontface = "bold"
    ) +
    sil_layers +
    scale_fill_manual(values = palette, drop = FALSE, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.01, x_upper))) +
    labs(x = "% of species", y = NULL) +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_blank(),
      legend.position    = "none"
    )
}

build_family_usage_table <- function(species_master, species_realm_long, realm_order,
                                     usage_col, usage_label, top_n = 10) {
  df <- species_master %>%
    filter(.data[[usage_col]] == 1, !is.na(Family), Family != "")
  total <- nrow(df)

  top_groups <- df %>%
    count(Family, name = "n") %>%
    arrange(desc(n)) %>%
    slice_head(n = top_n) %>%
    pull(Family)

  df_top <- df %>% filter(Family %in% top_groups)

  group_totals <- df_top %>%
    count(Family, name = "n_group") %>%
    mutate(pct_total = round(100 * n_group / total, 1))

  seg_wide <- df_top %>%
    select(Species, Family) %>%
    inner_join(species_realm_long, by = "Species") %>%
    count(Family, Realm, name = "n_pres") %>%
    group_by(Family) %>%
    mutate(pct_of_group = round(100 * n_pres / sum(n_pres), 1)) %>%
    ungroup() %>%
    select(Family, Realm, pct_of_group) %>%
    tidyr::pivot_wider(names_from = Realm, values_from = pct_of_group, values_fill = 0)

  group_totals %>%
    left_join(seg_wide, by = "Family") %>%
    mutate(Usage = usage_label) %>%
    arrange(desc(pct_total)) %>%
    relocate(Usage, Family, n_group, pct_total) %>%
    select(Usage, Family, n_group, pct_total, any_of(realm_order))
}

# --- Families per realm -------------------------------------------------------

top_families_by_realm <- function(df, min_sp = 10, min_pct = 3) {
  df %>%
    filter(!is.na(Family), Family != "") %>%
    distinct(Species, Realm, Order, Family) %>%
    group_by(Realm) %>%
    mutate(n_sp_realm = n_distinct(Species)) %>%
    group_by(Realm, Family) %>%
    summarise(
      Order      = dplyr::first(Order),
      n_sp       = n_distinct(Species),
      n_sp_realm = dplyr::first(n_sp_realm),
      .groups    = "drop_last"
    ) %>%
    mutate(
      pct_sp = 100 * n_sp / n_sp_realm,
      rank   = min_rank(desc(n_sp))
    ) %>%
    filter(n_sp >= min_sp, pct_sp > min_pct) %>%
    arrange(rank, Family, .by_group = TRUE) %>%
    ungroup()
}

endemic_families_by_realm <- function(df, realm_order, total_label = "All realms") {
  fam_realm <- df %>%
    filter(!is.na(Family), Family != "") %>%
    distinct(Family, Realm = as.character(Realm)) %>%
    add_count(Family, name = "n_realms") %>%
    mutate(endemic = n_realms == 1)

  by_realm <- fam_realm %>%
    group_by(Realm) %>%
    summarise(n_families = dplyr::n(), n_endemic = sum(endemic), .groups = "drop")

  total <- fam_realm %>%
    distinct(Family, endemic) %>%
    summarise(Realm = total_label, n_families = dplyr::n(), n_endemic = sum(endemic))

  bind_rows(by_realm, total) %>%
    mutate(
      pct_endemic = 100 * n_endemic / n_families,
      Realm       = factor(Realm, levels = c(realm_order, total_label))
    ) %>%
    arrange(Realm)
}

null_endemic_families <- function(df, n_draw, realm_order, n_null = 999, seed = 123) {
  df <- df %>% filter(!is.na(Family), Family != "")
  species_pool <- unique(df$Species)

  set.seed(seed)
  purrr::map_dfr(seq_len(n_null), function(b) {
    sp_b <- sample(species_pool, n_draw)
    endemic_families_by_realm(df %>% filter(Species %in% sp_b), realm_order) %>%
      mutate(rep = b)
  })
}

fetch_phylopic_cache <- function(manifest, cache_file) {
  cache <- if (file.exists(cache_file)) readRDS(cache_file) else list()
  new_uuid <- setdiff(unique(manifest$uuid), names(cache))

  if (length(new_uuid) > 0L) {
    for (u in new_uuid) cache[[u]] <- rphylopic::get_phylopic(u, format = "vector")
    saveRDS(cache, cache_file)
  }
  cache[unique(manifest$uuid)]
}

silhouette_grob <- function(img, flip = FALSE, col = "grey15", just = "centre") {
  if (flip) img <- rphylopic::flip_phylopic(img, horizontal = TRUE)
  img <- rphylopic::recolor_phylopic(img, fill = col)
  asp <- abs(diff(img@summary@xscale)) / abs(diff(img@summary@yscale))

  pic <- grImport2::pictureGrob(img, width = grid::unit(1, "npc"), height = grid::unit(1, "npc"),
                                expansion = 0, distort = TRUE)
  fit_vp <- grid::vpStack(
    grid::viewport(layout = grid::grid.layout(1, 1, widths = grid::unit(asp, "null"),
                                              heights = grid::unit(1, "null"), respect = TRUE,
                                              just = just)),
    grid::viewport(layout.pos.row = 1, layout.pos.col = 1)
  )
  grid::grobTree(grid::gTree(children = grid::gList(pic), vp = fit_vp))
}

realm_family_rows <- function(df_r, x_max, pos) {
  # x and y in mm (header above y = 0, row i centred at y = -pad - (i - 0.5) * row_h),
  # so that every panel shares the same bar scale and row height.
  df_r %>%
    arrange(rank, Family) %>%
    mutate(
      y       = -pos$pad - (row_number() - 0.5) * pos$row_h,
      bar_end = pos$bar_x + pos$bar_max * pct_sp / x_max,
      val_lab = sprintf("%.1f%% (%d sp.)", pct_sp, n_sp),
      # value written inside the bar when it fits, on its right otherwise
      inside  = bar_end - pos$bar_x >= pos$value_w + 2 * pos$value_gap,
      val_x   = if_else(inside, bar_end - pos$value_gap, bar_end + pos$value_gap),
      row_end = if_else(inside, bar_end, val_x + pos$value_w)
    )
}

# Panel extent in mm: as wide as its longest row, as high as its number of families
realm_family_panel_size <- function(df_r, x_max, pos) {
  rows <- realm_family_rows(df_r, x_max, pos)

  tibble(
    panel_w = max(rows$row_end) + pos$pad,
    panel_h = pos$header_h + 2 * pos$pad + nrow(rows) * pos$row_h
  )
}

plot_realm_family_bars <- function(df_r, realm_name, fill_col, sil_grobs, x_max,
                                   pos, title_pt, text_pt, small_pt) {
  size     <- realm_family_panel_size(df_r, x_max, pos)
  body_h   <- size$panel_h - pos$header_h
  col_head <- if (realm_name == "Indo-Malay") "grey15" else "white"

  df_r <- realm_family_rows(df_r, x_max, pos) %>%
    mutate(val_col = if_else(inside, col_head, "grey25"))

  sil_layers <- purrr::map(seq_len(nrow(df_r)), function(i) {
    annotation_custom(
      sil_grobs[[df_r$Family[i]]],
      xmin = pos$pad,                   xmax = pos$pad + pos$sil_w,
      ymin = df_r$y[i] - pos$sil_h / 2, ymax = df_r$y[i] + pos$sil_h / 2
    )
  })

  ggplot(df_r) +
    annotate("rect", xmin = 0, xmax = size$panel_w, ymin = 0, ymax = pos$header_h,
             fill = fill_col, colour = NA) +
    annotate("text", x = pos$pad, y = pos$header_h / 2, label = realm_name,
             hjust = 0, size = title_pt / .pt, fontface = "bold", colour = col_head) +
    annotate("text", x = size$panel_w - pos$pad, y = pos$header_h / 2,
             label = sprintf("n = %d used species", df_r$n_sp_realm[1]),
             hjust = 1, size = text_pt / .pt, colour = col_head) +
    annotate("segment", x = pos$bar_x, xend = pos$bar_x,
             y = max(df_r$y) + pos$bar_h, yend = min(df_r$y) - pos$bar_h,
             colour = "grey60", linewidth = 0.25) +
    geom_rect(aes(xmin = pos$bar_x, xmax = bar_end,
                  ymin = y - pos$bar_h / 2, ymax = y + pos$bar_h / 2),
              fill = fill_col) +
    geom_text(aes(x = val_x, y = y, label = val_lab, hjust = as.numeric(inside), colour = val_col),
              size = small_pt / .pt) +
    geom_text(aes(x = pos$label_x, y = y, label = Family),
              hjust = 0, size = text_pt / .pt, fontface = "bold", colour = "grey10") +
    sil_layers +
    scale_colour_identity() +
    coord_cartesian(xlim = c(0, size$panel_w), ylim = c(-body_h, pos$header_h),
                    expand = FALSE, clip = "off") +
    theme_void()
}

# --- Radar --------------------------------------------------------------------

coord_radar <- function(theta = "x", start = 0, direction = 1) {
  theta <- match.arg(theta, c("x", "y"))
  r <- if (theta == "x") "y" else "x"
  ggproto(
    "CoordRadar", CoordPolar,
    theta = theta, r = r, start = start, direction = sign(direction),
    is_linear = function(coord) TRUE
  )
}

# --- Tables -------------------------------------------------------------------

count_cell <- function(df, use_col, pool_label) {
  if (use_col == pool_label) df else df %>% filter(.data[[use_col]] == 1L)
}

to_wide <- function(df, value_col) {
  df %>%
    select(Usage, Realm, all_of(value_col)) %>%
    tidyr::pivot_wider(names_from = Realm, values_from = all_of(value_col)) %>%
    arrange(Usage)
}

# --- Family morphospace -------------------------------------------------------

make_metric_fns <- function(pool_sp, scores_mat, sp_indices, cell_volume) {
  M0  <- scores_mat[pool_sp, , drop = FALSE]
  mu  <- colMeans(M0)
  sdv <- apply(M0, 2, stats::sd)
  Zc  <- sweep(sweep(scores_mat, 2, mu, "-"), 2, sdv, "/")
  list(
    fric = function(sp) fric_cells(sp, sp_indices, cell_volume),
    disp = function(sp) dispersion(sp, Zc),
    cdist = function(sp) centroid_dist(sp, Zc)
  )
}

centroid_dist <- function(sp, Z) {
  sqrt(sum(colMeans(Z[sp, , drop = FALSE])^2))
}

dispersion <- function(sp, Z) {
  M  <- Z[sp, , drop = FALSE]
  mu <- colMeans(M)
  mean(sqrt(rowSums(sweep(M, 2, mu, "-")^2)))
}

range_frac <- function(sp, scores_mat, pool_range) {
  amp <- apply(scores_mat[sp, , drop = FALSE], 2, function(x) diff(range(x)))
  mean(amp / pool_range)
}

interpret_occupation <- function(metric, ses, p) {
  if (!is.finite(ses) || !null_significant(p)) return("~ random")
  switch(
    metric,
    FRic          = if (ses < 0) "RESTRICTED (volume < expected)" else "EXPANDED (volume > expected)",
    range_frac    = if (ses < 0) "RESTRICTED (range < expected)" else "EXPANDED (range > expected)",
    dispersion    = if (ses < 0) "clustered around centroid" else "overdispersed",
    centroid_dist = if (ses > 0) "shifted from pool centroid" else "close to pool centroid",
    NA_character_
  )
}

draw_family_morphospace_panel <- function(pcs, realm_scores, sp_realm, sp_focal, realm_col,
                                          focal_ramp, quant_level = 0.95,
                                          n_divisions = 200, threshold = 0.999, min_n = 5) {
  cols <- paste0("Comp.", pcs)
  xy_realm <- realm_scores[sp_realm, cols, drop = FALSE]
  xy_focal <- realm_scores[sp_focal, cols, drop = FALSE]

  rx <- range(xy_realm[, 1]); ry <- range(xy_realm[, 2])
  px <- diff(rx) * 0.05;      py <- diff(ry) * 0.05
  xlim <- rx + c(-px, px);    ylim <- ry + c(-py, py)
  trait_ranges <- list(xlim, ylim)

  fs_focal <- build_funspace_from_points(as.matrix(xy_focal), trait_ranges,
                                         n_divisions = n_divisions, threshold = threshold, min_n = min_n)
  fs_realm <- build_funspace_from_points(as.matrix(xy_realm), trait_ranges,
                                         n_divisions = n_divisions, threshold = threshold, min_n = min_n)

  plot(NA, xlim = xlim, ylim = ylim, asp = 1, xaxs = "i", yaxs = "i",
       xlab = "", ylab = "", axes = FALSE)

  if (!is.null(fs_focal)) {
    g  <- fs_focal$parameters$evaluation_grid
    xs <- sort(unique(g[, 1])); ys <- sort(unique(g[, 2]))
    im <- fs_focal$global$images$TPD.quantiles
    image(xs, ys, im, col = rev(focal_ramp), add = TRUE, useRaster = TRUE)
  }
  points(xy_realm, pch = 19, cex = 0.30,
         col = grDevices::adjustcolor("grey45", 0.35))
  if (!is.null(fs_realm)) {
    g  <- fs_realm$parameters$evaluation_grid
    xs <- sort(unique(g[, 1])); ys <- sort(unique(g[, 2]))
    contour(xs, ys, fs_realm$global$images$noThreshold.quantiles,
            levels = quant_level, add = TRUE, drawlabels = FALSE,
            lwd = 1, lty = 2, col = "grey25")
  }
  points(xy_focal, pch = 19, cex = 0.45,
         col = grDevices::adjustcolor(realm_col, 0.8))

  points(rbind(colMeans(xy_realm)), pch = 3, cex = 1.3, lwd = 2, col = "grey15")
  points(rbind(colMeans(xy_focal)), pch = 3, cex = 1.3, lwd = 2, col = realm_col)

  box(col = "grey55")
  ticks <- get_pretty_ticks(list(xlim = xlim, ylim = ylim), n = 5)
  axis(1, at = ticks$x, labels = TRUE, cex.axis = 0.7)
  axis(2, at = ticks$y, labels = TRUE, cex.axis = 0.7)
  title(xlab = paste0("PC", pcs[1]), ylab = paste0("PC", pcs[2]),
        line = 2, cex.lab = 0.9)
  title(main = sprintf("PC%d-PC%d", pcs[1], pcs[2]), cex.main = 0.9)
}
