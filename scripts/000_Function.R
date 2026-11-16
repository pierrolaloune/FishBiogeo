# --- 000_Function -------------------------------------------------------------

# Shared parameters and functions called by the analysis scripts.

# --- Shared parameters --------------------------------------------------------

REALMS <- c("Afrotropic", "Australasia", "Indo-Malay", "Nearctic", "Neotropic", "Palearctic")
USAGES <- c("Fisheries", "Aquarium", "Aquaculture", "Game fish")

REALM_PALETTE <- c(
  "Afrotropic"  = "#618B25",
  "Australasia" = "#E4733B",
  "Indo-Malay"  = "#E8C547",
  "Nearctic"    = "#4D6CFA",
  "Neotropic"   = "#66101F",
  "Palearctic"  = "#046865"
)

# Null models: one seed for the whole pipeline, 999 randomisations
SEED   <- 123L
N_REPS <- 999L

# Significance colours (Okabe-Ito): orange = higher, blue = lower than random
SIG_PALETTE <- c(
  "Higher than random"        = "#D55E00",
  "Not different from random" = "grey80",
  "Lower than random"         = "#0072B2"
)

# Figures: Science double-column width and font sizes (pt)
FIG_WIDTH_MM <- 183
TITLE_PT     <- 8
TEXT_PT      <- 6
TICK_PT      <- 5

# --- Data ---------------------------------------------------------------------

# One row per native, extant species x realm (script 01)
read_species_realm <- function() {
  readRDS("dataPrepared/species_realm.rds")
}

# One row per realm x species x use, for the species used for that use
usage_long <- function(species_realm, usages = USAGES) {
  species_realm %>%
    select(Realm, Species, all_of(usages)) %>%
    pivot_longer(all_of(usages), names_to = "Usage", values_to = "used") %>%
    filter(used == 1) %>%
    select(-used)
}

# --- Seeds and parallel computing ---------------------------------------------

# Seed of one randomisation, derived from SEED and a key (use, realm, ...)
seed_for <- function(key, seed = SEED) {
  as.integer((seed + 1000L * sum(utf8ToInt(key))) %% .Machine$integer.max)
}

# All cores but two
n_workers <- function(reserve = 2L) {
  n <- parallel::detectCores(logical = TRUE)
  if (is.na(n)) n <- 1L
  as.integer(max(1L, n - reserve))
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
    is.na(p)                    ~ NA_character_,
    !null_significant(p, alpha) ~ "Not different from random",
    p > 0.5                     ~ "Higher than random",
    TRUE                        ~ "Lower than random"
  )
}

perm_stats <- function(obs, rand, probs = c(0.025, 0.975)) {
  rand <- as.numeric(rand)
  rand <- rand[is.finite(rand)]
  B    <- length(rand)

  mean_null <- if (B > 0) mean(rand) else NA_real_
  sd_null   <- if (B > 1) stats::sd(rand) else NA_real_

  ses <- if (!is.finite(obs) || B < 2 || !is.finite(sd_null) || sd_null == 0) {
    NA_real_
  } else {
    (obs - mean_null) / sd_null
  }

  ci <- if (B > 0) {
    stats::quantile(rand, probs = probs, names = FALSE, type = 7)
  } else {
    c(NA_real_, NA_real_)
  }

  p_val <- if (!is.finite(obs) || B < 1) {
    NA_real_
  } else {
    (1 + sum(rand < obs) + sum(rand == obs) / 2) / (B + 1)
  }

  tibble::tibble(
    Observed = obs,
    MeanRd   = mean_null,
    SdRd     = sd_null,
    CI025Rd  = ci[1],
    CI975Rd  = ci[2],
    SES      = ses,
    Pval     = p_val,
    Nreps    = B
  )
}

fmt_p <- function(p) {
  dplyr::case_when(
    is.na(p)  ~ NA_character_,
    p < 0.001 ~ "< 0.001",
    TRUE      ~ formatC(p, format = "f", digits = 3)
  )
}

fmt_num <- function(x, digits = 2) {
  sprintf(paste0("%.", digits, "f"), round(x, digits) + 0)
}

# --- TPD cells ----------------------------------------------------------------

# Occupied cells of each species TPD on the 4D grid
species_cells <- function(tpd_trait) {
  lapply(tpd_trait$TPDs, function(x) x[, "notZeroIndex"])
}

# Occupied cells of a set of species (presence-based morphological richness)
cells_of <- function(species, sp_cells) {
  unique(unlist(sp_cells[species], use.names = FALSE))
}

# --- Richness and uniqueness null models (script 03) --------------------------

# Uni: the species used for u are drawn without replacement from the global pool
# of the use (or from the realm's own fauna if realm_pools is given), with the
# observed number of species per realm; MUn = % of the realm's cells occupied
# by no other realm.
null_unique_one_usage <- function(u, usage_tbl, pool_global, realms, sp_cells,
                                  key = u, realm_pools = NULL,
                                  n_reps = N_REPS, seed = SEED) {
  n_sp <- vapply(realms, function(r) {
    length(unique(usage_tbl$Species[usage_tbl$Usage == u & usage_tbl$Realm == r]))
  }, integer(1))

  null_mat <- matrix(NA_real_, nrow = length(realms), ncol = n_reps, dimnames = list(realms, NULL))

  set.seed(seed_for(key, seed))

  for (b in seq_len(n_reps)) {
    cells <- lapply(realms, function(r) {
      pool <- if (is.null(realm_pools)) pool_global else realm_pools[[r]]
      cells_of(sample(pool, n_sp[[r]], replace = FALSE), sp_cells)
    })
    names(cells) <- realms

    for (r in realms) {
      cells_other <- unique(unlist(cells[setdiff(realms, r)], use.names = FALSE))
      null_mat[r, b] <- 100 * length(setdiff(cells[[r]], cells_other)) / length(cells[[r]])
    }
  }

  tibble::tibble(Realm = realms, Usage = u, null_vals = lapply(realms, function(r) null_mat[r, ]))
}

# Uniqueness against the whole fauna of the other realms: % of the cells filled
# by the used species of realm r that no native species (used or not) of any
# other realm occupies. Null: same number of species drawn from realm r's fauna.
null_unique_vs_fauna <- function(u, usage_tbl, realm_pools, sp_cells,
                                 n_reps = N_REPS, seed = SEED) {
  realms      <- intersect(names(realm_pools), unique(usage_tbl$Realm[usage_tbl$Usage == u]))
  cells_fauna <- lapply(realm_pools, cells_of, sp_cells = sp_cells)

  share_unique <- function(sp, cells_other) {
    cells <- cells_of(sp, sp_cells)
    100 * length(setdiff(cells, cells_other)) / length(cells)
  }

  purrr::map_dfr(realms, function(r) {
    sp_used     <- unique(usage_tbl$Species[usage_tbl$Usage == u & usage_tbl$Realm == r])
    cells_other <- unique(unlist(cells_fauna[setdiff(names(realm_pools), r)], use.names = FALSE))

    set.seed(seed_for(paste0(u, "_", r, "_fauna"), seed))
    null_vals <- vapply(
      seq_len(n_reps),
      function(b) share_unique(sample(realm_pools[[r]], length(sp_used), replace = FALSE), cells_other),
      numeric(1)
    )

    perm_stats(share_unique(sp_used, cells_other), null_vals) %>%
      mutate(Realm = r, Usage = u, n_sp = length(sp_used), n_pool = length(realm_pools[[r]]),
             .before = 1)
  })
}

# Glob: % of the global morphospace of the use occupied by the realm. Null:
# same number of species drawn from the global pool of the use.
null_richness_global <- function(u, usage_tbl, realms, sp_cells,
                                 n_reps = N_REPS, seed = SEED) {
  pool     <- unique(usage_tbl$Species[usage_tbl$Usage == u])
  n_global <- length(cells_of(pool, sp_cells))

  purrr::map_dfr(realms, function(r) {
    sp_r <- unique(usage_tbl$Species[usage_tbl$Usage == u & usage_tbl$Realm == r])

    set.seed(seed_for(paste0(u, "_", r), seed))
    null_vals <- vapply(
      seq_len(n_reps),
      function(b) 100 * length(cells_of(sample(pool, length(sp_r), replace = FALSE), sp_cells)) / n_global,
      numeric(1)
    )

    perm_stats(100 * length(cells_of(sp_r, sp_cells)) / n_global, null_vals) %>%
      mutate(Realm = r, Usage = u, n_sp = length(sp_r), n_pool = length(pool), .before = 1)
  })
}

# --- Overlap (script 05) ------------------------------------------------------

# Proportion of shared morphospace (Pshared) of two TPDc given as probability
# vectors over the same cells (Carmona et al. 2016, TPD package)
pair_overlap <- function(a, b) {
  both <- a > 0 & b > 0
  O    <- sum(pmin(a[both], b[both]))
  A    <- sum(pmax(a[both], b[both])) - O
  B    <- sum(a[a > 0 & !both])
  C    <- sum(b[b > 0 & !both])
  if (1 - O == 0) return(NA_real_)
  1 - (2 * min(B, C)) / (A + 2 * min(B, C))
}

# Cells x species sparse matrix of TPD probabilities, restricted to the cells
# occupied by the species
tpd_matrix <- function(species, tpd_trait) {
  tpd_sp <- tpd_trait$TPDs[species]
  cells  <- unlist(lapply(tpd_sp, function(x) x[, "notZeroIndex"]), use.names = FALSE)
  Matrix::sparseMatrix(
    i = match(cells, sort(unique(cells))),
    j = rep(seq_along(species), vapply(tpd_sp, nrow, integer(1))),
    x = unlist(lapply(tpd_sp, function(x) x[, "notZeroProb"]), use.names = FALSE)
  )
}

# Pshared of two species sets (columns of M), TPDc = mean of the species TPDs
overlap_of <- function(M, i_a, i_b) {
  pair_overlap(Matrix::rowSums(M[, i_a, drop = FALSE]) / length(i_a),
               Matrix::rowSums(M[, i_b, drop = FALSE]) / length(i_b))
}

# Observed Pshared of each realm pair and null model in the global pool of the
# use: the k species shared by the two realms, then the nA - k and nB - k species
# found in only one of them, are drawn without replacement among the species used
# worldwide. Richness of both realms and number of shared species are fixed.
null_overlap_one_usage <- function(species_by_realm, tpd_trait, n_reps = N_REPS, seed = SEED) {
  pool  <- unique(unlist(species_by_realm, use.names = FALSE))
  M     <- tpd_matrix(pool, tpd_trait)
  idx   <- lapply(species_by_realm, match, table = pool)
  pairs <- utils::combn(names(species_by_realm), 2, simplify = FALSE)

  n <- lapply(pairs, function(p) {
    c(nA = length(idx[[p[1]]]), nB = length(idx[[p[2]]]),
      k  = length(intersect(idx[[p[1]]], idx[[p[2]]])))
  })

  obs <- vapply(pairs, function(p) overlap_of(M, idx[[p[1]]], idx[[p[2]]]), numeric(1))

  null_mat <- furrr::future_map(seq_len(n_reps), function(b) {
    vapply(n, function(nj) {
      # draw[1:k] shared, then nA - k in A only, then nB - k in B only
      draw <- sample.int(length(pool), nj[["nA"]] + nj[["nB"]] - nj[["k"]])
      i_a  <- draw[seq_len(nj[["nA"]])]
      i_b  <- draw[c(seq_len(nj[["k"]]), nj[["nA"]] + seq_len(nj[["nB"]] - nj[["k"]]))]
      overlap_of(M, i_a, i_b)
    }, numeric(1))
  }, .options = furrr::furrr_options(seed = seed)) %>%
    do.call(rbind, .)

  purrr::map_dfr(seq_along(pairs), function(j) {
    perm_stats(obs[j], null_mat[, j]) %>%
      mutate(Realm_1 = pairs[[j]][1], Realm_2 = pairs[[j]][2], .before = 1)
  })
}

# --- PCA ----------------------------------------------------------------------

# PC1 sign reversed so that high PC1 scores mean a large body size
flip_pc1 <- function(pca_obj) {
  pca_obj$pca_object$scores[, 1]   <- -pca_obj$pca_object$scores[, 1]
  pca_obj$pca_object$loadings[, 1] <- -pca_obj$pca_object$loadings[, 1]
  pca_obj$traits_scores$Comp.1     <- -pca_obj$traits_scores$Comp.1
  pca_obj
}

subset_pca_to_species <- function(pca_obj, species_keep) {
  species_keep <- intersect(species_keep, rownames(pca_obj$pca_object$scores))
  if (length(species_keep) == 0) return(NULL)

  pca_obj$traits_scaled     <- pca_obj$traits_scaled[species_keep, , drop = FALSE]
  pca_obj$traits_scores     <- pca_obj$traits_scores[species_keep, , drop = FALSE]
  pca_obj$uses              <- pca_obj$uses[species_keep, , drop = FALSE]
  pca_obj$pca_object$scores <- pca_obj$pca_object$scores[species_keep, , drop = FALSE]
  pca_obj$pca_object$n.obs  <- nrow(pca_obj$pca_object$scores)
  pca_obj
}

# --- Density contours (script 06) ---------------------------------------------

build_funspace_with_n <- function(pca_sub, usage, PCs, n_divisions = 200, threshold = 0.999) {
  if (is.null(pca_sub) || !usage %in% colnames(pca_sub$uses)) {
    return(list(fs = NULL, n_used = 0L))
  }

  gv     <- factor(ifelse(pca_sub$uses[[usage]] == 1, 1, 0), levels = c(0, 1))
  n_used <- sum(gv == "1", na.rm = TRUE)

  if (n_used < 2) return(list(fs = NULL, n_used = n_used))

  fs_obj <- tryCatch(
    funspace(x = pca_sub$pca_object, group.vec = gv, PCs = PCs,
             n_divisions = n_divisions, threshold = threshold),
    error = function(e) NULL
  )

  list(fs = fs_obj, n_used = n_used)
}

extract_contour_df <- function(fs_obj, quant_level = 0.95) {
  if (is.null(fs_obj)) return(NULL)

  grid  <- fs_obj$parameters$evaluation_grid
  z     <- fs_obj$groups[["1"]]$images$noThreshold.quantiles
  if (is.null(z)) return(NULL)

  cl <- grDevices::contourLines(x = sort(unique(grid[, 1])), y = sort(unique(grid[, 2])),
                                z = z, levels = quant_level)
  if (length(cl) == 0) return(NULL)

  purrr::imap_dfr(cl, function(ln, i) tibble(piece = i, x = ln$x, y = ln$y))
}

# Contours of the six realms, one panel per use; dashed = fewer than 10 used species
plot_contours <- function(contours_all, pc_set, PCs, low_n_threshold = 10,
                          fill_alpha = 0.10, linewidth = 0.7) {
  lab_ok  <- paste0("n >= ", low_n_threshold)
  lab_low <- paste0("Low n (< ", low_n_threshold, ")")

  contours_all %>%
    filter(PCset == pc_set, Realm %in% REALMS) %>%
    mutate(
      Usage    = factor(Usage, levels = USAGES),
      Realm    = factor(Realm, levels = REALMS),
      n_status = factor(if_else(low_n_flag, lab_low, lab_ok), levels = c(lab_ok, lab_low))
    ) %>%
    ggplot(aes(x = x, y = y, group = interaction(Realm, piece))) +
    geom_polygon(aes(fill = Realm, colour = Realm, linetype = n_status),
                 alpha = fill_alpha, linewidth = linewidth) +
    scale_fill_manual(values = REALM_PALETTE, drop = FALSE) +
    scale_colour_manual(values = REALM_PALETTE, drop = FALSE) +
    scale_linetype_manual(values = c("solid", "22"), drop = FALSE) +
    facet_wrap(~ Usage, nrow = 1) +
    coord_equal() +
    labs(x = paste0("PC", PCs[1]), y = paste0("PC", PCs[2])) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(), legend.position = "none",
          strip.text = element_text(face = "bold"))
}

# Square limits centred on 0, shared by both axes (a shifted morphospace stays shifted)
get_centered_limits <- function(contours_all, pc_set, pad_frac = 0.05) {
  dat <- contours_all %>% filter(PCset == pc_set)
  m   <- max(abs(c(dat$x, dat$y)), na.rm = TRUE) * (1 + pad_frac)
  list(xlim = c(-m, m), ylim = c(-m, m))
}

# --- Morphospace core (script 09) ---------------------------------------------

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

# Core = part of the 95% contours shared by all realms for a use;
# non-core = part of each realm's contour outside the core
compute_morphospace_core <- function(contours_all, pc_set) {
  dat <- contours_all %>% filter(PCset == pc_set, Realm %in% REALMS)

  per_use <- purrr::map(USAGES, function(u) {
    d_u <- dat %>% filter(Usage == u)

    realm_geom <- purrr::map(REALMS, ~ {
      d_r <- d_u %>% filter(Realm == .x)
      if (nrow(d_r) == 0) NULL else contours_to_sf(d_r)
    })
    names(realm_geom) <- REALMS
    realm_geom <- purrr::compact(realm_geom)

    if (length(realm_geom) < length(REALMS)) {
      warning(u, ": no contour for ", paste(setdiff(REALMS, names(realm_geom)), collapse = ", "),
              "; core computed on the remaining realms", call. = FALSE)
    }

    core      <- polygons_only(Reduce(sf::st_intersection, realm_geom))
    union_all <- polygons_only(Reduce(sf::st_union, realm_geom))
    non_core  <- purrr::map(realm_geom, ~ polygons_only(sf::st_difference(.x, core)))

    area_core  <- as.numeric(sf::st_area(core))
    area_union <- as.numeric(sf::st_area(union_all))

    list(
      use = tibble(Usage = u, n_realms = length(realm_geom), area_core = area_core,
                   area_union = area_union, pct_core = 100 * area_core / area_union),
      realm = tibble(
        Usage         = u,
        Realm         = names(realm_geom),
        area_realm    = purrr::map_dbl(realm_geom, ~ as.numeric(sf::st_area(.x))),
        area_non_core = purrr::map_dbl(non_core, ~ as.numeric(sf::st_area(.x)))
      ) %>%
        left_join(distinct(d_u, Realm, n_used), by = "Realm") %>%
        mutate(pct_realm_in_core = 100 * area_core / area_realm),
      core     = sfc_to_polygon_df(core) %>% mutate(Usage = u),
      non_core = purrr::imap_dfr(non_core, ~ sfc_to_polygon_df(.x) %>% mutate(Realm = .y)) %>%
        mutate(Usage = u),
      core_sf  = core
    )
  })

  out <- purrr::map(c(use = "use", realm = "realm", core = "core", non_core = "non_core"),
                    ~ bind_rows(purrr::map(per_use, .x)))
  out$core_sf <- setNames(purrr::map(per_use, "core_sf"), USAGES)
  out
}

# points_df: one row per Usage x species (x, y); in_core = inside the core of its use
flag_in_core <- function(points_df, core_sf) {
  purrr::map_dfr(names(core_sf), function(u) {
    d_u <- points_df %>% filter(Usage == u)
    if (nrow(d_u) == 0) return(d_u %>% mutate(in_core = logical()))
    pts <- sf::st_as_sf(d_u, coords = c("x", "y"), remove = FALSE)
    d_u %>% mutate(in_core = lengths(sf::st_intersects(pts, core_sf[[u]])) > 0)
  })
}

plot_morphospace_core <- function(core_obj, usage, lims, style) {
  non_core <- core_obj$non_core %>%
    filter(Usage == usage) %>%
    mutate(Realm = factor(Realm, levels = REALMS))
  core <- core_obj$core %>% filter(Usage == usage)

  ggplot() +
    geom_polygon(
      data = non_core,
      aes(x = x, y = y, group = interaction(Realm, poly), subgroup = ring, fill = Realm, colour = Realm),
      alpha = style$non_core_alpha, linewidth = style$non_core_linewidth
    ) +
    geom_polygon(
      data = core,
      aes(x = x, y = y, group = poly, subgroup = ring),
      fill = style$core_fill, colour = style$core_col, linewidth = style$core_linewidth
    ) +
    scale_fill_manual(values = REALM_PALETTE, drop = FALSE) +
    scale_colour_manual(values = scales::alpha(REALM_PALETTE, style$non_core_line_alpha), drop = FALSE) +
    coord_equal(xlim = lims$xlim, ylim = lims$ylim, expand = FALSE, clip = "off")
}

# Realm colours (contour lines) + common core, drawn as a compact key column
plot_realm_legend <- function(core_style, text_pt = TEXT_PT, line_len = 0.5,
                              linewidth = 0.5, key_size = 2, gap = 1.4, pad = 4) {
  n     <- length(REALM_PALETTE)
  lines <- tibble(label = names(REALM_PALETTE), y = -seq_len(n), colour = unname(REALM_PALETTE))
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

# 4D core test (script 08) written in each morphospace panel
core_stats_label <- function(pct, ses, p) {
  ses_txt <- ifelse(is.finite(ses), sprintf("%.1f", ses), "n.a.")
  p_txt   <- ifelse(p < 0.001, "P < 0.001", paste("P =", fmt_p(p)))
  sprintf("Core 4D = %.2f%%\nSES = %s   %s", pct, ses_txt, p_txt)
}

# --- TPD core (script 08) -----------------------------------------------------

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
null_core_tpd <- function(used, sp_cells, quants, n_reps = N_REPS, seed = SEED) {
  purrr::imap(used, function(sp_r, u) {
    pool <- unique(unlist(sp_r, use.names = FALSE))
    message("TPD core null model | ", u, " | pool = ", length(pool), " species | B = ", n_reps)
    set.seed(seed_for(u, seed))
    t(replicate(n_reps, {
      swap <- setNames(sample(pool), pool)
      tpd_core_pct(lapply(sp_r, function(s) tpd_realm_hdr(unname(swap[s]), sp_cells, quants)))
    }))
  })
}

# --- PC score distributions (scripts 07 and 09) -------------------------------

# Ridges of the realms (filled) and of the world (dashed), one panel per axis x use
plot_ridges <- function(scores_realm, scores_world, axes, usages, base_size = 12,
                        ridge_linewidth = 0.5, world_linewidth = 0.5, world_y_offset = 0.5) {
  realm_levels <- c("World", REALMS)

  df_realm <- scores_realm %>%
    mutate(Realm = factor(Realm, levels = realm_levels),
           Usage = factor(Usage, levels = usages),
           Axis  = factor(Axis, levels = axes))

  df_world <- scores_world %>%
    mutate(Realm = factor("World", levels = realm_levels),
           Usage = factor(Usage, levels = usages),
           Axis  = factor(Axis, levels = axes),
           y_num = length(realm_levels) + world_y_offset)

  ggplot() +
    ggridges::geom_density_ridges(
      data = df_realm, aes(x = Score, y = fct_rev(Realm), fill = Realm),
      alpha = 0.90, scale = 1.8, rel_min_height = 0.01, colour = "white", linewidth = ridge_linewidth
    ) +
    ggridges::geom_density_ridges(
      data = df_world, aes(x = Score, y = y_num),
      fill = NA, colour = "grey55", linetype = "dashed", scale = 1.8, rel_min_height = 0.01,
      linewidth = world_linewidth
    ) +
    facet_grid(Axis ~ Usage, scales = "fixed") +
    scale_fill_manual(values = REALM_PALETTE, drop = FALSE) +
    scale_y_discrete(labels = function(x) ifelse(x == "World", "", x),
                     expand = expansion(add = c(0.6, 1.4))) +
    labs(x = "PC score", y = NULL) +
    theme_minimal(base_size = base_size) +
    theme(
      legend.position    = "none",
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_blank(),
      strip.text         = element_text(face = "bold"),
      panel.spacing      = unit(0.9, "lines")
    )
}

# Ridges of one use (rows = axes), x limits of the morphospace, vertical line on 0
# and a small triangle at the right end of the ridges whose mean differs from the
# null model (mean_flags: Usage, Realm, Axis, tri_shape)
plot_core_ridges <- function(scores_realm, scores_world, usage, axes, lims, mean_flags,
                             style, base_size = TEXT_PT) {
  p <- plot_ridges(
    scores_realm %>% filter(Usage == usage, Axis %in% axes),
    scores_world %>% filter(Usage == usage, Axis %in% axes),
    axes, usage, base_size = base_size,
    ridge_linewidth = style$ridge_linewidth, world_linewidth = style$world_linewidth
  ) +
    geom_vline(xintercept = 0, linetype = style$zero_linetype,
               colour = style$zero_col, linewidth = style$zero_linewidth) +
    scale_x_continuous(expand = expansion(0)) +
    coord_cartesian(xlim = lims$xlim, clip = "off")

  # Right end of each ridge as drawn (first ridge layer = realms; realm read from
  # its fill), ignoring the thin tails below 5% of the ridge height
  built     <- ggplot_build(p)
  i_rdg     <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomDensityRidges"), logical(1)))[1]
  ridge_end <- built$data[[i_rdg]] %>%
    left_join(built$layout$layout %>% select(PANEL, Axis), by = "PANEL") %>%
    transmute(Realm = names(REALM_PALETTE)[match(fill, REALM_PALETTE)], Axis = as.character(Axis),
              x, density) %>%
    group_by(Realm, Axis) %>%
    summarise(x_end = max(x[density >= 0.05 * max(density)]), .groups = "drop")

  tri <- mean_flags %>%
    filter(Usage == usage, Axis %in% axes) %>%
    left_join(ridge_end, by = c("Realm", "Axis")) %>%
    mutate(
      x_tri = pmin(x_end + style$tri_dx, lims$xlim[2] + style$tri_dx),
      Usage = factor(Usage, levels = usage),
      Axis  = factor(Axis, levels = axes),
      Realm = factor(Realm, levels = c("World", REALMS))
    )

  p +
    geom_point(
      data = tri, aes(x = x_tri, y = fct_rev(Realm), fill = Realm, shape = tri_shape),
      position = position_nudge(y = style$tri_nudge),
      size = style$tri_size, stroke = style$tri_stroke, colour = style$tri_col, inherit.aes = FALSE
    ) +
    scale_shape_identity()
}

# Mean PC score of each realm with its 95% CI, one row per axis (extra figure)
plot_mean_scores <- function(axes, plot_df, world_means, direction_df) {
  purrr::map(axes, function(ax) {
    first <- ax == axes[1]
    last  <- ax == axes[length(axes)]

    p <- ggplot(plot_df %>% filter(Axis == ax), aes(x = mean, y = Realm, colour = Realm)) +
      geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
      geom_vline(data = world_means %>% filter(Axis == ax), aes(xintercept = world_mean),
                 linetype = "dashed", colour = "grey40", linewidth = 0.5) +
      geom_linerange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.7) +
      geom_point(aes(fill = point_fill), shape = 21, size = 2.2, stroke = 0.8) +
      geom_point(data = direction_df %>% filter(Axis == ax), aes(shape = tri_shape),
                 position = position_nudge(y = 0.32), size = 1.6, fill = "black", colour = "black",
                 show.legend = FALSE) +
      scale_shape_identity() +
      facet_grid(Axis ~ Usage, scales = "fixed") +
      scale_colour_manual(values = REALM_PALETTE, drop = FALSE) +
      scale_fill_manual(values = REALM_PALETTE, na.value = "white", drop = FALSE, guide = "none") +
      labs(x = if (last) "Mean PC score (95% CI)" else NULL, y = NULL) +
      theme_minimal(base_size = 12) +
      theme(legend.position = "none", panel.grid.minor = element_blank(),
            strip.text = element_text(face = "bold"), panel.spacing = unit(0.9, "lines"))

    if (!first) p <- p + theme(strip.text.x = element_blank())
    if (!last)  p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    p
  }) %>%
    patchwork::wrap_plots(ncol = 1) +
    patchwork::plot_annotation(
      caption = "Filled point = different from the null model (P > 0.975 or P < 0.025); ▲ higher / ▼ lower than expected.",
      theme   = theme(plot.caption = element_text(size = 9, colour = "grey40", hjust = 0))
    )
}

# --- Fig. 1 (script 04) -------------------------------------------------------

# Bars of one realm: MRic (% of the global morphospace of the use, grey) and its
# unique part (MUn, realm colour)
plot_realm_bars <- function(df, realm, y_max, col_shared = "grey88", bar_width = 0.6) {
  df_r     <- df %>% filter(Realm == realm)
  col_r    <- REALM_PALETTE[[realm]]
  col_text <- if (realm == "Indo-Malay") "grey15" else "white"

  ggplot(df_r) +
    facet_wrap(~ Realm) +
    geom_col(aes(x = x_use, y = pct_total), fill = col_shared,
             width = bar_width, colour = "white", linewidth = 0.2) +
    geom_col(aes(x = x_use, y = pct_unique), fill = col_r,
             width = bar_width, colour = "white", linewidth = 0.2) +
    geom_text(aes(x = x_use, y = pct_total, label = paste0(round(pct_total, 1), "%")),
              vjust = -0.5, size = TICK_PT / .pt, fontface = "bold", colour = "grey20") +
    geom_text(aes(x = x_use, y = pct_total, label = paste0("n = ", n_sp)),
              vjust = -1.9, size = TICK_PT / .pt, colour = "grey40") +
    geom_text(aes(x = x_use, y = pct_unique, label = paste0(round(pct_unique_realm, 1), "%")),
              vjust = -0.4, size = TICK_PT / .pt, colour = "grey15") +
    scale_x_continuous(breaks = seq_along(USAGES), labels = c("Fisheries", "Aquarium", "Aqua-\nculture", "Game\nfish"),
                       expand = expansion(add = 0.5)) +
    scale_y_continuous(limits = c(0, y_max), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = "% of global") +
    theme_minimal(base_size = TEXT_PT) +
    theme(
      legend.position    = "none",
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x        = element_text(face = "bold", size = TICK_PT, colour = "grey20"),
      axis.text.y        = element_text(size = TICK_PT),
      axis.title.y       = element_text(size = TEXT_PT),
      strip.background   = element_rect(fill = col_r, colour = NA),
      strip.text         = element_text(face = "bold", size = TEXT_PT + 1, colour = col_text,
                                        margin = margin(1.5, 0, 1.5, 0)),
      plot.background    = element_rect(fill = "white", colour = NA),
      plot.margin        = margin(2, 3, 2, 2)
    )
}

# Panel title row (bold, left-aligned)
panel_title <- function(txt) {
  wrap_elements(full = grid::textGrob(
    txt, x = 0, hjust = 0, gp = grid::gpar(fontsize = TITLE_PT, fontface = "bold")
  ))
}

# SES per realm x use (lollipops). Filled symbol = P > 0.975 or P < 0.025.
plot_ses <- function(df, shape = 21, col_stem = "grey75") {
  realm_lv   <- rev(REALMS)
  palette_dk <- setNames(grDevices::rgb(t(grDevices::col2rgb(REALM_PALETTE) * 0.7), maxColorValue = 255),
                         names(REALM_PALETTE))

  df <- df %>%
    mutate(
      point_fill = if_else(null_significant(P), as.character(Realm), NA_character_),
      Realm      = factor(Realm, levels = realm_lv),
      Usage      = factor(Usage, levels = USAGES)
    )

  ggplot(df, aes(x = SES, y = Realm, colour = Realm)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.25) +
    geom_segment(aes(x = 0, xend = SES, yend = Realm), colour = col_stem,
                 linewidth = 0.3, lineend = "round", na.rm = TRUE) +
    geom_point(aes(fill = point_fill), shape = shape, size = 1.4, stroke = 0.5, na.rm = TRUE) +
    facet_grid(. ~ Usage, scales = "fixed") +
    scale_colour_manual(values = palette_dk, drop = FALSE) +
    scale_fill_manual(values = REALM_PALETTE, na.value = "white", drop = FALSE, guide = "none") +
    labs(x = "SES", y = NULL) +
    theme_minimal(base_size = TEXT_PT) +
    theme(
      legend.position = "none",
      panel.grid      = element_blank(),
      axis.text       = element_text(size = TICK_PT),
      strip.text      = element_text(face = "bold", size = TEXT_PT),
      panel.spacing   = unit(4, "mm")
    )
}

# --- Families (scripts 10 and 12) ---------------------------------------------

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
    mutate(pct_sp = 100 * n_sp / n_sp_realm, rank = min_rank(desc(n_sp))) %>%
    filter(n_sp >= min_sp, pct_sp > min_pct) %>%
    arrange(rank, Family, .by_group = TRUE) %>%
    ungroup()
}

endemic_families_by_realm <- function(df, total_label = "All realms") {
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
    mutate(pct_endemic = 100 * n_endemic / n_families,
           Realm       = factor(Realm, levels = c(REALMS, total_label))) %>%
    arrange(Realm)
}

# Null: n_draw species drawn among all species (used or not)
null_endemic_families <- function(df, n_draw, n_reps = N_REPS, seed = SEED) {
  df           <- df %>% filter(!is.na(Family), Family != "")
  species_pool <- unique(df$Species)

  set.seed(seed)
  purrr::map_dfr(seq_len(n_reps), function(b) {
    sp_b <- sample(species_pool, n_draw)
    endemic_families_by_realm(df %>% filter(Species %in% sp_b)) %>% mutate(rep = b)
  })
}

fetch_phylopic_cache <- function(manifest, cache_file) {
  cache    <- if (file.exists(cache_file)) readRDS(cache_file) else list()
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

# x and y in mm (header above y = 0, row i centred at y = -pad - (i - 0.5) * row_h),
# so that every panel shares the same bar scale and row height
realm_family_rows <- function(df_r, x_max, pos) {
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
  tibble(panel_w = max(rows$row_end) + pos$pad,
         panel_h = pos$header_h + 2 * pos$pad + nrow(rows) * pos$row_h)
}

plot_realm_family_bars <- function(df_r, realm, sil_grobs, x_max, pos) {
  fill_col <- REALM_PALETTE[[realm]]
  size     <- realm_family_panel_size(df_r, x_max, pos)
  body_h   <- size$panel_h - pos$header_h
  col_head <- if (realm == "Indo-Malay") "grey15" else "white"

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
    annotate("text", x = pos$pad, y = pos$header_h / 2, label = realm,
             hjust = 0, size = TITLE_PT / .pt, fontface = "bold", colour = col_head) +
    annotate("text", x = size$panel_w - pos$pad, y = pos$header_h / 2,
             label = sprintf("n = %d used species", df_r$n_sp_realm[1]),
             hjust = 1, size = TEXT_PT / .pt, colour = col_head) +
    annotate("segment", x = pos$bar_x, xend = pos$bar_x,
             y = max(df_r$y) + pos$bar_h, yend = min(df_r$y) - pos$bar_h,
             colour = "grey60", linewidth = 0.25) +
    geom_rect(aes(xmin = pos$bar_x, xmax = bar_end, ymin = y - pos$bar_h / 2, ymax = y + pos$bar_h / 2),
              fill = fill_col) +
    geom_text(aes(x = val_x, y = y, label = val_lab, hjust = as.numeric(inside), colour = val_col),
              size = TICK_PT / .pt) +
    geom_text(aes(x = pos$label_x, y = y, label = Family),
              hjust = 0, size = TEXT_PT / .pt, fontface = "bold", colour = "grey10") +
    sil_layers +
    scale_colour_identity() +
    coord_cartesian(xlim = c(0, size$panel_w), ylim = c(-body_h, pos$header_h),
                    expand = FALSE, clip = "off") +
    theme_void()
}

# --- Maps (scripts 04 and 10) -------------------------------------------------

MAP_CRS <- "+proj=robin +lon_0=0 +datum=WGS84 +units=m +no_defs"

# Realm polygons (unions of drainage basins), land and coastlines in Robinson
map_layers <- function() {
  list(
    realms = readRDS("dataPrepared/realms_dissolved.rds") %>%
      mutate(Realm = factor(Realm, levels = REALMS)) %>%
      st_transform(MAP_CRS),
    land = rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>%
      filter(continent != "Antarctica") %>%
      st_transform(MAP_CRS),
    coast = rnaturalearth::ne_coastline(scale = "medium", returnclass = "sf") %>%
      st_crop(xmin = -180, xmax = 180, ymin = -60, ymax = 90) %>%
      st_transform(MAP_CRS) %>%
      filter(as.numeric(st_length(.)) > 3e5)
  )
}

# Map extent (projected) from longitudes at the equator and latitudes on the meridian
map_extent <- function(lon, lat) {
  xy <- st_sfc(st_point(c(lon[1], 0)), st_point(c(lon[2], 0)),
               st_point(c(0, lat[1])), st_point(c(0, lat[2])), crs = 4326) %>%
    st_transform(MAP_CRS) %>%
    st_coordinates()
  list(x = xy[1:2, 1], y = xy[3:4, 2])
}

# --- Layout and saving --------------------------------------------------------

# Fixed (non-panel) extent of a patchwork at a given size, used to size panels 1:1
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

# Saves a figure as PDF (vector, fonts embedded) and PNG (600 dpi)
save_figure <- function(plot, name, width_mm, height_mm, dir = "figures") {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = width_mm, height = height_mm,
         units = "mm", bg = "white", device = cairo_pdf)
  ggsave(file.path(dir, paste0(name, ".png")), plot, width = width_mm, height = height_mm,
         units = "mm", dpi = 600, bg = "white")
}

# --- Tables (script 02) -------------------------------------------------------

to_wide <- function(df, value_col) {
  df %>%
    select(Usage, Realm, all_of(value_col)) %>%
    pivot_wider(names_from = Realm, values_from = all_of(value_col)) %>%
    arrange(Usage)
}
