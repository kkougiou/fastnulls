#' C++17 OpenMP Distance-Matched Null Occurrences
#'
#' Generates spatially structured null occurrence constellations constrained
#' strictly inside accessible area `M` by minimizing empirical pairwise
#' geographic distance divergence (Osborne et al., 2022) in compiled C++17 +
#' OpenMP with \eqn{O(N_{\text{total}})} incremental histogram updates and
#' per-platform `1T == NT` bit-determinism.
#'
#' Supports two explicit variants:
#' \itemize{
#'   \item `"osborne"` (default; pinned Osborne et al., 2022 parity): equal-width
#'     histogram bins over the observed distance range (default `n_bins = 20L`),
#'     +1 Laplace count smoothing per bin, base-10 KL divergence
#'     \eqn{D_{\mathrm{KL}}(P_{\text{obs}} \parallel Q_{\text{sim}})}, species-specific
#'     `inter` sets (each focal species to all heterospecific points), equal
#'     within/between weighting (scaled by `inter_weight`), and greedy
#'     improvement-only proposals stopping after `patience = 10000L`
#'     non-improving iterations or `max_iter`.
#'   \item `"rare_endemic"` (opt-in small-\eqn{n} variant): Jeffreys `+0.5`
#'     count smoothing, adaptive observed-quantile bins
#'     \eqn{\mathrm{clamp}(\lceil\sqrt{m}\rceil, 3, 30)}, mixed local + global
#'     proposals, optional `"jsd"` or normalized 1D `"wasserstein"` divergence,
#'     and optional cooled `"metropolis"` optimization.
#' }
#'
#' @param coords Either a single-species `data.frame`/matrix with columns `x`/`lon`
#'   and `y`/`lat` (`mode = "intra"`), a multi-species `data.frame` containing a
#'   `species` column (`mode = "inter"` or `"inter_sep"`), or a named list of
#'   per-species coordinate tables. Each species requires at least 4 records.
#' @param mask_raster Optional `terra::SpatRaster` defining valid non-`NA` cells
#'   of accessible area `M`. Supply either `mask_raster` or `bg_coords`.
#' @param bg_coords Optional `data.frame`/matrix of valid candidate `(x, y)`
#'   coordinates inside `M` (used when `mask_raster = NULL`).
#' @param mode Distance-matching scope: `"intra"` (single species), `"inter"`
#'   (multi-species intra + per-species heterospecific distance sets), or
#'   `"inter_sep"` (multi-species intra + per-unordered-pair interspecific sets).
#' @param variant `"osborne"` (default; binned KL objective with greedy
#'   proposals following Osborne et al. 2022) or `"rare_endemic"` (adaptive
#'   quantile bins and additional objectives for small samples).
#' @param divergence Distance-distribution objective: `"kl"` (default, required
#'   for `variant = "osborne"`), `"jsd"` (Jensen--Shannon), or `"wasserstein"`
#'   (span-normalized 1D Wasserstein; `variant = "rare_endemic"` only).
#' @param optimizer `"greedy"` (default; improvement-only matching Osborne et al.
#'   2022) or `"metropolis"` (cooled Metropolis; `variant = "rare_endemic"` only).
#' @param n_rep Number of null replicates (default `1L`).
#' @param n_bins Number of core histogram bins (`NULL` defaults to `20L` for
#'   `"osborne"` and adaptive `clamp(ceil(sqrt(m)), 3, 30)` for `"rare_endemic"`).
#' @param patience Stop after `patience` consecutive non-improving iterations
#'   (default `10000L`, matching Osborne et al., 2022).
#' @param max_iter Hard iteration cap per replicate (default `200000L`).
#' @param kl_tol Optional early-stop threshold on the selected objective
#'   (default `0`, disabled). The optimiser stops when the best loss reaches
#'   this threshold, the patience limit is reached, or `max_iter` is reached.
#' @param dedup_cells Logical; if `TRUE`, deduplicates observed conspecific
#'   records to unique candidate cells before computing \eqn{P_{\text{obs}}} and
#'   enforces conspecific cell uniqueness during simulation (allowing
#'   interspecific co-location). If `FALSE` (default), permits repeated records
#'   on the same cell on both observed and simulated sides.
#'   Coordinate pools use the nearest candidate by Haversine distance for
#'   longitude/latitude coordinates and by Euclidean distance for projected
#'   coordinates. Raster masks use the cell containing each record.
#' @param inter_weight Relative weight on the interspecific component relative to
#'   the intraspecific component (default `1.0` = exact 50/50 split).
#' @param is_lonlat Logical indicating geographic longitude/latitude coordinates
#'   (auto-detected from `mask_raster` if `NULL`; defaults to `FALSE` for plain
#'   tables). Geodesic distances use Haversine in metres (`earth_radius_m`).
#' @param earth_radius_m Earth radius in metres for geodesic distances (default
#'   `6378137.0`, matching the WGS84 radius used in `dismo`).
#' @param seed Deterministic integer seed (default `1L`).
#' @param n_threads Integer OpenMP threads across replicates (default `1L`).
#'
#' @return An object of class `"null_distance_matched"` containing `$replicates`
#'   (list of `n_rep` coordinate `data.frame`s with `species`, `x`, `y`,
#'   `pool_row`), `$diagnostics` (`data.frame` with `rep`, `kl_init`, `kl_final`,
#'   `intra_loss`, `inter_loss`, `n_iter`, `stopped_by`, `divergence_final`,
#'   and `binned_divergence`), `$replicate_jaccard`
#'   (mean pairwise cell-set Jaccard overlap across replicates when `n_rep >= 2`),
#'   `$provenance`, and `esmverse_meta_v1`.
#'   KL and Jensen--Shannon scores measure divergence between binned distance
#'   distributions. Wasserstein uses the empirical distances and its
#'   `binned_divergence` is `NA`. `stopped_by` records the iteration cap,
#'   patience, the requested divergence threshold or a zero initial loss.
#' @references
#' Osborne, O. G., Fell, H. G., Atkins, H., van Tol, J., Phillips, D.,
#' Herrera-Alsina, L., Mynard, P., Bocedi, G., Gubry-Rangin, C., Lancaster,
#' L. T., Creer, S., Nangoy, M., Fahri, F., Lupiyaningdyah, P., Sudiana, I. M.,
#' Juliandi, B., Travis, J. M. J., Papadopulos, A. S. T. & Algar, A. C. (2022).
#' Fauxcurrence: simulating multi-species occurrences for null models in species
#' distribution modelling and biogeography. *Ecography*, 2022(7), e05880.
#' <https://doi.org/10.1111/ecog.05880>.
#' @examples
#' r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5000,
#'                  ymin = 0, ymax = 5000, crs = "EPSG:3035")
#' terra::values(r) <- 1
#' pts <- data.frame(x = c(500, 1500, 3500, 4500),
#'                   y = c(500, 2500, 1500, 4500))
#' fx <- null_distance_matched(pts, mask_raster = r, n_rep = 1L,
#'                             max_iter = 50L, patience = 25L, seed = 1L)
#' fx$diagnostics
#' @export
#' @param local_proposals For the rare-endemic variant, draw mixed local
#'   proposals from a spatial hash or retain the legacy national-pool probes
#'   with `"legacy"`. Local candidates lie within the greater of the species'
#'   median observed distance and twice the drawn target distance.
null_distance_matched <- function(
  coords,
  mask_raster = NULL,
  bg_coords = NULL,
  mode = c("intra", "inter", "inter_sep"),
  variant = c("osborne", "rare_endemic"),
  divergence = c("kl", "jsd", "wasserstein"),
  optimizer = c("greedy", "metropolis"),
  n_rep = 1L,
  n_bins = NULL,
  patience = 10000L,
  max_iter = 200000L,
  kl_tol = 0,
  dedup_cells = FALSE,
  inter_weight = 1.0,
  is_lonlat = NULL,
  earth_radius_m = 6378137.0,
  seed = 1L,
  n_threads = 1L,
  local_proposals = c("spatial_hash", "legacy")
) {
  mode <- match.arg(mode)
  variant <- match.arg(variant)
  divergence <- match.arg(divergence)
  optimizer <- match.arg(optimizer)
  local_proposals <- match.arg(local_proposals)

  if (variant == "osborne" && (divergence != "kl" || optimizer != "greedy")) {
    stop(
      "`variant = 'osborne'` requires `divergence = 'kl'` and `optimizer = 'greedy'` for Osborne et al. (2022) parity; use `variant = 'rare_endemic'` for alternative objectives/optimisers.",
      call. = FALSE
    )
  }
  n_rep <- .fnull_validate_int_scalar(n_rep, "n_rep", 1L)
  patience <- .fnull_validate_int_scalar(patience, "patience", 1L)
  max_iter <- .fnull_validate_int_scalar(max_iter, "max_iter", 1L)
  nt <- .fnull_resolve_threads(n_threads)
  if (!is.null(n_bins)) {
    n_bins <- .fnull_validate_int_scalar(n_bins, "n_bins", 2L)
  }
  if (!is.numeric(kl_tol) || length(kl_tol) != 1L || !is.finite(kl_tol) || kl_tol < 0) {
    stop("`kl_tol` must be a single non-negative finite number.", call. = FALSE)
  }
  if (
    !is.numeric(inter_weight) ||
      length(inter_weight) != 1L ||
      !is.finite(inter_weight) ||
      inter_weight < 0
  ) {
    stop("`inter_weight` must be a non-negative finite number.", call. = FALSE)
  }

  # Extract candidate pool inside M
  pool_cell_ids <- NULL
  if (!is.null(mask_raster)) {
    if (!inherits(mask_raster, "SpatRaster")) {
      stop("`mask_raster` must be a `terra::SpatRaster`.", call. = FALSE)
    }
    r1 <- mask_raster[[1L]]
    vals <- terra::values(r1, mat = FALSE)
    vc <- which(is.finite(vals))
    if (length(vc) < 4L) {
      stop("`mask_raster` has fewer than 4 valid non-NA cells.", call. = FALSE)
    }
    pxy <- terra::xyFromCell(r1, vc)
    pool_x <- as.numeric(pxy[, 1L])
    pool_y <- as.numeric(pxy[, 2L])
    pool_cell_ids <- as.integer(vc)
    if (is.null(is_lonlat)) is_lonlat <- isTRUE(terra::is.lonlat(r1))
  } else if (!is.null(bg_coords)) {
    bdf <- as.data.frame(bg_coords)
    xc <- intersect(c("x", "lon", "longitude"), names(bdf))[1L]
    yc <- intersect(c("y", "lat", "latitude"), names(bdf))[1L]
    if (is.na(xc) || is.na(yc)) {
      if (ncol(bdf) >= 2L) {
        xc <- names(bdf)[1L]
        yc <- names(bdf)[2L]
      } else {
        stop("`bg_coords` must contain coordinate columns (`x`/`y` or `lon`/`lat`).", call. = FALSE)
      }
    }
    ok <- is.finite(bdf[[xc]]) & is.finite(bdf[[yc]])
    pool_x <- as.numeric(bdf[[xc]][ok])
    pool_y <- as.numeric(bdf[[yc]][ok])
    pool_cell_ids <- which(ok)
    if (isTRUE(dedup_cells)) {
      # Canonicalise duplicate finite coordinate pairs so dedup_cells enforces spatial uniqueness
      coord_key <- paste0(sprintf("%.15g", pool_x), "|", sprintf("%.15g", pool_y))
      keep_u <- !duplicated(coord_key)
      pool_x <- pool_x[keep_u]
      pool_y <- pool_y[keep_u]
      pool_cell_ids <- pool_cell_ids[keep_u]
    }
    if (length(pool_x) < 4L) {
      stop("`bg_coords` has fewer than 4 unique finite candidate points.", call. = FALSE)
    }
    if (is.null(is_lonlat)) is_lonlat <- FALSE
  } else {
    stop("Supply either `mask_raster` or `bg_coords` to define accessible area `M`.", call. = FALSE)
  }
  is_lonlat <- isTRUE(is_lonlat)

  # Parse observed coordinates (single- or multi-species)
  parse_xy_df <- function(obj) {
    df <- as.data.frame(obj)
    xc <- intersect(c("x", "lon", "longitude"), names(df))[1L]
    yc <- intersect(c("y", "lat", "latitude"), names(df))[1L]
    if (is.na(xc) || is.na(yc)) {
      num_c <- names(df)[vapply(df, is.numeric, logical(1))]
      if (length(num_c) < 2L) {
        stop("Coordinate table must have 2 numeric coordinate columns.", call. = FALSE)
      }
      xc <- num_c[1L]
      yc <- num_c[2L]
    }
    ok <- is.finite(df[[xc]]) & is.finite(df[[yc]])
    data.frame(x = as.numeric(df[[xc]][ok]), y = as.numeric(df[[yc]][ok]), stringsAsFactors = FALSE)
  }

  sp_list <- list()
  if (is.list(coords) && !is.data.frame(coords)) {
    sp_nms <- names(coords)
    if (is.null(sp_nms) || any(!nzchar(sp_nms))) {
      sp_nms <- paste0("sp", seq_along(coords))
    }
    for (i in seq_along(coords)) {
      sp_list[[sp_nms[i]]] <- parse_xy_df(coords[[i]])
    }
  } else {
    df_in <- as.data.frame(coords)
    if ("species" %in% names(df_in)) {
      sp_col <- as.character(df_in$species)
      ok_sp <- !is.na(sp_col) & nzchar(sp_col)
      df_in <- df_in[ok_sp, , drop = FALSE]
      sp_col <- sp_col[ok_sp]
      for (sn in unique(sp_col)) {
        sp_list[[sn]] <- parse_xy_df(df_in[
          sp_col == sn,
          setdiff(names(df_in), "species"),
          drop = FALSE
        ])
      }
    } else {
      sp_list[["species_1"]] <- parse_xy_df(df_in)
    }
  }

  n_species <- length(sp_list)
  sp_names <- names(sp_list)
  if (mode %in% c("inter", "inter_sep") && n_species < 2L) {
    stop("`mode = 'inter'` / `'inter_sep'` requires at least 2 species.", call. = FALSE)
  }
  if (mode == "intra" && n_species > 1L) {
    warning(
      "Multiple species supplied with `mode = 'intra'`; simulating each species independently without interspecific coupling.",
      call. = FALSE
    )
  }

  # Match observed deduplication unit identically to simulated dedup_cells
  obs_x_v <- numeric(0)
  obs_y_v <- numeric(0)
  obs_sp_v <- integer(0)
  n_obs_input <- vapply(sp_list, nrow, integer(1))
  observed_pool_rows <- vector("list", n_species)
  names(observed_pool_rows) <- sp_names
  for (s in seq_len(n_species)) {
    xy_s <- sp_list[[s]]
    if (isTRUE(dedup_cells)) {
      if (!is.null(mask_raster)) {
        c_hit <- terra::cellFromXY(mask_raster[[1L]], as.matrix(xy_s[, c("x", "y")]))
        ok_c <- !is.na(c_hit) & (c_hit %in% pool_cell_ids)
        c_hit <- c_hit[ok_c]
        keep <- !duplicated(c_hit)
        c_u <- c_hit[keep]
        observed_pool_rows[[s]] <- match(c_u, pool_cell_ids)
        xy_snapped <- terra::xyFromCell(mask_raster[[1L]], c_u)
        xy_s <- data.frame(
          x = as.numeric(xy_snapped[, 1L]),
          y = as.numeric(xy_snapped[, 2L]),
          stringsAsFactors = FALSE
        )
      } else {
        # Snap to nearest pool point & deduplicate
        snapped <- unique(fauxcurrence_nearest_pool_cpp(xy_s$x, xy_s$y, pool_x, pool_y, is_lonlat))
        observed_pool_rows[[s]] <- snapped
        xy_s <- data.frame(x = pool_x[snapped], y = pool_y[snapped], stringsAsFactors = FALSE)
      }
    }
    if (nrow(xy_s) < 4L) {
      stop(
        sprintf(
          "Species '%s' has fewer than 4 usable occurrences (%d); `null_distance_matched()` requires >= 4.",
          sp_names[s],
          nrow(xy_s)
        ),
        call. = FALSE
      )
    }
    if (isTRUE(dedup_cells) && nrow(xy_s) > length(pool_x)) {
      stop(
        sprintf(
          "Species '%s' requires %d unique cells but pool has only %d valid cells.",
          sp_names[s],
          nrow(xy_s),
          length(pool_x)
        ),
        call. = FALSE
      )
    }
    obs_x_v <- c(obs_x_v, xy_s$x)
    obs_y_v <- c(obs_y_v, xy_s$y)
    obs_sp_v <- c(obs_sp_v, rep(as.integer(s), nrow(xy_s)))
  }

  mode_code <- switch(mode, intra = 0L, inter = 1L, inter_sep = 2L)
  variant_code <- if (variant == "osborne") 0L else 1L
  div_code <- switch(divergence, kl = 0L, jsd = 1L, wasserstein = 2L)
  opt_code <- if (optimizer == "greedy") 0L else 1L
  nb_use <- if (is.null(n_bins)) {
    if (variant == "osborne") 20L else 0L
  } else {
    max(2L, as.integer(n_bins))
  }

  raw <- fauxcurrence_sim_cpp(
    obs_x = obs_x_v,
    obs_y = obs_y_v,
    obs_sp = obs_sp_v,
    pool_x = pool_x,
    pool_y = pool_y,
    n_species = as.integer(n_species),
    mode_code = mode_code,
    variant_code = variant_code,
    div_code = div_code,
    opt_code = opt_code,
    n_rep = n_rep,
    n_bins = nb_use,
    patience = patience,
    max_iter = max_iter,
    kl_tol = as.numeric(kl_tol),
    dedup_cells = isTRUE(dedup_cells),
    inter_weight = as.numeric(inter_weight),
    is_lonlat = is_lonlat,
    earth_radius_m = as.numeric(earth_radius_m),
    seed = as.integer(seed),
    n_threads = nt,
    spatial_hash = identical(local_proposals, "spatial_hash")
  )

  stop_labels <- c("max_iter", "patience", "kl_tol", "zero_init")
  sp_rep_vec <- sp_names[obs_sp_v]
  reps <- lapply(seq_len(n_rep), function(r) {
    pi <- as.integer(raw$pool_idx[, r])
    data.frame(
      species = sp_rep_vec,
      x = pool_x[pi],
      y = pool_y[pi],
      pool_row = pi,
      cell = pool_cell_ids[pi],
      stringsAsFactors = FALSE
    )
  })

  # Replicate spatial-diversity diagnostic (mean pairwise Jaccard of simulated cell sets, Osborne et al. 2022)
  rep_jaccard <- NA_real_
  if (n_rep >= 2L) {
    sets <- lapply(seq_len(n_rep), function(r) unique(raw$pool_idx[, r]))
    j_vals <- numeric(0)
    max_pairs <- min(n_rep, 50L)
    for (a in seq_len(max_pairs - 1L)) {
      for (b in (a + 1L):max_pairs) {
        inter_n <- length(intersect(sets[[a]], sets[[b]]))
        union_n <- length(union(sets[[a]], sets[[b]]))
        j_vals <- c(j_vals, if (union_n > 0L) inter_n / union_n else 0.0)
      }
    }
    rep_jaccard <- mean(j_vals)
    if (is.finite(rep_jaccard) && rep_jaccard > 0.5) {
      warning(
        sprintf(
          "Simulated distance-matched replicates show high spatial overlap (mean pairwise Jaccard = %.3f); strongly constrained geometries can underestimate null significance (Osborne et al., 2022).",
          rep_jaccard
        ),
        call. = FALSE
      )
    }
  }

  diag_df <- data.frame(
    rep = seq_len(n_rep),
    kl_init = as.numeric(raw$kl_init),
    kl_final = as.numeric(raw$kl_final),
    intra_loss = as.numeric(raw$intra_loss),
    inter_loss = as.numeric(raw$inter_loss),
    n_iter = as.integer(raw$n_iter),
    stopped_by = stop_labels[as.integer(raw$stopped_by) + 1L],
    divergence_final = as.numeric(raw$kl_final),
    binned_divergence = if (divergence == "wasserstein") {
      rep(NA_real_, n_rep)
    } else {
      as.numeric(raw$kl_final)
    },
    stringsAsFactors = FALSE
  )

  out <- structure(
    list(
      replicates = reps,
      diagnostics = diag_df,
      replicate_jaccard = rep_jaccard,
      provenance = list(
        stage = "distance_matched",
        null_family = "presence",
        mode = mode,
        variant = variant,
        divergence = divergence,
        optimizer = optimizer,
        n_species = n_species,
        species_names = sp_names,
        n_obs_input = n_obs_input,
        n_obs_used = as.integer(table(factor(sp_rep_vec, levels = sp_names))),
        observed_pool_rows = observed_pool_rows,
        n_pool = length(pool_x),
        n_rep = n_rep,
        n_bins = nb_use,
        patience = patience,
        max_iter = max_iter,
        dedup_cells = isTRUE(dedup_cells),
        inter_weight = as.numeric(inter_weight),
        is_lonlat = is_lonlat,
        earth_radius_m = as.numeric(earth_radius_m),
        preserved = c("binned_pairwise_distance_distribution", "accessible_area_M"),
        seed = as.integer(seed)
      )
    ),
    class = "null_distance_matched"
  )
  if (variant == "rare_endemic" && local_proposals == "spatial_hash") {
    out$provenance$local_proposals <- local_proposals
  }
  .fnull_attach_esm_meta(
    out,
    function_name = "null_distance_matched",
    engine_used = paste0("distance_matched_", variant),
    n_threads = nt,
    seed = as.integer(seed),
    null_method = "distance_matched",
    parity_ref = if (variant == "osborne") "Osborne et al. (2022)" else "ESM-verse rare_endemic",
    extra = list(
      null_family = "presence",
      variant = variant,
      mode = mode,
      divergence = divergence,
      optimizer = optimizer
    )
  )
}

#' @export
print.null_distance_matched <- function(x, ...) {
  p <- x$provenance
  cat(sprintf(
    "<null_distance_matched> mode='%s' | variant='%s' (%s/%s) | %d sp, %d rep(s)\n",
    p$mode,
    p$variant,
    p$divergence,
    p$optimizer,
    p$n_species,
    p$n_rep
  ))
  cat(sprintf(
    "  Loss: init median=%.4f -> final median=%.4f | median iter=%d\n",
    stats::median(x$diagnostics$kl_init, na.rm = TRUE),
    stats::median(x$diagnostics$kl_final, na.rm = TRUE),
    as.integer(round(stats::median(x$diagnostics$n_iter, na.rm = TRUE)))
  ))
  if (is.finite(x$replicate_jaccard)) {
    cat(sprintf("  Replicate spatial overlap (mean pairwise Jaccard)=%.3f\n", x$replicate_jaccard))
  }
  invisible(x)
}
