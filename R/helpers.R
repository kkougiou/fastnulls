# Internal helpers copied with provenance for fastnulls

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0L) a else b

# Provenance: copied from fastesm@2055c58:R/null_geo.R:2-8 and fastbiodiv@63b61f4:R/randomize.R:2-8
.fnull_validate_int_scalar <- function(val, name, min_val = 1L) {
  if (!is.numeric(val) || length(val) != 1L || !is.finite(val) ||
      val != floor(val) || val < min_val || val > .Machine$integer.max) {
    stop(sprintf("`%s` must be a single finite integer >= %d.", name, as.integer(min_val)), call. = FALSE)
  }
  as.integer(val)
}

# Boolean environment-flag parser (treats "0"/"false"/"f"/"no"/"off"/"" as FALSE)
.fnull_env_flag_true <- function(name) {
  val <- tolower(trimws(Sys.getenv(name, "")))
  nzchar(val) && !(val %in% c("0", "false", "f", "no", "off"))
}

# Zero-`parallel:::` PSOCK worker detector
.fnull_is_psock_worker <- function() {
  if (.fnull_env_flag_true("ESMVERSE_PSOCK_WORKER")) return(TRUE)
  cmd <- commandArgs(trailingOnly = FALSE)
  any(grepl("RSOCK", cmd, fixed = TRUE)) || any(startsWith(cmd, "MASTER="))
}

# Central PSOCK 1-thread & CRAN <= 2 core-cap thread resolver
.fnull_resolve_threads <- function(n_threads = 1L) {
  nt <- .fnull_validate_int_scalar(n_threads, "n_threads", 1L)
  if (.fnull_is_psock_worker()) {
    return(1L)
  }
  if (.fnull_env_flag_true("_R_CHECK_LIMIT_CORES_") &&
      !identical(tolower(trimws(Sys.getenv("NOT_CRAN", ""))), "true")) {
    nt <- min(nt, 2L)
  }
  nt
}

# Provenance: copied from fastesm@2055c58:R/fastesm-package.R:46-58
.fnull_with_seed <- function(seed, expr) {
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(expr)
}

# Provenance: copied from fastesm@2055c58:R/fastesm-package.R:285-291
.fnull_digest_hex <- function(obj) {
  raw_b <- serialize(obj, connection = NULL, version = 3L)
  tf <- tempfile(pattern = "fesm_dig_", fileext = ".bin")
  on.exit(unlink(tf), add = TRUE)
  writeBin(raw_b, tf)
  unname(as.character(tools::md5sum(tf)))
}

# Provenance: copied from fastbiodiv@63b61f4:R/cube_io.R:5-22
.fnull_projected_linear_unit_m <- function(r, context = "Projected SpatRaster") {
  if (isTRUE(terra::is.lonlat(r))) return(NA_real_)
  crs_s <- tryCatch(as.character(terra::crs(r))[1L], error = function(e) "")
  if (is.na(crs_s) || !nzchar(trimws(crs_s))) {
    stop(sprintf(
      "%s has an empty CRS; cannot resolve metric linear units. Assign a valid projected CRS or pass explicit `cell_area_km2`.",
      context
    ), call. = FALSE)
  }
  lu <- suppressWarnings(tryCatch(as.numeric(terra::linearUnits(r))[1L], error = function(e) NA_real_))
  if (!is.finite(lu) || lu <= 0) {
    stop(sprintf(
      "%s has unresolved or non-positive linear units (%s); assign a projected CRS with explicit linear units or pass explicit `cell_area_km2`.",
      context, as.character(lu)
    ), call. = FALSE)
  }
  lu
}

# Provenance: copied from fastbiodiv@63b61f4:R/cube_io.R:25-100
.fnull_grid_metrics <- function(r,
                                valid_cells = NULL,
                                cell_area_km2 = NULL,
                                context = "SpatRaster",
                                compute_area = TRUE) {
  r1 <- r[[1L]]
  H <- terra::nrow(r1)
  W <- terra::ncol(r1)
  nc_tot <- terra::ncell(r1)
  ext_v <- as.vector(terra::ext(r1))
  crs_s <- terra::crs(r1)
  res_v <- as.numeric(terra::res(r1))
  is_ll <- isTRUE(terra::is.lonlat(r1))

  if (is_ll) {
    y_rows <- terra::yFromRow(r1, seq_len(H))
    dy_m <- res_v[2L] * 111320.0
    dx_row_m <- res_v[1L] * 111320.0 * pmax(0.05, cos(y_rows * pi / 180.0))
    lu <- NA_real_
  } else if (is.null(cell_area_km2)) {
    lu <- .fnull_projected_linear_unit_m(r1, context = context)
    dy_m <- res_v[2L] * lu
    dx_row_m <- rep(res_v[1L] * lu, H)
  } else {
    lu <- suppressWarnings(tryCatch(as.numeric(terra::linearUnits(r1))[1L], error = function(e) NA_real_))
    if (!is.finite(lu) || lu <= 0) lu <- NA_real_
    dy_m <- if (is.finite(lu)) res_v[2L] * lu else NA_real_
    dx_row_m <- if (is.finite(lu)) rep(res_v[1L] * lu, H) else rep(NA_real_, H)
  }

  area_vec <- NULL
  area_mode <- NULL
  if (isTRUE(compute_area)) {
    n_out <- if (is.null(valid_cells)) nc_tot else length(valid_cells)
    if (is.null(cell_area_km2)) {
      if (is_ll) {
        cs <- terra::values(terra::cellSize(r1, unit = "km"), mat = FALSE)
        area_vec <- if (is.null(valid_cells)) as.numeric(cs) else as.numeric(cs[valid_cells])
        area_mode <- "geographic_per_cell"
      } else {
        a_one <- (dx_row_m[1L] * dy_m) / 1e6
        area_vec <- rep(a_one, n_out)
        area_mode <- "projected_constant"
      }
    } else if (length(cell_area_km2) == 1L) {
      area_vec <- rep(as.numeric(cell_area_km2), n_out)
      area_mode <- "user_scalar"
    } else if (length(cell_area_km2) == n_out) {
      area_vec <- as.numeric(cell_area_km2)
      area_mode <- "user_vector"
    } else {
      stop(sprintf(
        "`cell_area_km2` length (%d) must be 1 or match target cell count (%d).",
        length(cell_area_km2), n_out
      ), call. = FALSE)
    }
    if (any(!is.finite(area_vec) | area_vec <= 0)) {
      stop("`cell_area_km2` must contain strictly positive finite values.", call. = FALSE)
    }
  }

  list(
    H             = as.integer(H),
    W             = as.integer(W),
    ncell         = as.numeric(nc_tot),
    ext           = ext_v,
    crs           = crs_s,
    res_xy        = res_v,
    is_lonlat     = is_ll,
    linear_unit_m = lu,
    dx_row_m      = as.numeric(dx_row_m),
    dy_m          = as.numeric(dy_m),
    area_km2      = area_vec,
    area_mode     = area_mode
  )
}

# Provenance: copied & adapted (cube/slice branch -> informative error pointing to fastbiodiv::biodiv_unpack())
# from fastbiodiv@63b61f4:R/randomize.R:12-87
.fnull_as_site_species_matrix <- function(x, binary = TRUE) {
  if (inherits(x, "esmverse_bitmat_v1")) {
    if (!isTRUE(binary)) stop("Packed bit matrices support binary null methods only.", call. = FALSE)
    .fnull_validate_bitmat(x)
    grid <- x$grid_meta
    area <- grid$cell_area_vec_km2
    if (is.null(area)) area <- grid$cell_area_km2
    if (is.null(area)) area <- 1
    if (!(length(area) %in% c(1L, x$n_sites)) || any(!is.finite(area) | area <= 0)) {
      stop("Packed bit matrix cell areas must be positive and match its sites.", call. = FALSE)
    }
    return(list(mat = x, grid_meta = grid, valid_cells = grid$valid_cells, r_tmpl = NULL,
                species = x$species_names, sites = x$site_names, is_binary = TRUE,
                admissible_from_na = NULL, cell_area_km2 = rep_len(area, x$n_sites)))
  }
  grid_meta <- NULL
  valid_cells <- NULL
  r_tmpl <- NULL
  sp_names <- NULL
  site_names <- NULL

  if (inherits(x, "esm_cube") || inherits(x, "biodiv_slice") ||
      (is.character(x) && length(x) == 1L && dir.exists(x))) {
    stop(
      "`fastnulls` operates directly on matrices, data.frames, or `terra::SpatRaster` objects. Convert `esm_cube` / `biodiv_slice` inputs first using `fastbiodiv::biodiv_unpack()` (or `fastbiodiv::biodiv_to_raster()` for spatially constrained tiling/swaps).",
      call. = FALSE
    )
  }
  if (inherits(x, "SpatRaster")) {
    r_tmpl <- x[[1L]]
    vals <- terra::values(x, mat = TRUE)
    storage.mode(vals) <- "double"
    # Check before dropping empty cells so an infinite layer cannot disappear as sea.
    if (any(is.infinite(vals))) {
      stop("Raster `x` contains Inf or -Inf. Supply finite values or missing cells.", call. = FALSE)
    }
    # Eligible sites = cells with at least one non-NA layer (all-NA sea/mask cells excluded as structural NA)
    has_any <- rowSums(is.finite(vals)) > 0L
    valid_cells <- which(has_any)
    if (!length(valid_cells)) stop("`SpatRaster` contains no finite cells.", call. = FALSE)
    M_raw <- vals[valid_cells, , drop = FALSE]
    # preserve species-specific structural NAs as an automatic admissible_mask!
    adm_from_na <- if (any(!is.finite(M_raw))) {
      matrix(as.integer(is.finite(M_raw)), nrow = nrow(M_raw), ncol = ncol(M_raw),
             dimnames = list(NULL, names(x)))
    } else NULL
    M <- M_raw
    if (isTRUE(binary)) {
      M <- matrix(as.integer(is.finite(M_raw) & M_raw > 0), nrow = nrow(M_raw), ncol = ncol(M_raw),
                  dimnames = list(NULL, names(x)))
    }
    sp_names <- names(x)
    # inherit exact real km^2 cell areas (incl. lon/lat per-cell areas) matching biodiv_as_cube()!
    gm_info <- .fnull_grid_metrics(
      x, valid_cells = valid_cells, cell_area_km2 = NULL,
      context = "SpatRaster `x`", compute_area = TRUE
    )
    av <- as.numeric(gm_info$area_km2)
    grid_meta <- list(
      nrow               = gm_info$H,
      ncol               = gm_info$W,
      ext                = gm_info$ext,
      crs                = gm_info$crs,
      valid_cells        = valid_cells,
      cell_area_km2      = av,
      cell_area_vec_km2  = av,
      mean_cell_area_km2 = mean(av, na.rm = TRUE),
      area_mode          = gm_info$area_mode
    )
    return(list(mat = M, grid_meta = grid_meta, valid_cells = valid_cells, r_tmpl = r_tmpl,
                species = sp_names, sites = NULL, is_binary = isTRUE(binary),
                admissible_from_na = adm_from_na, cell_area_km2 = av))
  }
  if (is.matrix(x) || is.data.frame(x)) {
    M <- as.matrix(x)
    # Empty axes cannot be labelled or packed as a community.
    if (nrow(M) == 0L || ncol(M) == 0L) {
      stop("`x` must contain at least one site and one species.", call. = FALSE)
    }
    if (isTRUE(binary) && !is.numeric(M) && !is.logical(M)) {
      stop("Binary `x` must contain numeric or logical entries.", call. = FALSE)
    }
    if (is.numeric(M) && any(is.infinite(M))) {
      stop("Matrix `x` contains Inf or -Inf. Supply finite values.", call. = FALSE)
    }
    sp_names <- colnames(M)
    if (is.null(sp_names)) sp_names <- paste0("sp", seq_len(ncol(M)))
    site_names <- rownames(M)
    if (isTRUE(binary)) {
      if (anyNA(M)) stop("Binary randomization does not allow NA entries in matrix `x`; remove structural NA rows/cols or encode forbidden cells via `admissible_mask`.", call. = FALSE)
      M <- matrix(as.integer(M > 0), nrow = nrow(M), ncol = ncol(M),
                  dimnames = list(site_names, sp_names))
    }
    return(list(mat = M, grid_meta = NULL, valid_cells = NULL, r_tmpl = NULL,
                species = sp_names, sites = site_names, is_binary = isTRUE(binary),
                admissible_from_na = NULL, cell_area_km2 = rep(1.0, nrow(M))))
  }
  stop("`x` must be a matrix, data.frame, or `terra::SpatRaster` (convert `esm_cube`/`biodiv_slice` inputs with `fastbiodiv::biodiv_unpack()`).", call. = FALSE)
}

# Provenance: copied verbatim from fastbiodiv@63b61f4:R/canape.R:2-192
.fnull_prepare_site_groups <- function(site_groups,
                                       n_cells,
                                       occ_rows,
                                       grid_meta = NULL,
                                       r_tmpl = NULL,
                                       valid_cells = NULL,
                                       warn_singletons = TRUE) {
  if (is.null(site_groups)) {
    return(list(
      group_mode    = 0L,
      mode_label    = "unconstrained",
      site_groups0  = integer(0),
      n_site_groups = 0L,
      occ_x         = numeric(0),
      occ_y         = numeric(0),
      tile_dx       = 0.0,
      tile_dy       = 0.0
    ))
  }

  # Strictly reject defunct distance-decay swap weights (nullcat 0.3.0 / PRIOR_ART Claim 6)
  if (inherits(site_groups, "dist") || is.matrix(site_groups)) {
    stop(
      "Distance-decay or pairwise swap-weight matrices are not supported in `site_groups` (connected weight graphs mix asymptotically to the unconstrained null; see `nullcat 0.3.0`). Supply a static stratum vector or `list(mode = 'random_grid' | 'random_hex', ...)`.",
      call. = FALSE
    )
  }

  if (is.list(site_groups) && !is.data.frame(site_groups)) {
    nms <- names(site_groups)
    if (is.null(nms) || any(!nzchar(nms))) {
      stop("List `site_groups` must be a named list specifying `mode` and `cell_size` or `n_tiles`.", call. = FALSE)
    }
    disallowed <- intersect(nms, c("wt_row", "wt_col", "weights", "weight", "decay", "distance_decay", "dist_mat"))
    if (length(disallowed) > 0L) {
      stop(sprintf(
        "Distance-decay / swap-weight option(s) (%s) are not supported in `site_groups` (deprecated in `nullcat 0.3.0` because connected weight graphs converge to the unconstrained null).",
        paste(disallowed, collapse = ", ")
      ), call. = FALSE)
    }
    unknown <- setdiff(nms, c("mode", "cell_size", "n_tiles"))
    if (length(unknown) > 0L) {
      stop(sprintf("Unknown field(s) in `site_groups`: %s. Allowed fields: `mode`, `cell_size`, `n_tiles`.",
                   paste(unknown, collapse = ", ")), call. = FALSE)
    }
    mode <- site_groups$mode
    if (!is.character(mode) || length(mode) != 1L || is.na(mode) || !(mode %in% c("random_grid", "random_hex"))) {
      stop("`site_groups$mode` must be either `'random_grid'` or `'random_hex'`.", call. = FALSE)
    }
    has_cs <- !is.null(site_groups$cell_size)
    has_nt <- !is.null(site_groups$n_tiles)
    if (!has_cs && !has_nt) {
      stop("Random tiling `site_groups` must specify `cell_size` or `n_tiles`.", call. = FALSE)
    }
    if (has_cs) {
      cs <- site_groups$cell_size
      if (!is.numeric(cs) || !(length(cs) %in% c(1L, 2L)) || any(!is.finite(cs)) || any(cs <= 0)) {
        stop("`site_groups$cell_size` must contain strictly positive finite numeric value(s).", call. = FALSE)
      }
      if (mode == "random_hex" && length(cs) != 1L) {
        stop("`site_groups$cell_size` must be a single positive scalar when `mode = 'random_hex'`.", call. = FALSE)
      }
    }
    if (has_nt) {
      nt <- site_groups$n_tiles
      if (!is.numeric(nt) || length(nt) != 1L || !is.finite(nt) || nt < 1 || nt != floor(nt)) {
        stop("`site_groups$n_tiles` must be a single positive integer.", call. = FALSE)
      }
    }

    # Resolve occupied-cell planar coordinates
    occ_x <- numeric(0)
    occ_y <- numeric(0)
    res_xy <- c(1.0, 1.0)
    if (!is.null(r_tmpl) && !is.null(valid_cells)) {
      res_xy <- as.numeric(terra::res(r_tmpl))
      if (length(occ_rows) > 0L) {
        xy <- terra::xyFromCell(r_tmpl, valid_cells[occ_rows])
        occ_x <- as.numeric(xy[, 1L])
        occ_y <- as.numeric(xy[, 2L])
      }
    } else if (!is.null(grid_meta) && !is.null(grid_meta$valid_cells) &&
               !is.null(grid_meta$ext) && !is.null(grid_meta$nrow) && !is.null(grid_meta$ncol)) {
      nc_g <- as.integer(grid_meta$ncol)
      nr_g <- as.integer(grid_meta$nrow)
      ext_v <- as.numeric(grid_meta$ext)
      dx_g <- (ext_v[2L] - ext_v[1L]) / nc_g
      dy_g <- (ext_v[4L] - ext_v[3L]) / nr_g
      res_xy <- c(dx_g, dy_g)
      if (length(occ_rows) > 0L) {
        vc_occ <- as.integer(grid_meta$valid_cells[occ_rows])
        r0 <- (vc_occ - 1L) %/% nc_g
        c0 <- (vc_occ - 1L) %% nc_g
        occ_x <- ext_v[1L] + (c0 + 0.5) * dx_g
        occ_y <- ext_v[4L] - (r0 + 0.5) * dy_g
      }
    } else {
      stop(
        "Per-replicate random tiling (`site_groups$mode = 'random_grid' | 'random_hex'`) requires spatial coordinates from a `SpatRaster` or `grid_meta`.",
        call. = FALSE
      )
    }
    if (length(occ_x) > 0L && (any(!is.finite(occ_x)) || any(!is.finite(occ_y)))) {
      stop("Non-finite spatial coordinates detected for random tiling `site_groups`.", call. = FALSE)
    }

    if (has_cs) {
      cs <- as.numeric(site_groups$cell_size)
      tile_dx <- cs[1L]
      tile_dy <- if (length(cs) == 2L) cs[2L] else cs[1L]
    } else {
      span_x <- if (length(occ_x) > 0L) (max(occ_x) - min(occ_x) + abs(res_xy[1L])) else abs(res_xy[1L])
      span_y <- if (length(occ_y) > 0L) (max(occ_y) - min(occ_y) + abs(res_xy[2L])) else abs(res_xy[2L])
      area_bbox <- max(1e-12, span_x * span_y)
      nt_d <- as.numeric(site_groups$n_tiles)
      if (mode == "random_grid") {
        tile_dx <- sqrt(area_bbox / nt_d)
        tile_dy <- tile_dx
      } else {
        tile_dx <- sqrt(area_bbox / (nt_d * sqrt(3.0) / 2.0))
        tile_dy <- tile_dx
      }
    }

    return(list(
      group_mode    = if (mode == "random_grid") 2L else 3L,
      mode_label    = mode,
      site_groups0  = integer(0),
      n_site_groups = 0L,
      occ_x         = occ_x,
      occ_y         = occ_y,
      tile_dx       = as.numeric(tile_dx),
      tile_dy       = as.numeric(tile_dy)
    ))
  }

  # Static stratum vector (integer, integer-valued numeric, factor, character, or logical)
  if (is.data.frame(site_groups) || (!is.atomic(site_groups) && !is.factor(site_groups))) {
    stop("`site_groups` must be NULL, an integer/factor stratum vector of length `n_cells`, or a random-tiling list specification.",
         call. = FALSE)
  }
  if (length(site_groups) != n_cells) {
    stop(sprintf("`site_groups` length (%d) must match valid cell count (%d).", length(site_groups), n_cells),
         call. = FALSE)
  }
  if (is.numeric(site_groups)) {
    if (any(!is.finite(site_groups)) || any(site_groups != floor(site_groups))) {
      stop("Numeric `site_groups` must contain only finite integer values without NA/NaN/Inf.", call. = FALSE)
    }
  } else if (anyNA(site_groups)) {
    stop("`site_groups` must not contain missing (`NA`) values.", call. = FALSE)
  }

  if (length(occ_rows) == 0L) {
    return(list(
      group_mode            = 1L,
      mode_label            = "static",
      site_groups0          = integer(0),
      n_site_groups         = 0L,
      n_non_singleton_cells = 0L,
      occ_x                 = numeric(0),
      occ_y                 = numeric(0),
      tile_dx               = 0.0,
      tile_dy               = 0.0
    ))
  }

  g_occ <- site_groups[occ_rows]
  u_g   <- unique(g_occ)
  g0    <- as.integer(match(g_occ, u_g) - 1L)
  n_g   <- length(u_g)
  tab_g <- tabulate(g0 + 1L, nbins = n_g)
  if (isTRUE(warn_singletons) && any(tab_g < 2L)) {
    warning(sprintf(
      "%d occupied `site_groups` stratum/strata contain fewer than 2 occupied cells and cannot trade under spatially stratified Curveball.",
      sum(tab_g < 2L)
    ), call. = FALSE)
  }

  list(
    group_mode            = 1L,
    mode_label            = "static",
    site_groups0          = g0,
    n_site_groups         = as.integer(n_g),
    n_non_singleton_cells = as.integer(sum(tab_g[tab_g >= 2L])),
    occ_x                 = numeric(0),
    occ_y                 = numeric(0),
    tile_dx               = 0.0,
    tile_dy               = 0.0
  )
}
