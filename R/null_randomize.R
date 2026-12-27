#' Randomize Binary, Quantitative, and Categorical Community Matrices
#'
#' Generates binary, categorical, or continuous null community matrices in
#' **Sites \eqn{\times} Species** orientation with compiled C++17 + OpenMP and
#' per-platform `1T == NT` bit-determinism.
#'
#' Implements the exact **Gotelli (2000, Table 2, p. 2609)** binary null family
#' (`sim1`--`sim9`, with `"curveball"` canonical alias for `"sim9"`):
#' \itemize{
#'   \item `"sim1"`: equiprobable sites, equiprobable species (fixed total fill \eqn{F}).
#'   \item `"sim2"`: equiprobable sites, fixed species incidence (col sums).
#'   \item `"sim3"`: fixed site richness (row sums), equiprobable species.
#'   \item `"sim4"`: proportional site richness (\eqn{q_i}), fixed species incidence (exact successive PPS).
#'   \item `"sim5"`: fixed site richness, proportional species incidence (\eqn{r_j}) (exact successive PPS).
#'   \item `"sim6"`: proportional site richness (\eqn{q_i}), equiprobable species (exact successive PPS).
#'   \item `"sim7"`: equiprobable sites, proportional species incidence (\eqn{r_j}) (exact successive PPS).
#'   \item `"sim8"`: proportional site richness (\eqn{q_i}) and species incidence (\eqn{r_j}) (exact successive PPS).
#'   \item `"sim9"` (alias `"curveball"`): fixed site richness and fixed species incidence via bitwise Strona Curveball.
#' }
#' Plus continuous/categorical randomization engines:
#' \itemize{
#'   \item `"binned_curveball"`: equal-width continuous stratification (`n_strata`
#'     equal-width bins) + extended multiset Curveball (`fixed = "cell"` or
#'     `"stratum"`; adapted from Kling 2025).
#'   \item `"categorical_curveball"`: categorical multiset Curveball preserving
#'     row and column category multisets with extended \eqn{K \ge 3} cycle and
#'     3-row/2-column moves (adapted from Kling 2025).
#'   \item `"categorical_swap"`: categorical 2\eqn{\times}2 checkerboard swaps
#'     (`((a,b),(b,a))` \eqn{\to} `((b,a),(a,b))`).
#'   \item `"strata_shuffle"`: ESM-verse continuous value permutation within
#'     quantile strata (distinct from fixed-margin Curveball swaps).
#' }
#'
#' @param x Sites \eqn{\times} Species `matrix`, `data.frame`, `terra::SpatRaster`,
#'   or an `"esmverse_bitmat_v1"` record for binary methods. Eligible
#'   zero-richness sites are retained. For binary methods, positive finite
#'   values denote presence and zero or negative finite values denote absence.
#'   Infinite values are invalid. Matrices must have at least one site and one
#'   species and no missing binary entries. Missing raster values forbid
#'   occupancy for that species. Cells missing in all layers are excluded.
#' @param method Randomization family (`"sim1"`..`"sim9"`, alias `"curveball"`,
#'   `"binned_curveball"`, `"categorical_curveball"`, `"categorical_swap"`,
#'   `"strata_shuffle"`).
#' @param n_rep Number of null matrices to generate (default `99L`).
#' @param site_groups Optional spatial constraint for `"sim9"`/`"curveball"`:
#'   static integer/factor stratum vector of length `nrow(x)`, or
#'   `list(mode = "random_grid" | "random_hex", cell_size = ... | n_tiles = ...)`.
#'   Defunct distance-decay swap-weight matrices are strictly rejected.
#' @param spatial_swap Logical; if `TRUE` with `method = "sim9"`/`"curveball"`,
#'   restricts each Curveball trade to neighbor pairs within
#'   `spatial_radius_cells` (per-move local constraint; note that repeated local
#'   swaps can diffuse over many steps -- use `admissible_mask` for permanent
#'   species range bounds).
#' @param spatial_radius_cells Grid-cell radius for `spatial_swap = TRUE` (default `3L`).
#' @param admissible_mask Optional binary `nrow(x) x ncol(x)` matrix (`1` =
#'   admissible cell, `0` = permanently forbidden cell) enforcing strict
#'   species-specific dispersal or habitat bounds for binary methods. Logical
#'   values are also accepted. Missing entries (`NA` or `NaN`) are forbidden
#'   cells. Supplied row and column labels must be unique, non-empty and match
#'   the corresponding sites and species of `x` in order. Unlabelled axes
#'   follow the input order. For rasters, rows refer to retained cells.
#' @param n_strata Number of strata for continuous randomisation: equal-width
#'   strata for `"binned_curveball"` and empirical quantile strata for
#'   `"strata_shuffle"` (default `5L`, must be in `2..16`).
#' @param fixed Value-mapping mode for `"binned_curveball"`: `"cell"` (default;
#'   continuous values travel with traded cells) or `"stratum"` (values
#'   reassigned randomly within final strata).
#' @param burnin_trades,thin_trades,n_chains MCMC mixing controls. For sim9
#'   and curveball, omitted trade counts use the effective number of presences
#'   N. Each chain burns in for max(10000, 5 * N) trades and subsequent draws
#'   use max(100, ceiling(N / 2)) trades. Explicit values take precedence.
#'   The formal numeric defaults apply to other methods. Mobility diagnostics
#'   alone do not establish convergence.
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"null_randomize"` containing `$matrices`
#'   (list of `n_rep` randomized matrices), `$diagnostics` (`attempted_trades`,
#'   `effective_trades`, `frozen_cell_fraction`, `ergodicity_note`),
#'   `$metadata`, and `esmverse_meta_v1`.
#' @references
#' Gotelli, N. J. (2000). Null model analysis of species co-occurrence patterns.
#' *Ecology*, 81(9), 2606-2621.
#' <https://doi.org/10.1890/0012-9658%282000%29081%5B2606:nmaosc%5D2.0.co;2>.
#'
#' Strona, G., Nappo, D., Boccacci, F., Fattorini, S. & San-Miguel-Ayanz, J.
#' (2014). A fast and unbiased procedure to randomize ecological binary matrices
#' with fixed row and column totals. *Nature Communications*, 5(1), 4114.
#' <https://doi.org/10.1038/ncomms5114>.
#'
#' Rao, A. R., Jana, R. & Bandyopadhyay, S. (1996). A Markov chain Monte Carlo
#' method for generating random (0,1)-matrices with given marginals.
#' *Sankhyā: The Indian Journal of Statistics, Series A*, 58(2), 225-242.
#' <https://www.jstor.org/stable/25051102>.
#'
#' Kling, M. (2025). *nullcat: Null Models for Categorical and Continuous
#' Community Matrices*. R package version 0.1.0.
#' <https://doi.org/10.32614/CRAN.package.nullcat>.
#' @examples
#' M <- matrix(c(1L, 0L, 1L, 0L, 1L,
#'               0L, 1L, 0L, 1L, 0L,
#'               1L, 1L, 0L, 0L, 1L,
#'               0L, 0L, 1L, 1L, 0L), nrow = 4L, ncol = 5L, byrow = TRUE)
#' rnd <- null_randomize(M, method = "sim9", n_rep = 5L,
#'                       burnin_trades = 50L, thin_trades = 10L, seed = 1L)
#' rnd
#' @export
#' @param output For binary methods, return dense integer `"matrices"` or
#'   cell-major little-endian `"bitpacked"` records.
#' @param disk_directory Existing directory under which to write a private
#'   subdirectory of packed draws. Default `NULL` keeps draws in memory.
#'   Read individual disk-backed draws with [fastnulls::null_read_bitmat()].
null_randomize <- function(x,
                             method = c("sim9", "sim1", "sim2", "sim3", "sim4",
                                        "sim5", "sim6", "sim7", "sim8",
                                        "binned_curveball", "categorical_curveball",
                                        "categorical_swap", "strata_shuffle"),
                             n_rep = 99L,
                             site_groups = NULL,
                             spatial_swap = FALSE,
                             spatial_radius_cells = 3L,
                             admissible_mask = NULL,
                             n_strata = 5L,
                             fixed = c("cell", "stratum"),
                             burnin_trades = 1000L,
                             thin_trades = 100L,
                             n_chains = 4L,
                             seed = 123L,
                             n_threads = 1L,
                             output = c("matrices", "bitpacked"),
                             disk_directory = NULL) {
  # Pre-validation alias normalization: "curveball" -> "sim9"
  if (is.character(method) && length(method) == 1L && identical(tolower(method), "curveball")) {
    method <- "sim9"
  }
  method        <- match.arg(method)
  fixed         <- match.arg(fixed)
  output        <- match.arg(output)
  n_rep         <- .fnull_validate_int_scalar(n_rep, "n_rep", 1L)
  nt            <- .fnull_resolve_threads(n_threads)
  if (method == "sim9") {
    if (missing(burnin_trades)) burnin_trades <- NULL
    if (missing(thin_trades)) thin_trades <- NULL
  } else {
    burnin_trades <- .fnull_validate_int_scalar(burnin_trades, "burnin_trades", 1L)
    thin_trades <- .fnull_validate_int_scalar(thin_trades, "thin_trades", 1L)
  }
  n_chains      <- .fnull_validate_int_scalar(n_chains, "n_chains", 1L)
  if (isTRUE(spatial_swap)) {
    spatial_radius_cells <- .fnull_validate_int_scalar(spatial_radius_cells, "spatial_radius_cells", 1L)
  }

  is_bin_method <- method %in% paste0("sim", 1:9)
  if (!is_bin_method && output == "bitpacked") {
    stop("Packed output is available for binary methods only.", call. = FALSE)
  }
  if (!is.null(disk_directory) && output != "bitpacked") {
    stop("`disk_directory` requires `output = 'bitpacked'`.", call. = FALSE)
  }
  parsed <- .fnull_as_site_species_matrix(x, binary = is_bin_method)
  M <- parsed$mat
  N <- nrow(M); S <- ncol(M)
  if (method == "sim9") {
    n_ones <- sum(as.double(.fnull_col_sums(M)))
    controls <- .fnull_curveball_controls(n_ones, burnin_trades, thin_trades)
    burnin_trades <- controls$burn
    thin_trades <- controls$thin
  }

  if (is_bin_method) {
    m_code <- as.integer(sub("^sim", "", method))
    # reject site_groups on sim1..sim8 rather than silently ignoring!
    if (!is.null(site_groups) && method != "sim9") {
      # Still reject defunct swap-weight matrices with the canonical message first
      .fnull_prepare_site_groups(site_groups = site_groups, n_cells = N, occ_rows = seq_len(N),
                              grid_meta = parsed$grid_meta, r_tmpl = parsed$r_tmpl,
                              valid_cells = parsed$valid_cells, warn_singletons = FALSE)
      stop(sprintf("`site_groups` is currently supported only for `method = 'sim9'` / `'curveball'` (not `'%s'`).", method),
           call. = FALSE)
    }
    # automatically AND raster species-specific structural NA mask with user admissible_mask!
    adm_mat <- .fnull_intersect_masks(
      parsed$admissible_from_na, .fnull_admissible_mask(admissible_mask, M)
    )
    has_mask <- !is.null(adm_mat) ||
      (inherits(M, "esmverse_bitmat_v1") && !is.null(M$eligible_bits_raw))

    # Validate spatial constraints cleanly via existing .fnull_prepare_site_groups (rejects swap-weight matrices!)
    sg_info <- .fnull_prepare_site_groups(
      site_groups = site_groups, n_cells = N, occ_rows = seq_len(N),
      grid_meta = parsed$grid_meta, r_tmpl = parsed$r_tmpl, valid_cells = parsed$valid_cells,
      warn_singletons = FALSE
    )
    grp_mode <- sg_info$group_mode
    static_g <- if (grp_mode == 1L) as.integer(sg_info$site_groups0 + 1L) else integer(0)
    sp_nbrs <- list()
    if (isTRUE(spatial_swap)) {
      if (method != "sim9") stop("`spatial_swap = TRUE` is supported for `method = 'sim9'` / `'curveball'`.", call. = FALSE)
      if (!is.null(site_groups)) {
        stop("`spatial_swap = TRUE` cannot be combined with `site_groups`; supply either `spatial_swap = TRUE` or `site_groups`.", call. = FALSE)
      }
      if (is.null(parsed$grid_meta) || is.null(parsed$grid_meta$valid_cells)) {
        stop("`spatial_swap = TRUE` requires spatial `grid_meta` (`SpatRaster` or `esm_cube`).", call. = FALSE)
      }
      grp_mode <- 4L
      vc <- as.integer(parsed$grid_meta$valid_cells)
      nc_g <- as.integer(parsed$grid_meta$ncol)
      r0 <- (vc - 1L) %/% nc_g
      c0 <- (vc - 1L) %% nc_g
      rad <- max(1L, as.integer(spatial_radius_cells))
      # Retain the original which() semantics for unrepresentable cell IDs.
      if (length(r0) != N || length(c0) != N || anyNA(r0) || anyNA(c0)) {
        sp_nbrs <- lapply(seq_len(N), function(i) {
          nb <- which(abs(r0 - r0[i]) <= rad & abs(c0 - c0[i]) <= rad)
          as.integer(setdiff(nb, i) - 1L)
        })
      } else {
        sp_nbrs <- structure(list(row = as.integer(r0), col = as.integer(c0), radius = rad),
                             class = "fnull_neighbour_grid")
      }
    }

    files <- NULL
    ready <- FALSE
    if (!is.null(disk_directory)) {
      if (!is.character(disk_directory) || length(disk_directory) != 1L ||
          is.na(disk_directory) || !dir.exists(disk_directory)) {
        stop("`disk_directory` must name an existing directory.", call. = FALSE)
      }
      root <- normalizePath(disk_directory, winslash = "/", mustWork = TRUE)
      draw_directory <- tempfile("null-draws-", tmpdir = root)
      if (!dir.create(draw_directory, showWarnings = FALSE)) {
        stop("Could not create a private directory for packed draws.", call. = FALSE)
      }
      files <- file.path(draw_directory, sprintf("draw_%06d.bin", seq_len(n_rep)))
      on.exit(if (!ready) {
        unlink(files)
        unlink(draw_directory, recursive = FALSE)
      }, add = TRUE)
    }

    raw <- biodiv_randomize_binary_cpp(
      X_bin         = M,
      method_code   = m_code,
      n_rep         = n_rep,
      adm_mask      = adm_mat,
      has_mask      = !is.null(adm_mat),
      group_mode    = as.integer(grp_mode),
      static_groups = static_g,
      site_x        = as.numeric(sg_info$occ_x),
      site_y        = as.numeric(sg_info$occ_y),
      tile_dx       = as.numeric(sg_info$tile_dx),
      tile_dy       = as.numeric(sg_info$tile_dy),
      spatial_nbrs  = sp_nbrs,
      burnin_trades = max(1L, as.integer(burnin_trades)),
      thin_trades   = max(1L, as.integer(thin_trades)),
      n_chains      = max(1L, as.integer(n_chains)),
      seed          = as.integer(seed),
      n_threads     = nt,
      packed_output = output == "bitpacked",
      disk_files    = files
    )
    if (output == "bitpacked") {
      wrap <- function(bits) {
        .fnull_new_bitmat(bits, N, S, rownames(M), colnames(M), parsed$grid_meta,
                         raw$eligible_bits_raw)
      }
      mats <- if (is.null(files)) lapply(raw$matrices, wrap) else lapply(files, function(path) {
        reference <- wrap(NULL)
        reference$path <- path
        class(reference) <- "null_bitmat_file"
        reference
      })
    } else {
      mats <- lapply(raw$matrices, function(m) {
        dimnames(m) <- dimnames(M)
        m
      })
    }
    ready <- TRUE
    erg_note <- if (method == "sim9" && isTRUE(spatial_swap)) {
      "Per-move local spatial_swap preserves margins; repeated local trades can diffuse across steps."
    } else if (method == "sim9" && (has_mask || grp_mode > 0L)) {
      "Constrained Strona Curveball chain with structural mask and/or site_groups; two-row trades are not guaranteed irreducible over arbitrary masked/grouped supports (Rao et al., 1996; inspect effective_trades and frozen_cell_fraction)."
    } else if (method == "sim9") {
      "Fixed-marginal Strona Curveball chain over binary Sites x Species support."
    } else {
      "Independent direct random draw (exact successive PPS without replacement where weighted)."
    }
    # warn explicitly when constrained sim9 performs zero effective trades
    if (method == "sim9" && (has_mask || grp_mode > 0L) && raw$effective_trades == 0) {
      warning("Constrained `sim9` chain performed 0 effective trades (all groups may have < 2 sites or admissible_mask may fix every tradeable pair); null replicates equal the observed matrix.",
              call. = FALSE)
    }
    mode_lbl <- if (isTRUE(spatial_swap)) "spatial_swap" else sg_info$mode_label
  } else {
    # Continuous / categorical engines: quantize, curvecat, swapcat, strata_shuffle
    if (!is.null(site_groups)) {
      .fnull_prepare_site_groups(site_groups = site_groups, n_cells = N, occ_rows = seq_len(N),
                              grid_meta = parsed$grid_meta, r_tmpl = parsed$r_tmpl, valid_cells = parsed$valid_cells)
      stop(sprintf("`site_groups` is currently supported only for `method = 'sim9'` / `'curveball'` (not `'%s'`).", method),
           call. = FALSE)
    }
    if (!is.null(admissible_mask)) {
      stop(sprintf("`admissible_mask` is currently supported only for binary randomization methods (`sim1`..`sim9`), not `'%s'`.", method),
           call. = FALSE)
    }
    if (isTRUE(spatial_swap)) {
      stop(sprintf("`spatial_swap = TRUE` is supported only for `method = 'sim9'` / `'curveball'`, not `'%s'`.", method),
           call. = FALSE)
    }
    if (method %in% c("categorical_curveball", "categorical_swap")) {
      # Map distinct non-NA categorical values to 0..K-1
      u_lvls <- sort(unique(as.vector(M[!is.na(M)])))
      n_cats <- length(u_lvls)
      if (n_cats < 2L) stop("Categorical randomization requires at least 2 distinct non-NA categories.", call. = FALSE)
      S_cat <- matrix(NA_integer_, nrow = N, ncol = S)
      ok <- !is.na(M)
      S_cat[ok] <- match(M[ok], u_lvls) - 1L
      V_cont <- matrix(0.0, 0L, 0L)
      has_cont <- FALSE
      mode_code <- if (method == "categorical_curveball") 0L else 1L
    } else {
      # binned_curveball or strata_shuffle on continuous numeric matrix
      if (!is.numeric(M)) stop(sprintf("`method = '%s'` requires a continuous numeric matrix or SpatRaster.", method), call. = FALSE)
      V_cont <- matrix(as.numeric(M), nrow = N, ncol = S)
      if (any(is.infinite(V_cont))) {
        stop(sprintf("`method = '%s'` does not allow non-finite (+/-Inf) entries in `x`.", method), call. = FALSE)
      }
      if (!is.numeric(n_strata) || length(n_strata) != 1L || !is.finite(n_strata) ||
          n_strata != floor(n_strata) || n_strata < 2 || n_strata > 16) {
        stop("`n_strata` must be a single integer in 2..16.", call. = FALSE)
      }
      n_cats <- as.integer(n_strata)
      ok <- is.finite(V_cont)
      if (sum(ok) < 2L) stop("Continuous matrix has fewer than 2 finite values.", call. = FALSE)
      v_ok <- V_cont[ok]
      if (diff(range(v_ok)) == 0) stop("Continuous matrix is constant across all finite cells.", call. = FALSE)
      S_cat <- matrix(NA_integer_, nrow = N, ncol = S)
      if (method == "binned_curveball") {
        # exact nullcat::stratify() equal-width breaks with
        # odd-significand 1-ULP midpoint collapse guard under cut(..., right = TRUE)!
        v_lo <- min(v_ok)
        v_hi <- max(v_ok)
        brks_eq <- seq(v_lo, v_hi, length.out = n_cats + 1L)
        brks_cut <- unique(c(-Inf, brks_eq[2L:n_cats], Inf))
        if (length(brks_cut) < 3L) {
          mid <- 0.5 * (v_lo + v_hi)
          if (mid >= v_hi) mid <- v_lo
          brks_cut <- c(-Inf, mid, Inf)
        } else {
          interior <- brks_cut[-c(1L, length(brks_cut))]
          if (all(interior >= v_hi)) {
            brks_cut <- c(-Inf, v_lo, Inf)
          }
        }
        s_raw <- as.integer(cut(v_ok, breaks = brks_cut, labels = FALSE))
        u_s <- sort(unique(s_raw))
        S_cat[ok] <- match(s_raw, u_s) - 1L
        n_cats <- length(u_s)
      } else {
        # ESM-verse strata_shuffle: quantile strata (handles zero-inflated ties cleanly via unique breaks)
        probs <- seq(0, 1, length.out = n_cats + 1L)
        brks <- unique(stats::quantile(v_ok, probs = probs, names = FALSE, type = 7L))
        if (length(brks) < 2L) stop("Continuous matrix is constant across all finite cells.", call. = FALSE)
        S_cat[ok] <- as.integer(cut(v_ok, breaks = brks, include.lowest = TRUE, labels = FALSE)) - 1L
        n_cats <- length(brks) - 1L
      }
      has_cont <- TRUE
      mode_code <- if (method == "strata_shuffle") 4L else if (fixed == "cell") 2L else 3L
    }

    raw <- biodiv_randomize_cat_cpp(
      S_cat         = S_cat,
      V_cont        = V_cont,
      has_cont      = has_cont,
      n_cats        = as.integer(n_cats),
      mode_code     = as.integer(mode_code),
      n_rep         = n_rep,
      burnin_trades = max(1L, as.integer(burnin_trades)),
      thin_trades   = max(1L, as.integer(thin_trades)),
      n_chains      = max(1L, as.integer(n_chains)),
      seed          = as.integer(seed),
      n_threads     = nt
    )
    mats <- lapply(raw$matrices, function(m) {
      if (!has_cont) {
        # Restore original category labels cleanly
        out_c <- matrix(u_lvls[as.integer(m)], nrow = N, ncol = S)
        dimnames(out_c) <- dimnames(M)
        out_c
      } else {
        dimnames(m) <- dimnames(M)
        m
      }
    })
    erg_note <- if (method == "categorical_swap") {
      "For K > 2 strata/categories, 2x2 swaps are not universally ergodic across all fixed-multiset tables (inspect `effective_trades` and `frozen_cell_fraction`)."
    } else if (method %in% c("categorical_curveball", "binned_curveball")) {
      "Combines 2-row/2-column Curveball, directed-cycle (length <= K), and 3-row/2-column moves (breaks 3x3 Latin-square traps; universal ergodicity on arbitrary K > 2 tables is not claimed -- inspect `effective_trades` and `frozen_cell_fraction`)."
    } else {
      "ESM-verse strata_shuffle extension (permutes values within quantile strata; distinct from fixed-margin Curveball swaps)."
    }
    mode_lbl <- "unconstrained"
  }

  out <- structure(
    list(
      matrices    = mats,
      diagnostics = list(
        attempted_trades     = raw$attempted_trades,
        effective_trades     = raw$effective_trades,
        frozen_cell_fraction = raw$frozen_cell_fraction,
        ergodicity_note      = erg_note
      ),
      metadata    = list(
        method      = method,
        n_rep       = n_rep,
        n_sites     = N,
        n_species   = S,
        orientation = "sites_x_species",
        has_mask    = isTRUE(if (is_bin_method) has_mask else FALSE),
        site_groups = mode_lbl,
        seed        = as.integer(seed)
      )
    ),
    class = "null_randomize"
  )
  if (method == "sim9") {
    out$metadata$n_ones <- n_ones
    out$metadata$burnin_trades <- burnin_trades
    out$metadata$thin_trades <- thin_trades
    out$metadata$active_chains <- if (grp_mode %in% 2:3) n_rep else min(n_chains, n_rep)
  }
  .fnull_attach_comm_meta(
    out,
    function_name    = "null_randomize",
    null_model       = method,
    n_rand           = n_rep,
    burnin_trades    = if (method %in% c("sim9", "binned_curveball", "categorical_curveball", "categorical_swap")) as.integer(burnin_trades) else NA_integer_,
    thin_trades      = if (method %in% c("sim9", "binned_curveball", "categorical_curveball", "categorical_swap")) as.integer(thin_trades) else NA_integer_,
    n_chains         = as.integer(n_chains),
    site_groups_mode = mode_lbl,
    n_threads        = nt,
    seed             = as.integer(seed),
    parity_ref       = if (method %in% paste0("sim", 1:9)) "Gotelli (2000, Table 2)" else if (method == "strata_shuffle") "ESM-verse extension" else "nullcat"
  )
}

#' @export
print.null_randomize <- function(x, ...) {
  m <- x$metadata
  d <- x$diagnostics
  cat(sprintf("<null_randomize> method='%s' | %d rep(s) of %d sites x %d species\n",
              m$method, m$n_rep, m$n_sites, m$n_species))
  cat(sprintf("  Trades: attempted=%.0f | effective=%.0f | frozen_cell_fraction=%.3f\n",
              d$attempted_trades, d$effective_trades, d$frozen_cell_fraction))
  invisible(x)
}

#' Arbitrary User-Statistic Null-Model Test on Randomized Community Matrices
#'
#' Runs an arbitrary user-supplied R statistic callback `fun(mat)` strictly on
#' the main R thread (never inside OpenMP) across the observed matrix and
#' `n_rep` null matrices generated by [null_randomize()], returning observed
#' value(s), null mean/SD, Standardized Effect Size (`SES`), and exact add-one
#' Monte Carlo p-values.
#'
#' For each statistic, both tails include exact ties. The upper tail counts
#' finite draws greater than or equal to the observed value and the lower
#' tail counts those less than or equal to it. Each probability is the count
#' plus one divided by the number of finite draws plus one. The two-sided
#' probability is twice the smaller tail probability, capped at one.
#' A non-finite observation or no finite draws gives `NA` for both tails.
#'
#' @param x Sites \eqn{\times} Species matrix, `SpatRaster`, or
#'   `"esmverse_bitmat_v1"` record. See [null_randomize()] for the binary
#'   presence and missing-value rules.
#' @param fun Function taking a Sites \eqn{\times} Species matrix, or a packed
#'   record when `x` is packed, and returning
#'   a single finite numeric scalar or named numeric vector of statistics.
#' @param method Randomization method forwarded to [null_randomize()].
#' @param n_rep Number of null replicates (default `99L`).
#' @param alternative Tail direction: `"two.sided"` (default), `"greater"`, or
#'   `"less"`.
#' @param seed Deterministic integer seed (default `123L`).
#' @param ... Additional arguments forwarded to [null_randomize()].
#'
#' @return An object of class `"null_community_test"` with `$summary`,
#'   `$observed`, `$null_dist`, `$diagnostics`, `$metadata`, and
#'   `esmverse_meta_v1`.
#' @references
#' Phipson, B. & Smyth, G. K. (2010). Permutation P-values should never be zero:
#' calculating exact P-values when permutations are randomly drawn.
#' *Statistical Applications in Genetics and Molecular Biology*, 9(1), Article 39.
#' <https://doi.org/10.2202/1544-6115.1585>.
#'
#' See [null_randomize()] for references for the underlying null models.
#' @examples
#' M <- matrix(c(1L, 1L, 0L, 0L,
#'               1L, 0L, 1L, 0L,
#'               0L, 1L, 1L, 0L,
#'               0L, 0L, 1L, 1L,
#'               1L, 0L, 0L, 1L), nrow = 5L, ncol = 4L, byrow = TRUE)
#' f_co <- function(m) c(co12 = sum(m[, 1L] & m[, 2L]))
#' res <- null_community_test(
#'   M, fun = f_co, method = "sim9", n_rep = 19L,
#'   burnin_trades = 50L, thin_trades = 10L, seed = 1L
#' )
#' res$summary[, c("statistic", "observed", "SES", "p_value")]
#' @export
null_community_test <- function(x,
                             fun,
                             method = "sim9",
                             n_rep = 99L,
                             alternative = c("two.sided", "greater", "less"),
                             seed = 123L,
                             ...) {
  if (!is.function(fun)) stop("`fun` must be a function taking a community matrix or packed record.", call. = FALSE)
  alternative <- match.arg(alternative)
  n_rep       <- .fnull_validate_int_scalar(n_rep, "n_rep", 1L)

  # Restore caller's .Random.seed even if fun() throws an error
  has_seed0 <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed0) old_seed0 <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (has_seed0) assign(".Random.seed", old_seed0, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)

  # parse x ONCE with explicit regime/scenario and validate unique statistic names!
  is_bin <- (is.character(method) && length(method) == 1L && (tolower(method) %in% c(paste0("sim", 1:9), "curveball")))
  parsed <- .fnull_as_site_species_matrix(x, binary = is_bin)
  obs_val <- fun(parsed$mat)
  if (!is.numeric(obs_val) || length(obs_val) < 1L) {
    stop("`fun(x)` must return a numeric scalar or named numeric vector.", call. = FALSE)
  }
  raw_obs_names <- names(obs_val)
  obs_has_names <- !is.null(raw_obs_names)
  if (obs_has_names) {
    if (anyNA(raw_obs_names) || any(!nzchar(raw_obs_names)) || anyDuplicated(raw_obs_names) > 0L) {
      stop("Named vector returned by `fun(x)` must have unique non-empty statistic names.", call. = FALSE)
    }
    stat_names <- raw_obs_names
  } else {
    stat_names <- paste0("stat_", seq_along(obs_val))
  }
  obs_val <- stats::setNames(as.numeric(obs_val), stat_names)

  extra <- list(...)
  expected_output <- if (inherits(x, "esmverse_bitmat_v1")) "bitpacked" else "matrices"
  if (!is.null(extra$output) && !identical(extra$output, expected_output)) {
    stop("Use the same community representation for the observed and null callbacks.", call. = FALSE)
  }
  extra$output <- expected_output
  samples <- do.call(null_randomize, c(list(x = x, method = method, n_rep = n_rep, seed = seed), extra))
  null_mat <- matrix(NA_real_, nrow = length(samples$matrices), ncol = length(obs_val),
                     dimnames = list(NULL, stat_names))
  cb_err_reps <- integer(0)
  cb_err_msgs <- character(0)
  for (r in seq_along(samples$matrices)) {
    vr <- tryCatch(
      {
        draw <- samples$matrices[[r]]
        if (inherits(draw, "null_bitmat_file")) draw <- null_read_bitmat(draw)
        fun(draw)
      },
      error = function(e) structure(list(message = conditionMessage(e)), class = "fb_callback_error")
    )
    if (inherits(vr, "fb_callback_error")) {
      cb_err_reps <- c(cb_err_reps, as.integer(r))
      cb_err_msgs <- c(cb_err_msgs, as.character(vr$message)[1L])
      next
    }
    if (!is.numeric(vr) || length(vr) != length(obs_val)) {
      stop(sprintf("Callback `fun()` returned non-numeric or wrong-length output on draw %d (expected length %d).",
                   r, length(obs_val)), call. = FALSE)
    }
    vr_names <- names(vr)
    if (obs_has_names) {
      if (is.null(vr_names) || anyNA(vr_names) || any(!nzchar(vr_names)) || anyDuplicated(vr_names) > 0L) {
        stop(sprintf("Callback `fun()` returned missing, empty, or duplicated statistic names on draw %d.", r), call. = FALSE)
      }
      if (!setequal(vr_names, stat_names)) {
        stop(sprintf("Callback `fun()` statistic names changed on draw %d (expected: %s; got: %s).",
                     r, paste(stat_names, collapse = ", "), paste(vr_names, collapse = ", ")), call. = FALSE)
      }
      null_mat[r, ] <- as.numeric(vr[stat_names])
    } else {
      if (!is.null(vr_names)) {
        stop(sprintf("Callback `fun()` returned named output on draw %d after unnamed observed output.", r), call. = FALSE)
      }
      null_mat[r, ] <- as.numeric(vr)
    }
  }
  cb_err_df <- data.frame(rep = cb_err_reps, message = cb_err_msgs, stringsAsFactors = FALSE)
  if (nrow(cb_err_df) > 0L) {
    warning(sprintf("Callback `fun()` errored on %d/%d null draw(s); first error (draw %d): %s",
                    nrow(cb_err_df), n_rep, cb_err_df$rep[1L], cb_err_df$message[1L]), call. = FALSE)
  }

  sum_rows <- lapply(seq_along(stat_names), function(j) {
    nm <- stat_names[j]
    ov <- obs_val[j]
    nv <- null_mat[, j]
    nv <- nv[is.finite(nv)]
    n_val <- length(nv)
    mu <- if (n_val > 0L) mean(nv) else NA_real_
    sdv <- if (n_val > 1L) stats::sd(nv) else NA_real_
    ses <- if (is.finite(ov) && is.finite(mu) && is.finite(sdv) && sdv > 0) (ov - mu) / sdv else NA_real_
    p_hi <- if (is.finite(ov) && n_val > 0L) (sum(nv >= ov) + 1.0) / (n_val + 1.0) else NA_real_
    p_lo <- if (is.finite(ov) && n_val > 0L) (sum(nv <= ov) + 1.0) / (n_val + 1.0) else NA_real_
    p_use <- switch(alternative,
      greater   = p_hi,
      less      = p_lo,
      two.sided = if (is.finite(p_hi) && is.finite(p_lo)) min(1.0, 2.0 * min(p_hi, p_lo)) else NA_real_
    )
    data.frame(
      statistic   = nm,
      observed    = ov,
      null_mean   = mu,
      null_sd     = sdv,
      SES         = ses,
      p_value     = p_use,
      p_greater   = p_hi,
      p_less      = p_lo,
      n_requested = as.integer(n_rep),
      n_valid     = as.integer(n_val),
      stringsAsFactors = FALSE
    )
  })
  sum_df <- do.call(rbind, sum_rows)
  rownames(sum_df) <- NULL

  samples$diagnostics$callback_errors <- cb_err_df
  samples$diagnostics$n_callback_errors <- nrow(cb_err_df)
  out <- structure(
    list(
      summary     = sum_df,
      observed    = obs_val,
      null_dist   = as.data.frame(null_mat),
      diagnostics = samples$diagnostics,
      metadata    = c(samples$metadata, list(alternative = alternative))
    ),
    class = "null_community_test"
  )
  .fnull_attach_comm_meta(
    out,
    function_name = "null_community_test",
    burnin_trades = attr(samples, "esmverse_meta")$burnin_trades,
    thin_trades = attr(samples, "esmverse_meta")$thin_trades,
    n_chains = attr(samples, "esmverse_meta")$n_chains,
    null_model    = samples$metadata$method,
    n_rand        = as.integer(n_rep),
    n_threads     = 1L,
    seed          = as.integer(seed),
    parity_ref    = "Gotelli (2000) / ESM-verse"
  )
}

#' @export
print.null_community_test <- function(x, ...) {
  cat(sprintf("<null_community_test> method='%s' | n_rep=%d | alternative='%s'\n",
              x$metadata$method, x$metadata$n_rep, x$metadata$alternative))
  print(x$summary[, c("statistic", "observed", "null_mean", "null_sd", "SES", "p_value")], row.names = FALSE)
  invisible(x)
}
