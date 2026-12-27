# Internal helper: full deterministic content fingerprint for MSR basis caching
.fnull_msr_fingerprint <- function(valid_cells, cx, cy, nrow, ncol, crs, graph, style,
                                  knn_k, max_dist, is_lonlat, disconnected, engine,
                                  k_mem, n_valid, k_max = 300L, min_var_explained = 0.90) {
  .fnull_digest_hex(list(
    schema            = "msr_v1",
    n_valid           = as.integer(n_valid),
    nrow              = as.integer(nrow),
    ncol              = as.integer(ncol),
    crs               = as.character(crs)[1L],
    graph             = as.character(graph),
    style             = as.character(style),
    knn_k             = as.integer(knn_k),
    max_dist          = if (is.null(max_dist) || !is.finite(max_dist)) NA_real_ else as.numeric(max_dist),
    is_lonlat         = isTRUE(is_lonlat),
    disconnected      = as.character(disconnected),
    engine            = as.character(engine),
    k_mem             = if (is.null(k_mem)) NA_integer_ else as.integer(k_mem),
    k_max             = as.integer(k_max),
    min_var_explained = as.numeric(min_var_explained),
    valid_cells       = as.integer(valid_cells),
    cx                = as.numeric(cx),
    cy                = as.numeric(cy)
  ))
}

#' Three-Regime C++17 OpenMP Moran Spectral Randomization (`null_msr`)
#'
#' Generates spatially structured null environmental predictor tables or
#' `terra::SpatRaster` stacks preserving multiscale spatial autocorrelation and
#' cross-predictor covariance without geographic edge loss (Wagner & Dray,
#' 2015). Provides three compiled C++17 engines with explicit per-engine
#' mathematical guarantees:
#' \itemize{
#'   \item `"exact_mem"` (default when \eqn{N \le 2{,}000}): exact
#'     \eqn{\mathbf{1}^\perp}-deflated eigendecomposition of
#'     \eqn{A = (N / S_0) H W_s H} via master-thread base-R LAPACK (`dsyevd`).
#'     On a connected graph, `msr_type = "singleton"` (default) preserves
#'     per-predictor Moran's \eqn{I} and cross-predictor covariance to machine precision. `"pair"`
#'     reports the exact analytical eigenvalue-gap bound; `"triplet"` is strictly
#'     univariate (\eqn{p = 1}) conserving both energy and Moran's \eqn{I}.
#'   \item `"lanczos_mem"` (default for irregular / archipelago masks
#'     \eqn{N > 2{,}000}): matrix-free CSR Thick-Restart Block Lanczos extracting
#'     top-\eqn{K} eigenmodes (reusable via `$basis`), defaulting to
#'     `disconnected = "within_component"` for marine-separated archipelagos
#'     (fixed island means, stratified per-island mode allocation), paired with
#'     rank-preserving shared orthogonal Householder reflections strictly inside
#'     \eqn{\{\mathbf{1}, V_K\}^\perp} (`residual_mode = "orthogonal_householder"`)
#'     so \eqn{Z_{\text{null}}^\top Z_{\text{null}} = Z^\top Z} identically with
#'     zero \eqn{V_K / V_K^\perp} mixing.
#'   \item `"dct_spectral"` & `"fft_spectral"` (fast \eqn{O(HW \log(HW))} engines
#'     for large grids): reflecting Neumann 2D DCT-II shared-sign randomization
#'     (exact singleton randomization of the reflecting Neumann rook-Laplacian
#'     \eqn{L_{\text{rook}} = D - W_{\text{rook}}}, preserving Dirichlet
#'     edge-difference energy and cross-covariance to machine precision on
#'     complete rectangles, with an \eqn{O(1/H + 1/W)} boundary-degree term on
#'     zero-diagonal adjacency Moran's \eqn{I}) and periodic 2D FFT
#'     Hermitian-symmetric shared-phase randomization, reporting land-only and
#'     full-rectangle diagnostics transparently.
#' }
#' For disconnected graphs with `disconnected = "within_component"`, the
#' eigensystem and its guarantees apply to centred component values. Global
#' Moran's \eqn{I} is evaluated on the analysis graph for each full replicate
#' and may change even if the means of individual islands are fixed.
#'
#' @param env Either a `terra::SpatRaster` of numeric predictors, a numeric
#'   `matrix`/`data.frame` paired with `coords`, or a pre-packed `esm_null_pool`.
#' @param coords Optional 2-column `(x, y)` coordinate `data.frame`/matrix when
#'   `env` is a plain matrix or `data.frame`.
#' @param n_rep Number of null predictor replicates (default `1L`).
#' @param engine Spectral engine: `"auto"` (default: `"exact_mem"` for
#'   \eqn{N \le 2{,}000}, `"lanczos_mem"` for \eqn{2{,}000 < N \le 50{,}000} or
#'   fragmented coastal masks, `"dct_spectral"` for contiguous rectangles
#'   \eqn{N > 50{,}000}), `"exact_mem"`, `"lanczos_mem"`, `"dct_spectral"`, or
#'   `"fft_spectral"`.
#' @param graph Spatial weights graph: `"auto"` (`"queen"` on rasters, `"knn"` on
#'   point tables), `"queen"`, `"rook"`, `"knn"`, `"gabriel"`, or `"inv_dist"`.
#' @param style Edge-weight style: `"binary"` (default, `adespatial` parity) or
#'   `"inv_dist"`.
#' @param knn_k Number of nearest neighbors for `"knn"` / `"knn_fallback"` /
#'   uncapped `"inv_dist"` (default `8L`).
#' @param max_dist Optional finite distance cutoff (metres) for `graph = "inv_dist"`.
#' @param disconnected Policy when the spatial graph has multiple connected
#'   components (e.g., archipelagos): `"within_component"` (default; fixed island
#'   means and per-island MEM allocation), `"bridge_mst"`, `"knn_fallback"`, or
#'   `"error"`.
#' @param island_means Under `disconnected = "within_component"`, whether island
#'   predictor means remain `"fixed"` (default, conservative) or are permuted
#'   among islands of similar cell count (`"permute_similar_area"`).
#' @param msr_type Modal transformation for `"exact_mem"` and `"lanczos_mem"`:
#'   `"singleton"` (default; scope depends on the graph and engine), `"pair"`, or
#'   `"triplet"` (strictly univariate, \eqn{p = 1}).
#' @param k_mem Optional explicit number of leading Lanczos MEMs (default `NULL`
#'   uses adaptive `min(k_max, max(32L, floor(n/8)))` stepped upward until
#'   `min_var_explained` is attained or `k_max` is reached on connected domains;
#'   under `disconnected = "within_component"`, modes are allocated
#'   proportionally across islands of size \eqn{n_c \ge 3} using `k_tot_target`
#'   and evaluated with exact LAPACK on islands with \eqn{n_c \le 400}).
#' @param k_max Maximum number of Lanczos modes (default `300L`).
#' @param min_var_explained Minimum target proportion of variance explained by
#'   leading Lanczos MEMs when `engine = "lanczos_mem"` and `k_mem = NULL`
#'   (default `0.90`).
#' @param residual_mode Treatment of the orthogonal residual \eqn{R = Z - V_K C_K}
#'   in `"lanczos_mem"`: `"orthogonal_householder"` (default; exact rank- and
#'   covariance-preserving Haar orthogonal rotation inside
#'   \eqn{\{\mathbf{1}, V_K\}^\perp}), `"fixed_conditional"` (holds \eqn{R} fixed),
#'   or `"none"` (drops \eqn{R}, logging variance loss).
#' @param marginal Marginal value convention: `"spectral"` (default; preserves
#'   spectral structure and warns if empirical support bounds are crossed) or
#'   `"rank_remap"` (remaps each column to exact sorted observed quantiles,
#'   reporting realized correlation and Moran's \eqn{I} shifts).
#' @param basis Optional precomputed `$basis` object returned by a previous
#'   `null_msr(..., return_basis = TRUE)` call (validated strictly against
#'   domain/graph fingerprint before reuse).
#' @param return_basis Logical; retain the reusable eigenbasis in `$basis`
#'   (default `FALSE`).
#' @param return_raster Logical; when `env` is a `SpatRaster` and `rows` is
#'   `NULL`, return randomized `SpatRaster` layers in `$rasters` (default
#'   `inherits(env, "SpatRaster") && is.null(rows)`).
#' @param rows Optional 1-based integer vector indexing rows of the valid finite
#'   predictor table (`1..n`) to synthesize and return (default `NULL` returns
#'   all `n` valid rows). When `marginal = "spectral"`, synthesis evaluates
#'   directly on `rows` without materializing full-domain replicates; when
#'   `marginal = "rank_remap"`, full-domain replicates are rank-remapped one at
#'   a time and immediately subsetted so peak memory stays bounded while results
#'   remain bit-identical to `full$replicates[[r]][rows, , drop = FALSE]`.
#' @param is_lonlat Optional logical indicating lon/lat coordinates.
#' @param seed Deterministic integer seed (default `1L`).
#' @param n_threads Integer OpenMP threads across replicates (default `1L`).
#'
#' @return An object of class `"null_msr"` containing `$replicates` (list of
#'   `n_rep` numeric matrices for valid cells), optional `$rasters`, optional
#'   `$basis`, `$diagnostics` (observed vs null Moran's \eqn{I}, `max_cor_err`,
#'   `residual_share`, `pair_gap_bound`, `support_violations`, `n_components`,
#'   `singleton_components`), `$provenance`, and `esmverse_meta_v1`.
#'   For component-wise draws, `$diagnostics$component_guarantees` records each
#'   component's solver and whether it guarantees centred Moran's \eqn{I} and
#'   within-component covariance. Global null Moran diagnostics require full
#'   replicates, with `rows = NULL`.
#' @references
#' Wagner, H. H. & Dray, S. (2015). Generating spatially constrained null models
#' for irregularly spaced data using Moran spectral randomization methods.
#' *Methods in Ecology and Evolution*, 6(10), 1169-1178.
#' <https://doi.org/10.1111/2041-210X.12407>.
#'
#' Bauman, D., Drouet, T., Fortin, M.-J. & Dray, S. (2018). Optimizing the
#' choice of a spatial weighting matrix in eigenvector-based methods. *Ecology*,
#' 99(10), 2159-2166. <https://doi.org/10.1002/ecy.2469>. (Background guidance
#' on spatial weighting matrix choice in MEMs; not implemented as automatic SWM
#' selection in `null_msr()`.)
#' @examples
#' r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6000,
#'                  ymin = 0, ymax = 6000, crs = "EPSG:3035")
#' xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
#' r1 <- terra::setValues(r, (xy[, 1] - 3000) / 3000)
#' r2 <- terra::setValues(r, (xy[, 2] - 3000) / 3000)
#' env_r <- c(r1, r2)
#' names(env_r) <- c("x_grad", "y_grad")
#' res <- null_msr(env_r, n_rep = 2L, engine = "exact_mem", seed = 1L)
#' res$diagnostics$max_cor_err
#' @export
null_msr <- function(env,
                         coords = NULL,
                         n_rep = 1L,
                         engine = c("auto", "exact_mem", "lanczos_mem", "dct_spectral", "fft_spectral"),
                         graph = c("auto", "queen", "rook", "knn", "gabriel", "inv_dist"),
                         style = c("binary", "inv_dist"),
                         knn_k = 8L,
                         max_dist = NULL,
                         disconnected = c("within_component", "bridge_mst", "knn_fallback", "error"),
                         island_means = c("fixed", "permute_similar_area"),
                         msr_type = c("singleton", "pair", "triplet"),
                         k_mem = NULL,
                         k_max = 300L,
                         min_var_explained = 0.90,
                         residual_mode = c("orthogonal_householder", "fixed_conditional", "none"),
                         marginal = c("spectral", "rank_remap"),
                         basis = NULL,
                         return_basis = FALSE,
                         return_raster = inherits(env, "SpatRaster") && is.null(rows),
                         rows = NULL,
                         is_lonlat = NULL,
                         seed = 1L,
                         n_threads = 1L) {
  engine        <- match.arg(engine)
  graph         <- match.arg(graph)
  style         <- match.arg(style)
  disconnected  <- match.arg(disconnected)
  island_means  <- match.arg(island_means)
  msr_type      <- match.arg(msr_type)
  residual_mode <- match.arg(residual_mode)
  marginal      <- match.arg(marginal)
  n_rep         <- .fnull_validate_int_scalar(n_rep, "n_rep", 1L)
  nt            <- .fnull_resolve_threads(n_threads)
  knn_k         <- .fnull_validate_int_scalar(knn_k, "knn_k", 1L)
  k_max         <- .fnull_validate_int_scalar(k_max, "k_max", 1L)
  if (!is.null(k_mem)) {
    k_mem <- .fnull_validate_int_scalar(k_mem, "k_mem", 1L)
  }
  if (!is.numeric(min_var_explained) || length(min_var_explained) != 1L ||
      !is.finite(min_var_explained) || min_var_explained < 0 || min_var_explained > 1) {
    stop("`min_var_explained` must be a single finite number in [0, 1].", call. = FALSE)
  }

  # Extract valid numeric predictor matrix X and grid geometry
  r_tmpl <- NULL
  H <- 0L; W <- 0L; crs_str <- ""
  valid_cells <- integer(0)
  if (inherits(env, "SpatRaster")) {
    r_tmpl <- env[[1L]]
    H <- as.integer(terra::nrow(r_tmpl))
    W <- as.integer(terra::ncol(r_tmpl))
    crs_str <- as.character(terra::crs(r_tmpl))[1L]
    if (is.null(is_lonlat)) is_lonlat <- isTRUE(terra::is.lonlat(r_tmpl))
    vals <- terra::values(env, mat = TRUE)
    storage.mode(vals) <- "double"
    ok <- stats::complete.cases(vals)
    for (j in seq_len(ncol(vals))) ok <- ok & is.finite(vals[, j])
    valid_cells <- which(ok)
    if (length(valid_cells) < 3L) stop("`env` raster has fewer than 3 complete finite cells.", call. = FALSE)
    X <- vals[valid_cells, , drop = FALSE]
    xy <- terra::xyFromCell(r_tmpl, valid_cells)
    cx <- as.numeric(xy[, 1L]); cy <- as.numeric(xy[, 2L])
    var_names <- names(env)
  } else if (inherits(env, "esm_null_pool")) {
    df_p <- env$data
    num_c <- setdiff(names(df_p)[vapply(df_p, is.numeric, logical(1))], c("x", "y"))
    if (!length(num_c)) stop("`esm_null_pool` contains no numeric predictors.", call. = FALSE)
    X <- as.matrix(df_p[, num_c, drop = FALSE])
    storage.mode(X) <- "double"
    ok <- stats::complete.cases(X) & is.finite(df_p$x) & is.finite(df_p$y)
    for (j in seq_len(ncol(X))) ok <- ok & is.finite(X[, j])
    valid_cells <- which(ok)
    X <- X[valid_cells, , drop = FALSE]
    cx <- as.numeric(df_p$x[valid_cells]); cy <- as.numeric(df_p$y[valid_cells])
    if (!is.null(env$grid)) {
      H <- as.integer(env$grid$nr); W <- as.integer(env$grid$nc)
      crs_str <- as.character(env$grid$crs)[1L]
      if (is.null(is_lonlat)) is_lonlat <- isTRUE(env$grid$is_lonlat)
    }
    var_names <- num_c
  } else {
    X_df <- as.data.frame(env)
    is_num <- vapply(X_df, is.numeric, logical(1))
    if (!all(is_num)) {
      stop("`null_msr()` supports continuous numeric predictors only; handle categorical predictors separately.", call. = FALSE)
    }
    if (is.null(coords)) stop("`coords` (x, y) must be supplied when `env` is a matrix or data.frame.", call. = FALSE)
    cdf <- as.data.frame(coords)
    xc <- intersect(c("x", "lon", "longitude"), names(cdf))[1L]
    yc <- intersect(c("y", "lat", "latitude"), names(cdf))[1L]
    if (is.na(xc) || is.na(yc)) { xc <- names(cdf)[1L]; yc <- names(cdf)[2L] }
    X <- as.matrix(X_df); storage.mode(X) <- "double"
    if (nrow(cdf) != nrow(X)) stop("`coords` row count must match `env`.", call. = FALSE)
    ok <- stats::complete.cases(X) & is.finite(cdf[[xc]]) & is.finite(cdf[[yc]])
    for (j in seq_len(ncol(X))) ok <- ok & is.finite(X[, j])
    valid_cells <- which(ok)
    X <- X[valid_cells, , drop = FALSE]
    cx <- as.numeric(cdf[[xc]][valid_cells]); cy <- as.numeric(cdf[[yc]][valid_cells])
    var_names <- colnames(X)
    if (is.null(var_names)) var_names <- paste0("V", seq_len(ncol(X)))
  }
  is_lonlat <- isTRUE(is_lonlat)
  n <- nrow(X)
  p <- ncol(X)
  colnames(X) <- var_names
  if (is_lonlat && any(cy < -90.0 | cy > 90.0)) {
    stop("Geographic latitude coordinates (`y`/`lat`) must lie within [-90, 90] degrees.", call. = FALSE)
  }

  # Validate optional 1-based row subset
  rows_1b <- NULL
  query_rows_0b <- NULL
  if (!is.null(rows)) {
    if (!is.numeric(rows) || length(rows) < 1L || any(!is.finite(rows)) ||
        any(rows != floor(rows)) || any(rows < 1 | rows > n)) {
      stop(sprintf("`rows` must be NULL or a non-empty vector of finite 1-based integers in 1..%d.", n),
           call. = FALSE)
    }
    if (isTRUE(return_raster)) {
      stop("`return_raster = TRUE` cannot be combined with subset `rows`; set `return_raster = FALSE`.",
           call. = FALSE)
    }
    rows_1b <- as.integer(rows)
    query_rows_0b <- as.integer(rows_1b - 1L)
  }

  if (msr_type == "triplet" && p != 1L) {
    stop("`msr_type = 'triplet'` implements Wagner & Dray's constrained univariate triplet algorithm and requires strictly 1 predictor (p = 1); use `'singleton'` or `'pair'` for multivariate MSR.",
         call. = FALSE)
  }

  # Constant-predictor guard
  col_sds <- apply(X, 2L, stats::sd)
  const_cols <- which(!is.finite(col_sds) | col_sds <= 1e-15)
  active_cols <- setdiff(seq_len(p), const_cols)
  if (!length(active_cols)) stop("All predictors in `env` are constant; MSR is undefined.", call. = FALSE)

  has_grid <- (H > 0L && W > 0L && length(valid_cells) == n)
  fill_frac <- if (has_grid) n / (as.numeric(H) * as.numeric(W)) else 0.0

  if (graph == "auto") graph <- if (has_grid) "queen" else "knn"
  if (engine == "auto") {
    engine <- if (n <= 2000L) {
      "exact_mem"
    } else if (has_grid && n > 50000L && fill_frac >= 0.95) {
      "dct_spectral"
    } else {
      "lanczos_mem"
    }
  }
  if (engine %in% c("dct_spectral", "fft_spectral") && !has_grid) {
    stop("`engine = 'dct_spectral'` / `'fft_spectral'` requires a gridded `SpatRaster` or raster-backed pool.", call. = FALSE)
  }

  X_act <- X[, active_cols, drop = FALSE]
  p_act <- ncol(X_act)
  obs_min <- apply(X_act, 2L, min)
  obs_max <- apply(X_act, 2L, max)
  obs_cor <- if (p_act >= 2L) stats::cor(X_act) else matrix(1.0, 1L, 1L)

  graph_code <- switch(graph, queen = 0L, rook = 1L, knn = 2L, gabriel = 3L, inv_dist = 4L)
  style_code <- if (style == "binary") 0L else 1L
  disc_code  <- switch(disconnected, within_component = 0L, bridge_mst = 1L, knn_fallback = 2L, error = 3L)
  msr_code   <- switch(msr_type, singleton = 0L, pair = 1L, triplet = 2L)
  res_code   <- switch(residual_mode, orthogonal_householder = 0L, fixed_conditional = 1L, none = 2L)
  rank_remap <- identical(marginal, "rank_remap")
  md_val     <- if (is.null(max_dist)) NA_real_ else as.numeric(max_dist)

  fp_key <- .fnull_msr_fingerprint(valid_cells, cx, cy, H, W, crs_str, graph, style,
                                  knn_k, md_val, is_lonlat, disconnected, engine,
                                  k_mem, n, k_max = k_max, min_var_explained = min_var_explained)

  # Build / validate graph & basis (also check optional keyed cache on esm_null_pool)
  basis_obj <- NULL
  if (is.null(basis) && inherits(env, "esm_null_pool") && !is.null(env$msr_basis) &&
      is.list(env$msr_basis) && !is.null(env$msr_basis[[fp_key]])) {
    basis <- env$msr_basis[[fp_key]]
  }
  use_cached <- !is.null(basis) && is.list(basis) && identical(basis$fingerprint, fp_key)
  if (!is.null(basis) && !use_cached) {
    warning("Supplied `basis` fingerprint does not match current domain/graph/engine; recomputing fresh basis.", call. = FALSE)
  }

  # Validate cached graph contract on reuse
  is_valid_cached_graph <- function(g, n_exp) {
    is.list(g) && is.integer(g$row_ptr) && is.integer(g$col_idx) && is.numeric(g$w_val) &&
      length(g$row_ptr) == (n_exp + 1L) && length(g$col_idx) == length(g$w_val) &&
      length(g$comp_id) == n_exp && !anyNA(g$row_ptr) && !anyNA(g$col_idx) &&
      all(is.finite(g$w_val)) && g$row_ptr[1L] == 0L &&
      all(diff(g$row_ptr) >= 0L) && g$row_ptr[n_exp + 1L] == length(g$col_idx) &&
      (length(g$col_idx) == 0L || all(g$col_idx >= 0L & g$col_idx < n_exp)) &&
      is.numeric(g$s0) && length(g$s0) == 1L && is.finite(g$s0)
  }

  # Always build CSR graph for exact observed/null Moran's I diagnostics (O(N) on grids)
  g_obj <- if (use_cached && is_valid_cached_graph(basis$graph, n)) {
    basis$graph
  } else {
    if (use_cached && !is.null(basis$graph)) {
      warning("Cached `basis$graph` failed CSR invariant validation; rebuilding fresh graph and basis.", call. = FALSE)
      use_cached <- FALSE
    }
    msr_build_graph_cpp(
      x = cx, y = cy,
      valid_cells_1b = if (has_grid) as.integer(valid_cells) else integer(0),
      H = H, W = W,
      graph_code = graph_code,
      style_code = style_code,
      knn_k = as.integer(knn_k),
      max_dist = md_val,
      disc_code = disc_code,
      is_lonlat = is_lonlat
    )
  }

  obs_moran <- if (g_obj$s0 > 0) {
    as.numeric(csr_morans_i_cpp(g_obj$row_ptr, g_obj$col_idx, g_obj$w_val, g_obj$s0, X_act, n_threads = 1L))
  } else rep(NA_real_, p_act)
  names(obs_moran) <- var_names[active_cols]

  reps_act <- NULL
  res_share <- rep(0.0, p_act)
  pair_gap_bounds <- rep(0.0, n_rep)
  comp_diag <- list(n_components = g_obj$n_components, n_comp_raw = g_obj$n_comp_raw,
                    n_small_components = 0L, max_ritz_residual = 0.0,
                    lanczos_converged = TRUE, lanczos_tol = 1e-8,
                    lanczos_restarts = 0L)
  spectral_grid <- engine %in% c("dct_spectral", "fft_spectral")
  complete_rectangle <- has_grid && n == as.double(H) * W
  within_components <- !spectral_grid && disconnected == "within_component" && g_obj$n_components > 1L

  if (spectral_grid) {
    spec_code <- if (engine == "dct_spectral") 0L else 1L
    if (!complete_rectangle) {
      warning(sprintf(
        "`engine = '%s'` on a masked grid (fill_fraction = %.6f) mean-fills masked cells before spectral randomization. Land-only Moran's I and cross-correlation can change.",
        engine, fill_frac
      ), call. = FALSE)
    }
    sp_res <- msr_spectral_grid_cpp(
      X_valid = X_act, valid_cells_1b = as.integer(valid_cells),
      H = H, W = W, n_rep = n_rep, spec_mode = spec_code,
      rank_remap = rank_remap, seed = as.integer(seed), n_threads = nt,
      query_rows = query_rows_0b
    )
    reps_act <- sp_res$replicates
    if (isTRUE(return_basis)) {
      basis_obj <- list(fingerprint = fp_key, engine = engine, graph = g_obj)
    }
  } else if (within_components) {
    # Archipelago-safe per-component MEMs (fixed island means by default, stratified K!)
    comp_ids <- g_obj$comp_id
    u_comps <- sort(unique(comp_ids))
    c_sizes <- tabulate(comp_ids, nbins = max(u_comps))
    usable_comps <- u_comps[c_sizes[u_comps] >= 3L]
    small_comps  <- u_comps[c_sizes[u_comps] < 3L]
    comp_diag$n_small_components <- length(small_comps)

    k_tot_target <- if (!is.null(k_mem)) as.integer(k_mem) else min(as.integer(k_max), max(32L, as.integer(floor(n / 8))))
    n_usable_tot <- sum(c_sizes[usable_comps])

    comp_bases <- if (use_cached && !is.null(basis$comp_bases)) {
      basis$comp_bases
    } else {
      cb <- vector("list", length(u_comps))
      names(cb) <- as.character(u_comps)
      for (cid in usable_comps) {
        idx_c <- which(comp_ids == cid)
        nc <- length(idx_c)
        # Build component-local CSR graph cleanly
        g_c <- msr_build_graph_cpp(
          x = cx[idx_c], y = cy[idx_c],
          valid_cells_1b = if (has_grid) as.integer(valid_cells[idx_c]) else integer(0),
          H = H, W = W, graph_code = graph_code, style_code = style_code,
          knn_k = min(as.integer(knn_k), nc - 1L), max_dist = md_val,
          disc_code = 0L, is_lonlat = is_lonlat
        )
        if (g_c$s0 <= 0) next
        if (engine == "exact_mem" || nc <= 400L) {
          b_c <- msr_exact_basis_cpp(g_c$row_ptr, g_c$col_idx, g_c$w_val, nc, g_c$s0)
          b_c$max_residual <- 0.0
        } else {
          kc <- max(1L, min(nc - 1L, as.integer(round(k_tot_target * (nc / max(1, n_usable_tot))))))
          b_c <- msr_lanczos_basis_cpp(g_c$row_ptr, g_c$col_idx, g_c$w_val, nc, g_c$s0,
                                       k_req = kc, seed = as.integer(seed) + cid, n_threads = nt)
        }
        b_c$idx <- idx_c
        cb[[as.character(cid)]] <- b_c
      }
      cb
    }

    has_basis <- vapply(comp_bases[as.character(u_comps)], Negate(is.null), logical(1L))
    uses_exact_basis <- has_basis & (engine == "exact_mem" | c_sizes[u_comps] <= 400L)
    exact_moran <- uses_exact_basis & msr_type %in% c("singleton", "triplet") & marginal == "spectral"
    exact_lanczos_covariance <- has_basis & !uses_exact_basis & msr_type == "singleton" &
      residual_mode == "orthogonal_householder" & marginal == "spectral"
    comp_diag$guarantees <- data.frame(
      component = u_comps, n_cells = c_sizes[u_comps],
      solver = ifelse(uses_exact_basis, "exact_mem", ifelse(has_basis, "lanczos_mem", "unchanged")),
      exact_centred_moran = exact_moran,
      exact_covariance = exact_moran | exact_lanczos_covariance,
      row.names = NULL
    )

    # Assemble per-replicate outputs across components
    res_num <- numeric(p_act)
    res_den <- numeric(p_act)
    max_ritz <- 0.0
    all_conv <- TRUE
    tol_used <- 1e-8
    max_rst  <- 0L

    if (is.null(rows_1b)) {
      reps_act <- lapply(seq_len(n_rep), function(r) X_act)
      for (cid in usable_comps) {
        b_c <- comp_bases[[as.character(cid)]]
        if (is.null(b_c)) next
        max_ritz <- max(max_ritz, as.numeric(b_c$max_residual %||% 0.0))
        if (identical(b_c$converged, FALSE)) all_conv <- FALSE
        if (!is.null(b_c$tol) && is.finite(b_c$tol)) tol_used <- as.numeric(b_c$tol)
        if (!is.null(b_c$n_restarts)) max_rst <- max(max_rst, as.integer(b_c$n_restarts))
        idx_c <- b_c$idx
        Xc <- X_act[idx_c, , drop = FALSE]
        dr <- msr_draw_from_basis_cpp(
          X = Xc, V_K = b_c$vectors, evals = b_c$values,
          n_rep = n_rep, msr_type = msr_code, residual_mode = res_code,
          rank_remap = FALSE, seed = as.integer(seed) + cid * 37L, n_threads = nt
        )
        for (r in seq_len(n_rep)) reps_act[[r]][idx_c, ] <- dr$replicates[[r]]
        pair_gap_bounds <- pmax(pair_gap_bounds, as.numeric(dr$pair_gap_bound))
        zc_ss <- colSums(scale(Xc, scale = FALSE)^2)
        res_num <- res_num + zc_ss * as.numeric(dr$residual_share)
        res_den <- res_den + zc_ss
      }
      if (island_means == "permute_similar_area" && length(usable_comps) >= 2L) {
        areas <- c_sizes[usable_comps]
        ord_a <- order(areas)
        grp_sz <- max(2L, as.integer(ceiling(length(usable_comps) / max(1L, floor(length(usable_comps) / 4L)))))
        c_means <- vapply(usable_comps, function(cid) colMeans(X_act[comp_ids == cid, , drop = FALSE]),
                          numeric(p_act))
        if (p_act == 1L) c_means <- matrix(c_means, nrow = 1L)
        for (r in seq_len(n_rep)) {
          .fnull_with_seed(as.integer(seed) + r * 7919L, {
            for (start_i in seq(1L, length(ord_a), by = grp_sz)) {
              end_i <- min(length(ord_a), start_i + grp_sz - 1L)
              if (end_i <= start_i) next
              sub_pos <- ord_a[start_i:end_i]
              perm_pos <- sample(sub_pos)
              for (ii in seq_along(sub_pos)) {
                cid_dst <- usable_comps[sub_pos[ii]]
                idx_d <- which(comp_ids == cid_dst)
                delta <- c_means[, perm_pos[ii]] - c_means[, sub_pos[ii]]
                for (j in seq_len(p_act)) reps_act[[r]][idx_d, j] <- reps_act[[r]][idx_d, j] + delta[j]
              }
            }
          })
        }
      }
      if (rank_remap) {
        for (j in seq_len(p_act)) {
          os <- sort(X_act[, j])
          for (r in seq_len(n_rep)) {
            ord_v <- order(reps_act[[r]][, j])
            reps_act[[r]][ord_v, j] <- os
          }
        }
      }
    } else if (!rank_remap) {
      # Direct subset synthesis across components (rank_remap == FALSE)
      reps_act <- lapply(seq_len(n_rep), function(r) X_act[rows_1b, , drop = FALSE])
      rows_comp <- comp_ids[rows_1b]
      for (cid in usable_comps) {
        b_c <- comp_bases[[as.character(cid)]]
        if (is.null(b_c)) next
        max_ritz <- max(max_ritz, as.numeric(b_c$max_residual %||% 0.0))
        if (identical(b_c$converged, FALSE)) all_conv <- FALSE
        if (!is.null(b_c$tol) && is.finite(b_c$tol)) tol_used <- as.numeric(b_c$tol)
        if (!is.null(b_c$n_restarts)) max_rst <- max(max_rst, as.integer(b_c$n_restarts))
        idx_c <- b_c$idx
        hit <- which(rows_comp == cid)
        if (!length(hit)) next
        Xc <- X_act[idx_c, , drop = FALSE]
        local_0b <- as.integer(match(rows_1b[hit], idx_c) - 1L)
        dr <- msr_draw_from_basis_cpp(
          X = Xc, V_K = b_c$vectors, evals = b_c$values,
          n_rep = n_rep, msr_type = msr_code, residual_mode = res_code,
          rank_remap = FALSE, seed = as.integer(seed) + cid * 37L, n_threads = nt,
          query_rows = local_0b
        )
        for (r in seq_len(n_rep)) reps_act[[r]][hit, ] <- dr$replicates[[r]]
        pair_gap_bounds <- pmax(pair_gap_bounds, as.numeric(dr$pair_gap_bound))
        zc_ss <- colSums(scale(Xc, scale = FALSE)^2)
        res_num <- res_num + zc_ss * as.numeric(dr$residual_share)
        res_den <- res_den + zc_ss
      }
      if (island_means == "permute_similar_area" && length(usable_comps) >= 2L) {
        areas <- c_sizes[usable_comps]
        ord_a <- order(areas)
        grp_sz <- max(2L, as.integer(ceiling(length(usable_comps) / max(1L, floor(length(usable_comps) / 4L)))))
        c_means <- vapply(usable_comps, function(cid) colMeans(X_act[comp_ids == cid, , drop = FALSE]),
                          numeric(p_act))
        if (p_act == 1L) c_means <- matrix(c_means, nrow = 1L)
        for (r in seq_len(n_rep)) {
          .fnull_with_seed(as.integer(seed) + r * 7919L, {
            for (start_i in seq(1L, length(ord_a), by = grp_sz)) {
              end_i <- min(length(ord_a), start_i + grp_sz - 1L)
              if (end_i <= start_i) next
              sub_pos <- ord_a[start_i:end_i]
              perm_pos <- sample(sub_pos)
              for (ii in seq_along(sub_pos)) {
                cid_dst <- usable_comps[sub_pos[ii]]
                hit_d <- which(rows_comp == cid_dst)
                if (!length(hit_d)) next
                delta <- c_means[, perm_pos[ii]] - c_means[, sub_pos[ii]]
                for (j in seq_len(p_act)) reps_act[[r]][hit_d, j] <- reps_act[[r]][hit_d, j] + delta[j]
              }
            }
          })
        }
      }
    } else {
      # Subset + rank_remap == TRUE: 1 full replicate at a time -> global rank_remap -> subset -> free!
      obs_sorted_list <- lapply(seq_len(p_act), function(j) sort(X_act[, j]))
      c_means <- NULL
      ord_a <- integer(0)
      grp_sz <- 2L
      if (island_means == "permute_similar_area" && length(usable_comps) >= 2L) {
        areas <- c_sizes[usable_comps]
        ord_a <- order(areas)
        grp_sz <- max(2L, as.integer(ceiling(length(usable_comps) / max(1L, floor(length(usable_comps) / 4L)))))
        c_means <- vapply(usable_comps, function(cid) colMeans(X_act[comp_ids == cid, , drop = FALSE]),
                          numeric(p_act))
        if (p_act == 1L) c_means <- matrix(c_means, nrow = 1L)
      }
      reps_act <- vector("list", n_rep)
      for (r in seq_len(n_rep)) {
        M_r <- X_act
        for (cid in usable_comps) {
          b_c <- comp_bases[[as.character(cid)]]
          if (is.null(b_c)) next
          if (r == 1L) {
            max_ritz <- max(max_ritz, as.numeric(b_c$max_residual %||% 0.0))
            if (identical(b_c$converged, FALSE)) all_conv <- FALSE
            if (!is.null(b_c$tol) && is.finite(b_c$tol)) tol_used <- as.numeric(b_c$tol)
            if (!is.null(b_c$n_restarts)) max_rst <- max(max_rst, as.integer(b_c$n_restarts))
          }
          idx_c <- b_c$idx
          Xc <- X_act[idx_c, , drop = FALSE]
          dr <- msr_draw_from_basis_cpp(
            X = Xc, V_K = b_c$vectors, evals = b_c$values,
            n_rep = 1L, msr_type = msr_code, residual_mode = res_code,
            rank_remap = FALSE, seed = as.integer(seed) + cid * 37L, n_threads = 1L,
            rep_start = as.integer(r - 1L)
          )
          M_r[idx_c, ] <- dr$replicates[[1L]]
          pair_gap_bounds[r] <- max(pair_gap_bounds[r], as.numeric(dr$pair_gap_bound[1L]))
          if (r == 1L) {
            zc_ss <- colSums(scale(Xc, scale = FALSE)^2)
            res_num <- res_num + zc_ss * as.numeric(dr$residual_share)
            res_den <- res_den + zc_ss
          }
        }
        if (!is.null(c_means)) {
          .fnull_with_seed(as.integer(seed) + r * 7919L, {
            for (start_i in seq(1L, length(ord_a), by = grp_sz)) {
              end_i <- min(length(ord_a), start_i + grp_sz - 1L)
              if (end_i <= start_i) next
              sub_pos <- ord_a[start_i:end_i]
              perm_pos <- sample(sub_pos)
              for (ii in seq_along(sub_pos)) {
                cid_dst <- usable_comps[sub_pos[ii]]
                idx_d <- which(comp_ids == cid_dst)
                delta <- c_means[, perm_pos[ii]] - c_means[, sub_pos[ii]]
                for (j in seq_len(p_act)) M_r[idx_d, j] <- M_r[idx_d, j] + delta[j]
              }
            }
          })
        }
        for (j in seq_len(p_act)) {
          ord_v <- order(M_r[, j])
          M_r[ord_v, j] <- obs_sorted_list[[j]]
        }
        reps_act[[r]] <- M_r[rows_1b, , drop = FALSE]
      }
    }
    comp_diag$max_ritz_residual <- max_ritz
    comp_diag$lanczos_converged <- all_conv
    comp_diag$lanczos_tol       <- tol_used
    comp_diag$lanczos_restarts  <- max_rst
    res_share <- ifelse(res_den > 1e-24, res_num / res_den, 0.0)

    if (isTRUE(return_basis)) {
      basis_obj <- list(fingerprint = fp_key, engine = engine, graph = g_obj,
                        comp_bases = comp_bases, disconnected = disconnected)
    }
  } else {
    # Single connected domain (exact_mem or lanczos_mem)
    b_single <- NULL
    if (use_cached && !is.null(basis$single_basis) && is.list(basis$single_basis) &&
        is.matrix(basis$single_basis$vectors) && nrow(basis$single_basis$vectors) == n &&
        is.numeric(basis$single_basis$values) && length(basis$single_basis$values) == ncol(basis$single_basis$vectors)) {
      b_cand <- basis$single_basis
      if (engine == "lanczos_mem" && is.null(k_mem) && min_var_explained > 0) {
        # re-evaluate variance coverage against CURRENT centred predictors before reusing adaptive basis!
        k_lim <- min(k_max, n - 1L)
        Z_chk <- scale(X_act, scale = FALSE)
        ss_tot <- colSums(Z_chk^2)
        ss_proj <- colSums(crossprod(b_cand$vectors, Z_chk)^2)
        min_exp <- if (any(ss_tot > 0)) min(ss_proj[ss_tot > 0] / ss_tot[ss_tot > 0]) else 1.0
        if (is.finite(min_exp) && (min_exp >= min_var_explained || ncol(b_cand$vectors) >= k_lim)) {
          b_single <- b_cand
        }
      } else {
        b_single <- b_cand
      }
    }
    if (is.null(b_single)) {
      if (engine == "exact_mem") {
        b_single <- msr_exact_basis_cpp(g_obj$row_ptr, g_obj$col_idx, g_obj$w_val, n, g_obj$s0)
        b_single$max_residual <- 0.0
        b_single$converged <- TRUE
        b_single$tol <- 1e-8
        b_single$n_restarts <- 0L
      } else {
        # adaptive Lanczos K stepping until min_var_explained is met (or k_max / n-1 reached)
        k_lim <- min(k_max, n - 1L)
        if (!is.null(k_mem)) {
          k_use <- max(1L, min(n - 1L, as.integer(k_mem)))
          b_try <- msr_lanczos_basis_cpp(g_obj$row_ptr, g_obj$col_idx, g_obj$w_val, n, g_obj$s0,
                                         k_req = k_use, seed = as.integer(seed), n_threads = nt)
        } else {
          Z_chk <- scale(X_act, scale = FALSE)
          ss_tot <- colSums(Z_chk^2)
          k_start <- if (use_cached && !is.null(basis$single_basis) && is.matrix(basis$single_basis$vectors)) {
            k_old <- ncol(basis$single_basis$vectors)
            min(k_lim, max(k_old * 2L, k_old + 64L))
          } else {
            min(k_lim, max(32L, as.integer(floor(n / 8))))
          }
          k_cur <- k_start
          repeat {
            b_try <- msr_lanczos_basis_cpp(g_obj$row_ptr, g_obj$col_idx, g_obj$w_val, n, g_obj$s0,
                                           k_req = k_cur, seed = as.integer(seed), n_threads = nt)
            if (ncol(b_try$vectors) == 0L || k_cur >= k_lim || min_var_explained <= 0) break
            ss_proj <- colSums(crossprod(b_try$vectors, Z_chk)^2)
            min_exp <- if (any(ss_tot > 0)) min(ss_proj[ss_tot > 0] / ss_tot[ss_tot > 0]) else 1.0
            if (is.finite(min_exp) && min_exp >= min_var_explained) break
            k_next <- min(k_lim, max(k_cur * 2L, k_cur + 64L))
            if (k_next <= k_cur) break
            k_cur <- k_next
          }
        }
        b_single <- b_try
      }
    }
    comp_diag$max_ritz_residual <- as.numeric(b_single$max_residual %||% 0.0)
    comp_diag$lanczos_converged <- !identical(b_single$converged, FALSE)
    comp_diag$lanczos_tol       <- as.numeric(b_single$tol %||% 1e-8)
    comp_diag$lanczos_restarts  <- as.integer(b_single$n_restarts %||% 0L)
    dr <- msr_draw_from_basis_cpp(
      X = X_act, V_K = b_single$vectors, evals = b_single$values,
      n_rep = n_rep, msr_type = msr_code, residual_mode = res_code,
      rank_remap = rank_remap, seed = as.integer(seed), n_threads = nt,
      query_rows = query_rows_0b
    )
    reps_act <- dr$replicates
    res_share <- as.numeric(dr$residual_share)
    pair_gap_bounds <- as.numeric(dr$pair_gap_bound)
    if (isTRUE(return_basis)) {
      basis_obj <- list(fingerprint = fp_key, engine = engine, graph = g_obj,
                        single_basis = b_single, disconnected = disconnected)
    }
  }

  # Reinsert any constant columns untouched & compute diagnostics
  X_base <- if (is.null(rows_1b)) X else X[rows_1b, , drop = FALSE]
  rn_base <- rownames(X_base)
  if (length(active_cols) == p) {
    reps_full <- lapply(seq_len(n_rep), function(r) {
      M <- reps_act[[r]]
      dimnames(M) <- list(rn_base, var_names)
      M
    })
  } else {
    reps_full <- lapply(seq_len(n_rep), function(r) {
      M <- X_base
      M[, active_cols] <- reps_act[[r]]
      colnames(M) <- var_names
      M
    })
  }

  null_moran_mat <- matrix(NA_real_, nrow = n_rep, ncol = p_act,
                           dimnames = list(NULL, var_names[active_cols]))
  max_cor_errs <- rep(NA_real_, n_rep)
  land_var_ratios <- matrix(NA_real_, nrow = n_rep, ncol = p_act,
                            dimnames = list(NULL, var_names[active_cols]))
  land_cov_diffs <- rep(NA_real_, n_rep)
  obs_vars <- apply(X_act, 2L, stats::var)
  obs_cov  <- stats::cov(X_act)
  support_viol <- logical(p_act)
  names(support_viol) <- var_names[active_cols]

  for (r in seq_len(n_rep)) {
    Mr <- reps_act[[r]]
    if (is.null(rows_1b)) {
      if (g_obj$s0 > 0) {
        null_moran_mat[r, ] <- as.numeric(csr_morans_i_cpp(g_obj$row_ptr, g_obj$col_idx, g_obj$w_val, g_obj$s0, Mr, n_threads = 1L))
      }
      null_vars <- apply(Mr, 2L, stats::var)
      land_var_ratios[r, ] <- ifelse(obs_vars > 1e-24, null_vars / obs_vars, 1.0)
      land_cov_diffs[r] <- max(abs(stats::cov(Mr) - obs_cov), na.rm = TRUE)
      if (p_act >= 2L) {
        cr <- stats::cor(Mr)
        max_cor_errs[r] <- max(abs(cr - obs_cor), na.rm = TRUE)
      } else {
        max_cor_errs[r] <- 0.0
      }
    }
    for (j in seq_len(p_act)) {
      if (obs_min[j] >= 0 && min(Mr[, j]) < -1e-9) support_viol[j] <- TRUE
    }
  }

  mean_null_moran <- if (is.null(rows_1b)) colMeans(null_moran_mat, na.rm = TRUE) else stats::setNames(rep(NA_real_, p_act), var_names[active_cols])
  delta_moran <- mean_null_moran - obs_moran
  names(res_share) <- var_names[active_cols]
  land_var_ratio_mean <- if (is.null(rows_1b)) colMeans(land_var_ratios, na.rm = TRUE) else stats::setNames(rep(NA_real_, p_act), var_names[active_cols])
  land_cov_max_diff <- if (any(is.finite(land_cov_diffs))) max(land_cov_diffs, na.rm = TRUE) else NA_real_
  max_cor_err_val <- if (any(is.finite(max_cor_errs))) max(max_cor_errs, na.rm = TRUE) else NA_real_

  # propagate native convergence flag and warn whenever solver tolerance is unmet!
  if (engine == "lanczos_mem" &&
      (!isTRUE(comp_diag$lanczos_converged) ||
       !is.finite(comp_diag$max_ritz_residual) ||
       comp_diag$max_ritz_residual > comp_diag$lanczos_tol)) {
    warning(sprintf(
      "`lanczos_mem` eigenbasis did not meet solver tolerance (converged = %s, max_ritz_residual = %.2e, tol = %.2e, restarts = %d); consider increasing `k_mem`/`k_max` or using `exact_mem`.",
      as.character(isTRUE(comp_diag$lanczos_converged)),
      comp_diag$max_ritz_residual, comp_diag$lanczos_tol, comp_diag$lanczos_restarts
    ), call. = FALSE)
  }
  if (engine == "lanczos_mem" && (any(res_share > max(0.10, 1.0 - min_var_explained)) || any(abs(delta_moran) > 0.05, na.rm = TRUE))) {
    warning(sprintf(
      "Truncated `lanczos_mem` left elevated residual variance or Moran's I shift (max residual_share = %.2f, target <= %.2f, max |delta I| = %.3f); increase `k_mem`/`k_max` or use `exact_mem`/`dct_spectral`.",
      max(res_share), 1.0 - min_var_explained, max(abs(delta_moran), na.rm = TRUE)
    ), call. = FALSE)
  }
  if (marginal == "spectral" && any(support_viol)) {
    warning(sprintf(
      "Spectral MSR produced negative values on non-negative predictor(s): %s. Use `marginal = 'rank_remap'` if strict empirical support bounds are required.",
      paste(names(support_viol)[support_viol], collapse = ", ")
    ), call. = FALSE)
  }

  rasters_out <- NULL
  if (isTRUE(return_raster) && !is.null(r_tmpl)) {
    nc_tot <- terra::ncell(r_tmpl)
    rasters_out <- lapply(seq_len(n_rep), function(r) {
      Mr <- reps_full[[r]]
      lyrs <- lapply(seq_len(p), function(j) {
        v <- rep(NA_real_, nc_tot)
        v[valid_cells] <- Mr[, j]
        rl <- terra::rast(r_tmpl)
        terra::values(rl) <- v
        names(rl) <- var_names[j]
        rl
      })
      terra::rast(lyrs)
    })
  }

  # honest preservation labels when masked grid uses dct_spectral/fft_spectral
  preserved_vec <- if (within_components) {
    c("component_centred_spatial_structure", "zero_edge_loss")
  } else if (engine == "exact_mem" && msr_type == "singleton" && marginal == "spectral") {
    c("exact_per_predictor_morans_I", "exact_cross_predictor_covariance", "zero_edge_loss")
  } else if (engine == "lanczos_mem" && residual_mode == "orthogonal_householder" && marginal == "spectral") {
    c("top_K_moran_spectrum", "exact_cross_predictor_covariance", "zero_edge_loss")
  } else if (engine == "dct_spectral" && complete_rectangle &&
             g_obj$n_comp_raw == 1L && marginal == "spectral") {
    c("neumann_dct_spectrum_full_rectangle", "cross_spectral_coherence", "zero_edge_loss")
  } else if (spectral_grid && !complete_rectangle) {
    c("approximate_masked_grid_spectral_structure", "zero_edge_loss")
  } else {
    c("spatial_autocorrelation_structure", "cross_predictor_structure", "zero_edge_loss")
  }

  out <- structure(
    list(
      replicates  = reps_full,
      rasters     = rasters_out,
      basis       = basis_obj,
      valid_cells = valid_cells,
      diagnostics = list(
        obs_moran           = obs_moran,
        null_moran_mean     = mean_null_moran,
        null_moran_by_rep   = null_moran_mat,
        delta_moran         = delta_moran,
        land_only_moran     = mean_null_moran,
        land_var_ratio      = land_var_ratio_mean,
        land_cov_max_diff   = land_cov_max_diff,
        is_complete_rect    = complete_rectangle,
        max_cor_err         = max_cor_err_val,
        residual_share      = res_share,
        max_pair_gap_bound  = max(pair_gap_bounds),
        support_violations  = support_viol,
        n_components        = comp_diag$n_components,
        n_comp_raw          = comp_diag$n_comp_raw,
        n_small_components  = comp_diag$n_small_components,
        max_ritz_residual   = comp_diag$max_ritz_residual,
        lanczos_converged   = comp_diag$lanczos_converged,
        lanczos_tol         = comp_diag$lanczos_tol,
        lanczos_restarts    = comp_diag$lanczos_restarts,
        fill_fraction       = fill_frac
      ),
      provenance  = list(
        stage          = "msr",
        null_family    = "predictor",
        engine         = engine,
        graph          = graph,
        style          = style,
        disconnected   = disconnected,
        island_means   = island_means,
        msr_type       = msr_type,
        residual_mode  = residual_mode,
        marginal       = marginal,
        min_var_explained = min_var_explained,
        k_max          = k_max,
        n_valid        = n,
        n_vars         = p,
        vars           = var_names,
        n_rep          = n_rep,
        preserved      = preserved_vec,
        fingerprint    = fp_key,
        seed           = as.integer(seed)
      )
    ),
    class = "null_msr"
  )
  if (within_components) {
    out$diagnostics$component_guarantees <- comp_diag$guarantees
  }
  .fnull_attach_esm_meta(
    out,
    function_name = "null_msr",
    engine_used   = paste0("msr_", engine),
    n_threads     = nt,
    seed          = as.integer(seed),
    null_method   = "msr",
    parity_ref    = if (engine == "exact_mem") "Wagner & Dray (2015)" else paste0("ESM-verse ", engine),
    extra         = list(null_family = "predictor", engine = engine, msr_type = msr_type,
                         disconnected = disconnected, marginal = marginal, preserved = preserved_vec)
  )
}

#' @export
print.null_msr <- function(x, ...) {
  p <- x$provenance
  d <- x$diagnostics
  cat(sprintf("<null_msr> engine='%s' (%s) | graph='%s' (%s, %d comp) | %d cells x %d vars, %d rep(s)\n",
              p$engine, p$msr_type, p$graph, p$disconnected, d$n_components, p$n_valid, p$n_vars, p$n_rep))
  dm <- if (any(is.finite(d$delta_moran))) max(abs(d$delta_moran), na.rm = TRUE) else NA_real_
  rs <- if (any(is.finite(d$residual_share))) max(d$residual_share, na.rm = TRUE) else NA_real_
  cat(sprintf("  Moran's I: max |delta|=%.4f | max |cor err|=%.2e | max resid share=%.2f\n",
              dm, d$max_cor_err, rs))
  invisible(x)
}
