# Internal helper: Higham (2002) nearest correlation matrix via alternating projections (Dykstra)
.fnull_higham_nearest_cor <- function(A, tol = 1e-10, max_iter = 200L) {
  A <- 0.5 * (A + t(A))
  n <- nrow(A)
  if (n <= 1L) return(matrix(1.0, n, n))
  Y <- A
  dS <- matrix(0.0, n, n)
  for (it in seq_len(max_iter)) {
    R <- Y - dS
    R <- 0.5 * (R + t(R))
    eg <- eigen(R, symmetric = TRUE)
    ev <- pmax(eg$values, 1e-12)
    X <- eg$vectors %*% (ev * t(eg$vectors))
    X <- 0.5 * (X + t(X))
    dS <- X - R
    Y_new <- X
    diag(Y_new) <- 1.0
    if (max(abs(Y_new - Y)) <= tol) {
      Y <- Y_new
      break
    }
    Y <- Y_new
  }
  Y <- 0.5 * (Y + t(Y))
  diag(Y) <- 1.0
  # Final gentle diagonal jitter only if tiny numerical negative eig remains
  egf <- eigen(Y, symmetric = TRUE)
  if (min(egf$values) < 0) {
    ev <- pmax(egf$values, 1e-10)
    Y <- egf$vectors %*% (ev * t(egf$vectors))
    d <- sqrt(diag(Y))
    Y <- Y / outer(d, d)
    Y <- 0.5 * (Y + t(Y))
    diag(Y) <- 1.0
  }
  Y
}

# Internal helper: safe lower-triangular Cholesky / PSD square root factor L with L L^T = R
.fnull_psd_factor <- function(R) {
  L <- nrow(R)
  if (L == 1L) return(matrix(1.0, 1L, 1L))
  R <- 0.5 * (R + t(R))
  ch <- tryCatch(t(chol(R)), error = function(e) NULL)
  if (!is.null(ch)) return(ch)
  eg <- eigen(R, symmetric = TRUE)
  ev <- pmax(eg$values, 0.0)
  # Return symmetric PSD factor (columns ordered cleanly)
  eg$vectors %*% diag(sqrt(ev), nrow = L)
}

# Internal helper: Cressie (1985) WLS variogram fitter
.fnull_fit_variogram_cressie <- function(lag, gamma, n_pairs, cov_model, max_lag, kappa = 1.5, var_z = 1.0) {
  ok <- is.finite(lag) & is.finite(gamma) & is.finite(n_pairs) & n_pairs > 0
  lag <- lag[ok]; gamma <- gamma[ok]; n_pairs <- n_pairs[ok]
  if (length(lag) < 3L || !is.finite(var_z) || var_z <= 1e-18) {
    return(list(nugget = 0.0, partial_sill = max(1e-6, var_z), range = max_lag / 3.0,
                status = "fallback_short", rss = NA_real_))
  }
  cov_fn <- function(h, rg, ps, ng) {
    u <- h / rg
    if (cov_model == "exponential") {
      ng + ps * (1.0 - exp(-u))
    } else if (cov_model == "spherical") {
      ifelse(u < 1.0, ng + ps * (1.5 * u - 0.5 * u^3), ng + ps)
    } else if (cov_model == "gaussian") {
      ng + ps * (1.0 - exp(-u * u))
    } else {
      # Matern
      uu <- sqrt(2.0 * kappa) * u
      cor_v <- ifelse(uu <= 1e-12, 1.0,
                      ifelse(uu > 700, 0.0,
                             (2^(1 - kappa) / gamma(kappa)) * (uu^kappa) * besselK(uu, kappa)))
      ng + ps * (1.0 - pmax(0.0, pmin(1.0, cor_v)))
    }
  }
  obj <- function(par) {
    ng <- exp(par[1L])
    ps <- exp(par[2L])
    rg <- exp(par[3L])
    if (!is.finite(ng) || !is.finite(ps) || !is.finite(rg)) return(1e30)
    if (rg < min(lag) * 0.1 || rg > max_lag * 3.0) return(1e30)
    if (ng + ps > var_z * 20.0) return(1e30)
    gh <- cov_fn(lag, rg, ps, ng)
    if (any(!is.finite(gh))) return(1e30)
    w <- n_pairs / pmax(gh, 1e-8 * var_z)^2
    sum(w * (gamma - gh)^2)
  }

  best_val <- Inf
  best_par <- c(log(max(1e-6 * var_z, 0.05 * var_z)), log(max(1e-6 * var_z, 0.95 * var_z)), log(max_lag * 0.3))
  for (rg_f in c(0.1, 0.25, 0.5, 0.85)) {
    for (ng_f in c(0.01, 0.15, 0.4)) {
      p0 <- c(log(max(1e-8, ng_f * var_z)), log(max(1e-8, (1 - ng_f) * var_z)), log(max(1e-6, rg_f * max_lag)))
      v0 <- obj(p0)
      if (is.finite(v0) && v0 < best_val) { best_val <- v0; best_par <- p0 }
    }
  }
  opt <- tryCatch(stats::optim(best_par, obj, method = "Nelder-Mead",
                               control = list(maxit = 400L, reltol = 1e-8)),
                  error = function(e) list(par = best_par, value = best_val))
  ng <- exp(opt$par[1L]); ps <- exp(opt$par[2L]); rg <- exp(opt$par[3L])
  # Rescale nugget + partial_sill proportionally only if wildly out of range, and flag explicitly
  tot_s <- ng + ps
  was_rescaled <- FALSE
  if (is.finite(tot_s) && tot_s > 0 && var_z > 0) {
    ratio <- var_z / tot_s
    if (ratio < 0.25 || ratio > 4.0) { ng <- ng * ratio; ps <- ps * ratio; was_rescaled <- TRUE }
  }
  # Detect unbounded variogram (no_sill)
  k_top <- min(length(gamma), 3L)
  g_tail <- utils::tail(gamma, k_top)
  no_sill <- (rg > 0.95 * max_lag) && (length(g_tail) >= 3L) && all(diff(g_tail) > 0)
  status <- if (no_sill) "no_sill" else if (was_rescaled) "rescaled" else "converged"
  list(nugget = ng, partial_sill = ps, range = rg, status = status, rss = opt$value)
}

#' Feasible Neutral Landscapes & Variogram-Matched Null Predictors
#'
#' Generates `terra`-native continuous neutral landscapes (`"grf"`, `"fbm"`,
#' `"gradient"`, `"mosaic"`) or empirical variogram-matched null predictor
#' surfaces (`"variogram_match"`; Cressie, 1985; Dietrich & Newsam, 1997;
#' adapted from the variogram-matched null-distribution precedent of Beale
#' et al., 2008, and motivated for SDM irrelevant-predictor testing by Fourcade
#' et al., 2018) in compiled C++17 and OpenMP for `terra` workflows.
#'
#' Implements adaptive positive-definite 2D FFT circulant embedding (`2x -> 4x
#' -> max_pad_factor`), exact multivariate joint-spectrum admissibility checks
#' across heterogeneous predictor ranges, explicit trend handling (`"fixed"`,
#' `"none"`, `"randomize"`), and Gaussian-copula Spearman rank-matching.
#'
#' @param template A `terra::SpatRaster` defining grid geometry, CRS, and exact
#'   `NA` mask. Categorical (factor) layers are rejected. For
#'   `type = "variogram_match"`, `template` supplies the empirical continuous
#'   predictor layer(s) to match. Geographic grids use local distances at
#'   the central latitude. For grids crossing the antimeridian or spanning
#'   more than 180 degrees of longitude, supply a suitable projected CRS.
#' @param type Neutral landscape family: `"grf"` (stationary Gaussian Random
#'   Field via adaptive circulant embedding), `"fbm"` (finite-grid periodic
#'   spectral fractional Brownian motion approximation), `"gradient"` (planar
#'   directional ramp + optional noise), `"mosaic"` (Voronoi spatial patches),
#'   or `"variogram_match"` (Cressie WLS empirical variogram + multivariate GRF).
#' @param n_layers Number of simulated layers per replicate (defaults to
#'   `terra::nlyr(template)` for `"variogram_match"` and `1L` otherwise).
#' @param n_rep Number of replicate raster stacks (default `1L`).
#' @param cov_model Covariance model for `"grf"` / `"variogram_match"`:
#'   `"exponential"` (default), `"matern"`, `"spherical"`, or `"gaussian"`.
#' @param range Spatial correlation range in template distance units (metres on
#'   lon/lat rasters, CRS units on projected rasters). Scalar or length-`n_layers`
#'   numeric vector (`NULL` defaults to 20% of the template diagonal for `"grf"`).
#' @param sill Partial sill variance (scalar or length `n_layers`; default `1.0`).
#' @param nugget White-noise nugget variance (scalar or length `n_layers`;
#'   default `0.0`).
#' @param kappa Matérn smoothness parameter \eqn{\nu > 0} (scalar or length
#'   `n_layers`; default `1.5`).
#' @param hurst Hurst exponent \eqn{H \in (0, 1)} for `type = "fbm"` (scalar or
#'   length `n_layers`; default `0.5`).
#' @param angle Optional gradient direction angle in radians for
#'   `type = "gradient"` (`NULL` draws uniform random angles in \eqn{[0, 2\pi)}).
#' @param n_patches Number of Voronoi seed patches for `type = "mosaic"`
#'   (default `25L`).
#' @param cor_matrix Optional `n_layers x n_layers` target correlation matrix
#'   (Pearson for `marginal = "gaussian"`, Spearman for `marginal = "rank_match"`).
#'   For `type = "variogram_match"`, defaults to the empirical residual
#'   correlation matrix of `template`.
#' @param trend Trend handling for `type = "variogram_match"`: `"fixed"`
#'   (default; removes OLS linear planar trend, randomizes stationary residual,
#'   restores fixed trend), `"none"` (centers only without detrending), or
#'   `"randomize"` (rotates the linear trend angle randomly per replicate).
#' @param marginal Marginal distribution law: `"gaussian"` (default) or
#'   `"rank_match"` (Gaussian-copula Spearman conversion
#'   \eqn{\rho = 2\sin(\pi r_s / 6)} + exact rank remapping onto empirical
#'   quantiles of `template`).
#' @param infeasible_action Policy when circulant embedding cannot attain PSD
#'   within `max_pad_factor` or when target correlations exceed the discrete
#'   spectral overlap \eqn{\kappa_{ab}} / fail global PSD: `"error"` (default,
#'   strict mathematical admissibility) or `"nearest_psd"` (opt-in Higham
#'   projection / approximate clipping reporting target vs achievable population
#'   correlations).
#' @param max_pad_factor Maximum adaptive circulant padding factor (default `8L`).
#' @param max_pad_cells Maximum padded grid cell budget (default `4194304L`,
#'   i.e., `2048 x 2048`).
#' @param return_diagnostics Logical; if `TRUE` or `n_rep > 1L`, returns an
#'   `"null_landscape"` object containing `$rasters`, `$variogram_fits`,
#'   `$spectral_admissibility`, `$target_cor`, `$achieved_population_cor`,
#'   `$provenance`, and `esmverse_meta_v1`. If `FALSE` and `n_rep == 1L`,
#'   returns the single `terra::SpatRaster` directly (with diagnostics in
#'   `attr(r, "esm_landscape_diagnostics")` and `esmverse_meta_v1`).
#' @param seed Deterministic integer seed (default `1L`).
#' @param n_threads Integer OpenMP threads across replicates (default `1L`).
#'
#' @return A `terra::SpatRaster` (when `n_rep == 1L` and
#'   `return_diagnostics = FALSE`) or an `"null_landscape"` object.
#' @references
#' Beale, C. M., Lennon, J. J. & Gimona, A. (2008). Opening the climate
#' envelope reveals no macroscale associations with climate in European birds.
#' *Proceedings of the National Academy of Sciences*, 105(39), 14908-14912.
#' <https://doi.org/10.1073/pnas.0803506105>. (Variogram-matched null species
#' distribution precedent.)
#'
#' Fourcade, Y., Besnard, A. G. & Secondi, J. (2018). Paintings predict the
#' distribution of species, or the challenge of selecting environmental
#' predictors and evaluation statistics. *Global Ecology and Biogeography*,
#' 27(2), 245-256. <https://doi.org/10.1111/geb.12684>. (Conceptual motivation
#' for irrelevant smooth predictors in SDM evaluation.)
#'
#' Wood, A. T. A. & Chan, G. (1994). Simulation of stationary Gaussian processes
#' in `[0, 1]^d`. *Journal of Computational and Graphical Statistics*, 3(4),
#' 409-432. <https://doi.org/10.1080/10618600.1994.10474655>.
#'
#' Dietrich, C. R. & Newsam, G. N. (1997). Fast and exact simulation of
#' stationary Gaussian processes through circulant embedding of the covariance
#' matrix. *SIAM Journal on Scientific Computing*, 18(4), 1088-1107.
#' <https://doi.org/10.1137/S1064827592240555>.
#'
#' Sciaini, M., Fritsch, M., Scherer, C. & Simpkins, C. E. (2018). NLMR and
#' landscapetools: An integrated environment for simulating and modifying
#' neutral landscape models in R. *Methods in Ecology and Evolution*, 9(11),
#' 2240-2248. <https://doi.org/10.1111/2041-210X.13076>. (R package `NLMR`.)
#'
#' Cressie, N. (1985). Fitting variogram models by weighted least squares.
#' *Journal of the International Association for Mathematical Geology*, 17(5),
#' 563-586. <https://doi.org/10.1007/BF01032109>.
#'
#' Higham, N. J. (2002). Computing the nearest correlation matrix - a problem
#' from finance. *IMA Journal of Numerical Analysis*, 22(3), 329-343.
#' <https://doi.org/10.1093/imanum/22.3.329>.
#' @examples
#' r <- terra::rast(nrows = 8, ncols = 8, xmin = 0, xmax = 8000,
#'                  ymin = 0, ymax = 8000, crs = "EPSG:3035")
#' terra::values(r) <- 1
#' sim <- null_landscape(r, type = "grf", range = 2500, n_rep = 1L, seed = 1L)
#' sim
#' @export
null_landscape <- function(template,
                              type = c("grf", "fbm", "gradient", "mosaic", "variogram_match"),
                              n_layers = NULL,
                              n_rep = 1L,
                              cov_model = c("exponential", "matern", "spherical", "gaussian"),
                              range = NULL,
                              sill = 1.0,
                              nugget = 0.0,
                              kappa = 1.5,
                              hurst = 0.5,
                              angle = NULL,
                              n_patches = 25L,
                              cor_matrix = NULL,
                              trend = c("fixed", "none", "randomize"),
                              marginal = c("gaussian", "rank_match"),
                              infeasible_action = c("error", "nearest_psd"),
                              max_pad_factor = 8L,
                              max_pad_cells = 4194304L,
                              return_diagnostics = FALSE,
                              seed = 1L,
                              n_threads = 1L) {
  if (!inherits(template, "SpatRaster")) {
    stop("`template` must be a `terra::SpatRaster`.", call. = FALSE)
  }
  if (any(terra::is.factor(template))) {
    stop("`null_landscape()` supports continuous numeric rasters only; remove or handle categorical factor layers separately.",
         call. = FALSE)
  }
  type              <- match.arg(type)
  cov_model         <- match.arg(cov_model)
  trend             <- match.arg(trend)
  marginal          <- match.arg(marginal)
  infeasible_action <- match.arg(infeasible_action)
  n_rep             <- .fnull_validate_int_scalar(n_rep, "n_rep", 1L)
  nt                <- .fnull_resolve_threads(n_threads)
  max_pad_factor    <- .fnull_validate_int_scalar(max_pad_factor, "max_pad_factor", 2L)
  n_patches         <- .fnull_validate_int_scalar(n_patches, "n_patches", 2L)
  if (!is.numeric(max_pad_cells) || length(max_pad_cells) != 1L || !is.finite(max_pad_cells) ||
      max_pad_cells < 4 || max_pad_cells > 2^50) {
    stop("`max_pad_cells` must be a single finite number in [4, 2^50].", call. = FALSE)
  }
  allow_clip        <- identical(infeasible_action, "nearest_psd")

  H <- as.integer(terra::nrow(template))
  W <- as.integer(terra::ncol(template))
  N_grid <- as.numeric(H) * as.numeric(W)
  if (H < 2L || W < 2L) stop("`template` must be at least 2x2.", call. = FALSE)
  if (!is.finite(N_grid) || N_grid > .Machine$integer.max) {
    stop("`template` grid cell count `nrow * ncol` exceeds supported in-memory matrix size.", call. = FALSE)
  }

  is_ll <- isTRUE(terra::is.lonlat(template))
  rs <- terra::res(template)
  ext_v <- as.vector(terra::ext(template))
  if (is_ll) {
    # The local planar approximation cannot join opposite map edges.
    west <- ext_v["xmin"]
    east <- ext_v["xmax"]
    next_dateline <- 180 + 360 * floor((west + 180) / 360)
    if (east > next_dateline || east - west > 180) {
      stop("For an antimeridian crossing or a span over 180 degrees, use a projected CRS for `template`.",
           call. = FALSE)
    }
    mid_lat <- 0.5 * (ext_v["ymin"] + ext_v["ymax"])
    dy <- rs[2L] * (pi / 180.0) * 6378137.0
    dx <- rs[1L] * (pi / 180.0) * 6378137.0 * max(0.05, cos(mid_lat * pi / 180.0))
    dist_unit <- "metres_geodesic_midlat"
  } else {
    dx <- as.numeric(rs[1L])
    dy <- as.numeric(rs[2L])
    dist_unit <- "crs_units"
  }

  L <- if (is.null(n_layers)) {
    if (type == "variogram_match") as.integer(terra::nlyr(template)) else 1L
  } else {
    .fnull_validate_int_scalar(n_layers, "n_layers", 1L)
  }
  if (type == "variogram_match" && L != terra::nlyr(template)) {
    stop("For `type = 'variogram_match'`, `n_layers` must equal `terra::nlyr(template)` (or leave `NULL`).",
         call. = FALSE)
  }
  if (marginal == "rank_match" && type != "variogram_match" && terra::nlyr(template) < L) {
    stop("`marginal = 'rank_match'` requires `template` to have at least `n_layers` reference layers for empirical quantiles.",
         call. = FALSE)
  }

  # Preserve exact template NA mask
  r_tmpl <- template[[1L]]
  tmpl_vals <- terra::values(template, mat = TRUE)
  storage.mode(tmpl_vals) <- "double"
  if (type == "variogram_match" || marginal == "rank_match") {
    use_cols <- seq_len(L)
    valid_mask <- stats::complete.cases(tmpl_vals[, use_cols, drop = FALSE])
    for (j in use_cols) valid_mask <- valid_mask & is.finite(tmpl_vals[, j])
  } else {
    valid_mask <- is.finite(tmpl_vals[, 1L])
  }
  valid_cells <- which(valid_mask)
  if (length(valid_cells) < 4L) stop("`template` has fewer than 4 valid non-NA cells.", call. = FALSE)

  xy_valid <- terra::xyFromCell(r_tmpl, valid_cells)
  vx <- as.numeric(xy_valid[, 1L])
  vy <- as.numeric(xy_valid[, 2L])
  if (is_ll) {
    x_span <- (max(vx) - min(vx)) * (pi / 180.0) * 6378137.0 * max(0.05, cos(mean(vy) * pi / 180.0))
    y_span <- (max(vy) - min(vy)) * (pi / 180.0) * 6378137.0
    valid_diag <- sqrt(x_span^2 + y_span^2)
  } else {
    valid_diag <- sqrt((max(vx) - min(vx))^2 + (max(vy) - min(vy))^2)
  }
  if (!is.finite(valid_diag) || valid_diag <= 0) valid_diag <- sqrt((W * dx)^2 + (H * dy)^2)

  lyr_names <- if (type == "variogram_match" || (terra::nlyr(template) == L)) {
    names(template)[seq_len(L)]
  } else {
    paste0(type, "_", seq_len(L))
  }

  # Helper to broadcast scalar or validate length-L vectors
  rep_L <- function(val, nm) {
    val <- as.numeric(val)
    if (length(val) == 1L) rep(val, L)
    else if (length(val) == L) val
    else stop(sprintf("`%s` must have length 1 or `n_layers` (%d).", nm, L), call. = FALSE)
  }

  # Helper for multivariate spectral feasibility & Cholesky factor
  solve_joint_spectrum <- function(target_cor_in, kappa_mat) {
    if (is.null(target_cor_in)) {
      R_tgt <- diag(L)
    } else {
      R_tgt <- as.matrix(target_cor_in)
      if (!is.numeric(R_tgt) || nrow(R_tgt) != L || ncol(R_tgt) != L) {
        stop("`cor_matrix` must be a numeric `n_layers x n_layers` matrix.", call. = FALSE)
      }
      R_tgt <- 0.5 * (R_tgt + t(R_tgt))
      diag(R_tgt) <- 1.0
    }
    if (L == 1L) {
      return(list(L_chol = matrix(1.0, 1L, 1L), target_cor = R_tgt,
                  achieved_cor = R_tgt, latent_cor = R_tgt,
                  feasible = TRUE, projected = FALSE, min_latent_eig = 1.0))
    }

    # Under rank_match, convert Spearman target r_s to Gaussian-copula latent rho
    rho_tgt <- if (marginal == "rank_match") {
      matrix(2.0 * sin(pi * pmax(-0.9999, pmin(0.9999, R_tgt)) / 6.0), nrow = L, ncol = L)
    } else {
      R_tgt
    }
    diag(rho_tgt) <- 1.0

    # Required latent coherence matrix r_ab = rho_ab / kappa_ab
    R_lat <- matrix(rho_tgt / pmax(kappa_mat, 1e-12), nrow = L, ncol = L)
    diag(R_lat) <- 1.0

    bad_pairs <- list()
    for (a in seq_len(L - 1L)) {
      for (b in (a + 1L):L) {
        if (abs(rho_tgt[a, b]) > kappa_mat[a, b] + 1e-10) {
          bad_pairs[[length(bad_pairs) + 1L]] <- sprintf(
            "(%s, %s): target=%.3f > spectral overlap kappa=%.3f (max attainable=%.3f)",
            lyr_names[a], lyr_names[b], rho_tgt[a, b], kappa_mat[a, b], kappa_mat[a, b]
          )
        }
      }
    }
    eg <- eigen(0.5 * (R_lat + t(R_lat)), symmetric = TRUE, only.values = TRUE)$values
    min_ev <- min(eg)
    is_feas <- (length(bad_pairs) == 0L) && (min_ev >= -1e-10)

    if (!is_feas && identical(infeasible_action, "error")) {
      pair_msg <- if (length(bad_pairs) > 0L) paste(unlist(bad_pairs), collapse = "; ") else "pairwise bounds met, global PSD violated"
      stop(sprintf(
        "Requested multivariate correlation is infeasible under constant cross-coherence for the chosen per-layer covariance spectra (min latent eigenvalue = %.4f; %s). Adjust ranges/cor_matrix or set `infeasible_action = 'nearest_psd'` for Higham projection.",
        min_ev, pair_msg
      ), call. = FALSE)
    }

    projected <- FALSE
    if (!is_feas) {
      # Clamp off-diagonals to (-1, 1) and project to nearest correlation matrix (Higham 2002)
      R_lat_c <- matrix(pmax(-0.9999, pmin(0.9999, R_lat)), nrow = L, ncol = L)
      diag(R_lat_c) <- 1.0
      R_lat <- .fnull_higham_nearest_cor(R_lat_c)
      projected <- TRUE
    }

    rho_ach <- R_lat * kappa_mat
    diag(rho_ach) <- 1.0
    cor_ach <- if (marginal == "rank_match") {
      matrix((6.0 / pi) * asin(pmax(-1.0, pmin(1.0, rho_ach / 2.0))), nrow = L, ncol = L)
    } else {
      rho_ach
    }
    diag(cor_ach) <- 1.0

    list(
      L_chol         = .fnull_psd_factor(R_lat),
      target_cor     = R_tgt,
      achieved_cor   = cor_ach,
      latent_cor     = R_lat,
      feasible       = is_feas,
      projected      = projected,
      min_latent_eig = min_ev
    )
  }

  variogram_fits <- NULL
  spec_adm <- list()
  target_cor_out <- if (is.null(cor_matrix)) diag(L) else as.matrix(cor_matrix)
  achieved_cor_out <- target_cor_out
  raw_mats <- NULL
  trend_info <- NULL
  emp_sorted <- NULL
  if (marginal == "rank_match") {
    emp_sorted <- lapply(seq_len(L), function(j) sort(tmpl_vals[valid_cells, j]))
  }

  cov_code <- switch(cov_model, exponential = 0L, matern = 1L, spherical = 2L, gaussian = 3L)

  if (type == "variogram_match") {
    max_lag <- 0.5 * valid_diag
    X_emp <- tmpl_vals[valid_cells, seq_len(L), drop = FALSE]
    col_means <- colMeans(X_emp)
    # Center spatial coordinates for stable OLS linear trend
    xs <- (vx - mean(vx)) / max(1e-12, stats::sd(vx))
    ys <- (vy - mean(vy)) / max(1e-12, stats::sd(vy))
    X_res <- X_emp
    trend_coefs <- matrix(0.0, nrow = 3L, ncol = L, dimnames = list(c("intercept", "bx", "by"), lyr_names))
    trend_hat <- matrix(0.0, nrow = length(valid_cells), ncol = L)
    for (j in seq_len(L)) {
      if (trend %in% c("fixed", "randomize")) {
        fit_lm <- stats::lm.fit(cbind(1.0, xs, ys), X_emp[, j])
        cf <- fit_lm$coefficients
        cf[!is.finite(cf)] <- 0.0
        trend_coefs[, j] <- cf
        trend_hat[, j] <- cf[1L] + cf[2L] * xs + cf[3L] * ys
        X_res[, j] <- X_emp[, j] - trend_hat[, j]
      } else {
        trend_coefs[1L, j] <- col_means[j]
        trend_hat[, j] <- col_means[j]
        X_res[, j] <- X_emp[, j] - col_means[j]
      }
    }
    trend_info <- list(mode = trend, coefs = trend_coefs, xs = xs, ys = ys, hat = trend_hat)

    # Fit Cressie WLS empirical variogram per layer on stationary residuals
    kap_vec <- rep_L(kappa, "kappa")
    if (any(!is.finite(kap_vec) | kap_vec <= 0)) {
      stop("`kappa` must contain strictly positive finite values.", call. = FALSE)
    }
    vf_list <- vector("list", L)
    rg_v <- numeric(L); sl_v <- numeric(L); ng_v <- numeric(L)
    for (j in seq_len(L)) {
      vz <- stats::var(X_res[, j])
      evg <- nlmr_empirical_variogram_cpp(vx, vy, X_res[, j], max_lag = max_lag,
                                          n_lags = 15L, max_sample = 1200L, is_lonlat = is_ll)
      vf <- .fnull_fit_variogram_cressie(evg$lag, evg$gamma, evg$n_pairs, cov_model = cov_model,
                                        max_lag = max_lag, kappa = kap_vec[j], var_z = vz)
      vf$layer <- lyr_names[j]
      vf$empirical <- evg
      if (identical(vf$status, "no_sill")) {
        warning(sprintf("Layer '%s' empirical variogram shows no sill within 0.5*diag (status = 'no_sill'); consider `trend = 'fixed'` or `null_msr()`.",
                        lyr_names[j]), call. = FALSE)
      }
      vf_list[[j]] <- vf
      rg_v[j] <- vf$range; sl_v[j] <- vf$partial_sill; ng_v[j] <- vf$nugget
    }
    names(vf_list) <- lyr_names
    variogram_fits <- vf_list

    prep <- nlmr_prepare_circulant_cpp(
      H = H, W = W, dx = dx, dy = dy,
      cov_codes = rep(cov_code, L), ranges = rg_v, sills = sl_v, nuggets = ng_v,
      kappas = kap_vec, max_pad_factor = as.integer(max_pad_factor),
      max_pad_cells_d = as.numeric(max_pad_cells), allow_clip = allow_clip
    )
    if (!isTRUE(prep$feasible)) {
      stop(sprintf(
        "Adaptive circulant embedding failed to achieve PSD within `max_pad_factor = %d` (min_eig = %.3e, neg_mass_frac = %.4f). Increase `max_pad_factor`, choose a shorter range/exponential kernel, or set `infeasible_action = 'nearest_psd'`.",
        prep$pad_factor, min(prep$lam_min), max(prep$neg_mass_frac)
      ), call. = FALSE)
    }

    emp_cor <- if (!is.null(cor_matrix)) cor_matrix else if (L >= 2L) {
      stats::cor(X_res, method = if (marginal == "rank_match") "spearman" else "pearson")
    } else matrix(1.0, 1L, 1L)

    js <- solve_joint_spectrum(emp_cor, prep$kappa_mat)
    target_cor_out <- js$target_cor
    achieved_cor_out <- js$achieved_cor
    spec_adm <- list(
      exact_psd      = prep$exact_psd,
      pad_factor     = prep$pad_factor,
      P_h            = prep$P_h,
      P_w            = prep$P_w,
      kappa_mat      = prep$kappa_mat,
      lam_min        = prep$lam_min,
      neg_mass_frac  = prep$neg_mass_frac,
      max_lag_err    = prep$max_lag_err,
      cor_feasible   = js$feasible,
      cor_projected  = js$projected,
      min_latent_eig = js$min_latent_eig
    )

    raw_mats <- nlmr_simulate_spectral_cpp(
      H = H, W = W, P_h = prep$P_h, P_w = prep$P_w,
      sqrt_spectra = prep$sqrt_spectra, L_chol = js$L_chol,
      n_rep = n_rep, seed = as.integer(seed), n_threads = nt
    )

  } else if (type == "grf") {
    rg_v  <- rep_L(if (is.null(range)) 0.20 * valid_diag else range, "range")
    sl_v  <- rep_L(sill, "sill")
    ng_v  <- rep_L(nugget, "nugget")
    kap_v <- rep_L(kappa, "kappa")
    if (any(!is.finite(rg_v) | rg_v <= 0) || any(!is.finite(sl_v) | sl_v < 0) ||
        any(!is.finite(ng_v) | ng_v < 0) || any(!is.finite(kap_v) | kap_v <= 0)) {
      stop("`range`, `kappa` must be finite > 0 and `sill`, `nugget` must be finite >= 0.", call. = FALSE)
    }

    prep <- nlmr_prepare_circulant_cpp(
      H = H, W = W, dx = dx, dy = dy,
      cov_codes = rep(cov_code, L), ranges = rg_v, sills = sl_v, nuggets = ng_v,
      kappas = kap_v, max_pad_factor = as.integer(max_pad_factor),
      max_pad_cells_d = as.numeric(max_pad_cells), allow_clip = allow_clip
    )
    if (!isTRUE(prep$feasible)) {
      stop(sprintf(
        "Adaptive circulant embedding failed to achieve PSD within `max_pad_factor = %d` (min_eig = %.3e, neg_mass_frac = %.4f). Increase `max_pad_factor`, shorten `range`, or set `infeasible_action = 'nearest_psd'`.",
        prep$pad_factor, min(prep$lam_min), max(prep$neg_mass_frac)
      ), call. = FALSE)
    }
    js <- solve_joint_spectrum(cor_matrix, prep$kappa_mat)
    target_cor_out <- js$target_cor
    achieved_cor_out <- js$achieved_cor
    spec_adm <- list(
      exact_psd      = prep$exact_psd,
      pad_factor     = prep$pad_factor,
      P_h            = prep$P_h,
      P_w            = prep$P_w,
      kappa_mat      = prep$kappa_mat,
      lam_min        = prep$lam_min,
      neg_mass_frac  = prep$neg_mass_frac,
      max_lag_err    = prep$max_lag_err,
      cor_feasible   = js$feasible,
      cor_projected  = js$projected,
      min_latent_eig = js$min_latent_eig
    )
    raw_mats <- nlmr_simulate_spectral_cpp(
      H = H, W = W, P_h = prep$P_h, P_w = prep$P_w,
      sqrt_spectra = prep$sqrt_spectra, L_chol = js$L_chol,
      n_rep = n_rep, seed = as.integer(seed), n_threads = nt
    )

  } else if (type == "fbm") {
    # Finite-grid periodic spectral power-law fBm approximation (zero DC, unit variance)
    h_vec <- rep_L(hurst, "hurst")
    if (any(!is.finite(h_vec) | h_vec <= 0 | h_vec >= 1)) stop("`hurst` must lie strictly in (0, 1) and be finite.", call. = FALSE)
    P_h_d <- 2^ceiling(log2(max(2, 2 * as.numeric(H))))
    P_w_d <- 2^ceiling(log2(max(2, 2 * as.numeric(W))))
    Npad <- P_h_d * P_w_d
    if (!is.finite(P_h_d) || !is.finite(P_w_d) ||
        P_h_d > .Machine$integer.max || P_w_d > .Machine$integer.max ||
        !is.finite(Npad) || Npad > as.numeric(max_pad_cells)) {
      stop(sprintf(
        "fBm spectral padding (%.0f x %.0f = %.0f cells) exceeds `max_pad_cells` (%.0f) or 32-bit FFT axis limit.",
        P_h_d, P_w_d, Npad, as.numeric(max_pad_cells)
      ), call. = FALSE)
    }
    P_h <- as.integer(P_h_d)
    P_w <- as.integer(P_w_d)
    fr <- c(0:(P_h %/% 2L), if (P_h > 2L) -( (P_h - 1L) %/% 2L ):(-1L) else integer(0)) / (P_h * dy)
    fc <- c(0:(P_w %/% 2L), if (P_w > 2L) -( (P_w - 1L) %/% 2L ):(-1L) else integer(0)) / (P_w * dx)
    f2 <- outer(fr^2, fc^2, "+")
    f2_vec <- as.vector(t(f2)) # row-major matching C++ r*P_w + c!
    sq_list <- vector("list", L)
    f_sums <- numeric(L)
    for (a in seq_len(L)) {
      beta <- h_vec[a] + 1.0
      fa <- ifelse(f2_vec > 0, f2_vec^(-beta), 0.0)
      fa <- fa * (Npad / sum(fa)) # unit variance on torus
      f_sums[a] <- sum(fa)
      sq_list[[a]] <- sqrt(fa)
    }
    kappa_mat <- matrix(1.0, L, L)
    if (L >= 2L) {
      for (a in seq_len(L - 1L)) {
        for (b in (a + 1L):L) {
          k_ab <- sum(sq_list[[a]] * sq_list[[b]]) / sqrt(f_sums[a] * f_sums[b])
          kappa_mat[a, b] <- kappa_mat[b, a] <- min(1.0, max(0.0, k_ab))
        }
      }
    }
    js <- solve_joint_spectrum(cor_matrix, kappa_mat)
    target_cor_out <- js$target_cor
    achieved_cor_out <- js$achieved_cor
    spec_adm <- list(
      exact_psd = TRUE, approximation = "finite_grid_periodic_spectral_fbm",
      P_h = P_h, P_w = P_w, kappa_mat = kappa_mat,
      cor_feasible = js$feasible, cor_projected = js$projected, min_latent_eig = js$min_latent_eig
    )
    raw_mats <- nlmr_simulate_spectral_cpp(
      H = H, W = W, P_h = P_h, P_w = P_w,
      sqrt_spectra = sq_list, L_chol = js$L_chol,
      n_rep = n_rep, seed = as.integer(seed), n_threads = nt
    )

  } else if (type == "gradient") {
    ng_v <- rep_L(nugget, "nugget")
    xy_all <- terra::xyFromCell(r_tmpl, seq_len(N_grid))
    xs_all <- (xy_all[, 1L] - mean(vx)) / max(1e-12, stats::sd(vx))
    ys_all <- (xy_all[, 2L] - mean(vy)) / max(1e-12, stats::sd(vy))
    raw_mats <- lapply(seq_len(n_rep), function(r) {
      .fnull_with_seed(as.integer(seed) + r * 3571L, {
        M <- matrix(0.0, nrow = N_grid, ncol = L)
        for (a in seq_len(L)) {
          th <- if (is.null(angle)) stats::runif(1L, 0, 2 * pi) else rep_L(angle, "angle")[a]
          g <- cos(th) * xs_all + sin(th) * ys_all
          if (ng_v[a] > 0) g <- g + stats::rnorm(N_grid, 0, sqrt(ng_v[a]))
          M[, a] <- g
        }
        M
      })
    })
    spec_adm <- list(type = "gradient")

  } else {
    # mosaic: fast C++17 OpenMP Voronoi tessellation
    raw_mats <- nlmr_voronoi_mosaic_cpp(
      H = H, W = W, dx = dx, dy = dy,
      n_patches = as.integer(n_patches), n_layers = L,
      n_rep = n_rep, seed = as.integer(seed), n_threads = nt
    )
    spec_adm <- list(type = "mosaic", n_patches = as.integer(n_patches))
  }

  # Reassemble exact masked SpatRaster replicates (applying trend restoration & rank_match cleanly)
  rasters_out <- vector("list", n_rep)
  for (r in seq_len(n_rep)) {
    Mr <- raw_mats[[r]]
    lyrs <- vector("list", L)
    for (j in seq_len(L)) {
      vals_v <- Mr[valid_cells, j]
      if (!is.null(trend_info)) {
        if (trend_info$mode == "fixed" || trend_info$mode == "none") {
          vals_v <- vals_v + trend_info$hat[, j]
        } else if (trend_info$mode == "randomize") {
          cf <- trend_info$coefs[, j]
          mag <- sqrt(cf[2L]^2 + cf[3L]^2)
          th <- .fnull_with_seed(as.integer(seed) + r * 7919L + j * 131L, stats::runif(1L, 0, 2 * pi))
          vals_v <- vals_v + cf[1L] + mag * (cos(th) * trend_info$xs + sin(th) * trend_info$ys)
        }
      }
      if (marginal == "rank_match") {
        ord_v <- order(vals_v)
        vals_v[ord_v] <- emp_sorted[[j]]
      }
      full_v <- rep(NA_real_, N_grid)
      full_v[valid_cells] <- vals_v
      rl <- terra::rast(r_tmpl)
      terra::values(rl) <- full_v
      names(rl) <- lyr_names[j]
      lyrs[[j]] <- rl
    }
    rasters_out[[r]] <- terra::rast(lyrs)
  }

  diag_payload <- list(
    type                    = type,
    cov_model               = if (type %in% c("grf", "variogram_match")) cov_model else NA_character_,
    trend                   = if (type == "variogram_match") trend else NA_character_,
    marginal                = marginal,
    distance_unit           = dist_unit,
    n_valid                 = length(valid_cells),
    variogram_fits          = variogram_fits,
    spectral_admissibility  = spec_adm,
    target_cor              = target_cor_out,
    achieved_population_cor = achieved_cor_out,
    seed                    = as.integer(seed)
  )

  if (!isTRUE(return_diagnostics) && n_rep == 1L) {
    out_r <- rasters_out[[1L]]
    attr(out_r, "esm_landscape_diagnostics") <- diag_payload
    return(.fnull_attach_esm_meta(
      out_r,
      function_name = "null_landscape",
      engine_used   = paste0("nlmr_", type),
      n_threads     = nt,
      seed          = as.integer(seed),
      null_method   = if (type == "variogram_match") "nlm_variogram" else type,
      parity_ref    = if (type == "variogram_match") "Cressie (1985) WLS + circulant GRF (adapted from Beale et al., 2008)" else "ESM-verse circulant NLM",
      extra         = list(null_family = "predictor", type = type, marginal = marginal)
    ))
  }

  out <- structure(
    list(
      rasters                 = rasters_out,
      variogram_fits          = variogram_fits,
      spectral_admissibility  = spec_adm,
      target_cor              = target_cor_out,
      achieved_population_cor = achieved_cor_out,
      provenance              = diag_payload
    ),
    class = "null_landscape"
  )
  .fnull_attach_esm_meta(
    out,
    function_name = "null_landscape",
    engine_used   = paste0("nlmr_", type),
    n_threads     = nt,
    seed          = as.integer(seed),
    null_method   = if (type == "variogram_match") "nlm_variogram" else type,
    parity_ref    = if (type == "variogram_match") "Cressie (1985) WLS + circulant GRF (adapted from Beale et al., 2008)" else "ESM-verse circulant NLM",
    extra         = list(null_family = "predictor", type = type, marginal = marginal)
  )
}

#' @export
print.null_landscape <- function(x, ...) {
  p <- x$provenance
  cat(sprintf("<null_landscape> type='%s' | %d rep(s) x %d layer(s) | %d valid cells | marginal='%s'\n",
              p$type, length(x$rasters), terra::nlyr(x$rasters[[1L]]), p$n_valid, p$marginal))
  if (!is.null(x$spectral_admissibility$pad_factor)) {
    cat(sprintf("  Circulant embedding: pad=%dx (%dx%d) | exact_psd=%s | cor_projected=%s\n",
                x$spectral_admissibility$pad_factor, x$spectral_admissibility$P_h,
                x$spectral_admissibility$P_w,
                isTRUE(x$spectral_admissibility$exact_psd),
                isTRUE(x$spectral_admissibility$cor_projected)))
  }
  invisible(x)
}
