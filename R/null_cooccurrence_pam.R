# Provenance: moved from fastbiodiv@63b61f4:R/cooccurrence_pam.R; .fnull_calibrate_bernoulli_col copied/moved from lines 3-48
# Internal helper: exact logistic-odds intercept solver for calibrated Bernoulli draws (/)
# Locks structural 0s and 1s, checks attainable endpoints [n_l1, n_l1 + n_free], solves sum_i plogis(qlogis(p_i) + alpha) = target_r!
.fnull_calibrate_bernoulli_col <- function(p_col, target_r, sp_name = NULL) {
  n <- length(p_col)
  p <- as.numeric(p_col)
  if (any(!is.finite(p)) || any(p < 0.0 | p > 1.0)) {
    stop("`p_col` must contain finite probabilities in [0, 1].", call. = FALSE)
  }
  target_r <- as.numeric(target_r)
  if (length(target_r) != 1L || !is.finite(target_r) || target_r < 0.0) {
    stop("`target_r` must be a single finite non-negative target incidence.", call. = FALSE)
  }
  locked_1 <- p >= 1.0 - 1e-12
  locked_0 <- p <= 1e-12
  free_idx <- which(!locked_1 & !locked_0)
  n_l1 <- sum(locked_1)
  max_att <- n_l1 + length(free_idx)
  sp_lbl <- if (!is.null(sp_name) && nzchar(sp_name)) sprintf(" for species '%s'", sp_name) else ""
  if (target_r < n_l1 - 1e-12 || target_r > max_att + 1e-12) {
    stop(sprintf(
      "Calibrated Bernoulli target incidence %.0f%s lies outside attainable range [%d, %d] (%d locked presence(s), %d free site(s)).",
      target_r, sp_lbl, as.integer(n_l1), as.integer(max_att), as.integer(n_l1), length(free_idx)
    ), call. = FALSE)
  }
  if (target_r <= 0.0) return(rep(0.0, n))
  rem_r <- target_r - n_l1
  if (rem_r <= 1e-12) {
    out <- rep(0.0, n); out[locked_1] <- 1.0; return(out)
  }
  if (rem_r >= length(free_idx) - 1e-12) {
    out <- rep(0.0, n); out[locked_1] <- 1.0; out[free_idx] <- 1.0; return(out)
  }
  lp <- stats::qlogis(p[free_idx])
  fn <- function(alpha) sum(stats::plogis(lp + alpha)) - rem_r
  lo <- -40.0; hi <- 40.0
  while (fn(lo) > 0 && lo > -500) lo <- lo * 2.0
  while (fn(hi) < 0 && hi < 500) hi <- hi * 2.0
  # fail loudly if incidence calibration cannot bracket the target rather than silently falling back to alpha = 0!
  if (!(fn(lo) <= 0 && fn(hi) >= 0)) {
    stop(sprintf("Calibrated Bernoulli odds-intercept solver could not bracket target incidence %.0f%s.", target_r, sp_lbl),
         call. = FALSE)
  }
  a_star <- stats::uniroot(fn, c(lo, hi), tol = 1e-10)$root
  out <- rep(0.0, n)
  out[locked_1] <- 1.0
  out[free_idx] <- stats::plogis(lp + a_star)
  out
}

#' C++17 OpenMP Species Co-Occurrence Null-Model Analysis (`null_cooccurrence`)
#'
#' Computes Stone & Roberts (1990) C-score, perfect checkerboard counts, and
#' togetherness (`T`) in compiled C++17 + OpenMP using hardware `popcount`
#' bitsets over a frozen species and eligible-site support. Supports standard
#' fixed-marginal (`"sim9"`/`"curveball"`), `"sim2"`, spatially constrained
#' (`site_groups`, `spatial_swap`), AND environmentally constrained
#' (`method = "env_constrained"`) null models distinguishing:
#' \itemize{
#'   \item `sampler = "ecospat_rank"` (default; exact `ecospat::Constrperm`
#'     `U * p` top-\eqn{r_s} ranking, matching Peres-Neto et al. 2001 /
#'     `ecospat.cons_Cscore`),
#'   \item `sampler = "pps_successive"` (exact Efraimidis--Spirakis
#'     \eqn{u^{1/p}} successive weighted sampling without replacement), and
#'   \item `sampler = "bernoulli"` (independent Bernoulli draws with optional
#'     `calibrate_incidence = TRUE` odds-intercept matching of observed column
#'     sums).
#' }
#'
#' @param x Sites \eqn{\times} Species binary matrix, `SpatRaster`,
#'   or `"esmverse_bitmat_v1"` record. See [null_randomize()] for the binary
#'   presence, missing-value and admissibility rules.
#' @param method Null model family: `"sim9"` (default; alias `"curveball"`),
#'   `"env_constrained"`, `"sim2"`, or `"spatial_swap"`.
#' @param prob_mat Required for `method = "env_constrained"`: Sites \eqn{\times}
#'   Species numeric matrix (or aligned `SpatRaster`) of environmental
#'   suitabilities/occurrence probabilities in \eqn{[0, 1]} (or non-negative
#'   weights).
#' @param weight_scheme For `method = "env_constrained"`: `"ct_ra1"` (default;
#'   uses supplied suitabilities directly) or `"ct_ra2"` (Peres-Neto et al.,
#'   2001; relativizes positive suitability weights per species to \eqn{[0, 1]}
#'   first, then sets observed presences to `1.0`).
#' @param sampler For `method = "env_constrained"`: `"ecospat_rank"` (default),
#'   `"pps_successive"`, or `"bernoulli"`.
#' @param calibrate_incidence Logical; for `sampler = "bernoulli"`, solves a
#'   per-species logistic-odds intercept so expected incidence equals observed
#'   \eqn{r_s} while keeping structural `0`s and `1`s locked (default `TRUE`).
#' @param include_empty_species Logical; if `FALSE` (default), freezes the
#'   analyzed roster to species with observed incidence \eqn{r_s > 0} (set
#'   `TRUE` for raw `ecospat` denominator parity including all-zero species).
#' @param pairwise Logical; if `TRUE`, computes per-pair C-score SES and
#'   BH-adjusted p-values across all unordered species pairs (default `FALSE`).
#' @param n_rep Number of null replicates (default `99L`).
#' @param site_groups,spatial_radius_cells,admissible_mask,burnin_trades,thin_trades,n_chains
#'   Forwarded to [null_randomize()] when `method != "env_constrained"`.
#'   For sim9, omitted trades scale with the number of presences as in that function.
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"null_cooccurrence"` with `$summary`
#'   (`C_score`, `perfect_checkerboards`, `togetherness`), `$null_dist`,
#'   optional `$pairwise`, `$metadata`, and `esmverse_meta_v1`.
#' @references
#' Stone, L. & Roberts, A. (1990). The checkerboard score and species
#' distributions. *Oecologia*, 85(1), 74-79.
#' <https://doi.org/10.1007/bf00317345>.
#'
#' Peres-Neto, P. R., Olden, J. D. & Jackson, D. A. (2001). Environmentally
#' constrained null models: site suitability as occupancy criterion. *Oikos*,
#' 93(1), 110-120. <https://doi.org/10.1034/j.1600-0706.2001.930112.x>.
#'
#' Di Cola, V., Broennimann, O., Petitpierre, B., Breiner, F. T., D'Amen, M.,
#' Randin, C., Engler, R., Pottier, J., Pio, D., Dubuis, A., Pellissier, L.,
#' Mateo, R. G., Hordijk, W., Salamin, N. & Guisan, A. (2017). ecospat: an R
#' package to support spatial analyses and modeling of species niches and
#' distributions. *Ecography*, 40(6), 774-787.
#' <https://doi.org/10.1111/ecog.02671>.
#' @examples
#' M <- matrix(c(1L, 0L, 1L, 0L, 1L,
#'               1L, 0L, 0L, 1L, 0L,
#'               0L, 1L, 1L, 0L, 1L,
#'               0L, 1L, 0L, 1L, 0L,
#'               1L, 1L, 0L, 0L, 1L), nrow = 5L, ncol = 5L, byrow = TRUE)
#' co <- null_cooccurrence(
#'   M, method = "sim9", n_rep = 19L,
#'   burnin_trades = 50L, thin_trades = 10L, seed = 1L
#' )
#' co$summary[, c("metric", "observed", "SES", "p_two_sided")]
#' @export
null_cooccurrence <- function(x,
                                method = c("sim9", "env_constrained", "sim2", "spatial_swap"),
                                prob_mat = NULL,
                                weight_scheme = c("ct_ra1", "ct_ra2"),
                                sampler = c("ecospat_rank", "pps_successive", "bernoulli"),
                                calibrate_incidence = TRUE,
                                include_empty_species = FALSE,
                                pairwise = FALSE,
                                n_rep = 99L,
                                site_groups = NULL,
                                spatial_radius_cells = 3L,
                                admissible_mask = NULL,
                                burnin_trades = 1000L,
                                thin_trades = 100L,
                                n_chains = 4L,
                                seed = 123L,
                                n_threads = 1L) {
  if (is.character(method) && length(method) == 1L && identical(tolower(method), "curveball")) {
    method <- "sim9"
  }
  method        <- match.arg(method)
  weight_scheme <- match.arg(weight_scheme)
  sampler       <- match.arg(sampler)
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

  parsed <- .fnull_as_site_species_matrix(x, binary = TRUE)
  M <- parsed$mat
  packed <- inherits(M, "esmverse_bitmat_v1")
  sp_all_raw <- colnames(M)
  has_sp_names <- !is.null(sp_all_raw)
  sp_all <- if (has_sp_names) sp_all_raw else paste0("sp", seq_len(ncol(M)))

  # build combined eligibility mask (explicit admissible_mask AND raster species-specific structural NAs)
  comb_mask_full <- .fnull_intersect_masks(
    parsed$admissible_from_na, .fnull_admissible_mask(admissible_mask, M)
  )

  # Freeze analyzed species roster cleanly
  keep_sp <- if (isTRUE(include_empty_species)) seq_len(ncol(M)) else which(.fnull_col_sums(M) > 0L)
  if (length(keep_sp) < 2L) stop("At least 2 species are required for co-occurrence analysis.", call. = FALSE)
  M_use <- .fnull_bitmat_subset(M, keep_sp)
  sp_use <- sp_all[keep_sp]
  comb_mask <- if (!is.null(comb_mask_full)) .fnull_bitmat_subset(comb_mask_full, keep_sp) else NULL
  N <- nrow(M_use); S <- ncol(M_use)

  if (method == "env_constrained") {
    if (is.null(prob_mat)) stop("`method = 'env_constrained'` requires `prob_mat`.", call. = FALSE)
    if (inherits(prob_mat, "SpatRaster")) {
      if (is.null(parsed$valid_cells)) stop("Raster `prob_mat` requires raster/cube `x`.", call. = FALSE)
      # verify exact CRS, extent, resolution, and grid alignment BEFORE extracting cells!
      if (inherits(x, "SpatRaster")) {
        # Even a sub-cell shift changes the footprint assigned to each probability.
        same_extent <- identical(as.vector(terra::ext(x)), as.vector(terra::ext(prob_mat)))
        if (!same_extent || !isTRUE(terra::compareGeom(x, prob_mat, stopOnError = FALSE))) {
          stop("`prob_mat` SpatRaster geometry (CRS, extent, resolution, or dimensions) does not match `x`.", call. = FALSE)
        }
      } else if (!is.null(parsed$grid_meta)) {
        gm <- parsed$grid_meta
        ext_p <- as.vector(terra::ext(prob_mat))
        ext_g <- as.numeric(gm$ext)
        same_dims <- (as.integer(terra::nrow(prob_mat)) == as.integer(gm$nrow)) &&
                     (as.integer(terra::ncol(prob_mat)) == as.integer(gm$ncol))
        same_ext  <- (length(ext_g) == 4L) && all(abs(ext_p - ext_g) <= 1e-6 * pmax(1.0, abs(ext_g)))
        same_crs  <- isTRUE(terra::same.crs(terra::crs(prob_mat), as.character(gm$crs)[1L]))
        if (!same_dims || !same_ext || !same_crs) {
          stop("`prob_mat` SpatRaster geometry (CRS, extent, or dimensions) does not match `x` grid metadata.", call. = FALSE)
        }
      }
      P_raw <- terra::values(prob_mat, mat = TRUE)[parsed$valid_cells, , drop = FALSE]
      colnames(P_raw) <- names(prob_mat)
    } else {
      P_raw <- as.matrix(prob_mat)
    }
    storage.mode(P_raw) <- "double"
    if (nrow(P_raw) != nrow(M) || ncol(P_raw) != ncol(M)) {
      stop("`prob_mat` dimensions must match Sites x Species dimensions of `x`.", call. = FALSE)
    }
    # match named site rows and named species columns rather than positional indexing!
    if (!inherits(prob_mat, "SpatRaster") && !is.null(parsed$sites) && !is.null(rownames(P_raw))) {
      rn_p <- rownames(P_raw)
      if (anyNA(rn_p) || any(!nzchar(rn_p)) || anyDuplicated(rn_p) > 0L || anyDuplicated(parsed$sites) > 0L) {
        stop("`prob_mat` and `x` site rownames must be unique and non-empty when both are named.", call. = FALSE)
      }
      if (!setequal(rn_p, parsed$sites)) {
        stop("`prob_mat` site rownames do not match `x` site rownames.", call. = FALSE)
      }
      P_raw <- P_raw[parsed$sites, , drop = FALSE]
    }
    cn_p <- colnames(P_raw)
    if (has_sp_names && !is.null(cn_p)) {
      if (anyNA(cn_p) || any(!nzchar(cn_p)) || anyDuplicated(cn_p) > 0L || anyDuplicated(sp_all) > 0L) {
        stop("`prob_mat` and `x` species names must be unique and non-empty when both are named.", call. = FALSE)
      }
      if (!setequal(cn_p, sp_all)) {
        stop("`prob_mat` species names do not match `x` species names.", call. = FALSE)
      }
      P_raw <- P_raw[, sp_all, drop = FALSE]
    } else if (has_sp_names && is.null(cn_p)) {
      warning("`x` has named species columns while `prob_mat` has no column names; aligning columns positionally. Supply matching `colnames(prob_mat)` to ensure unambiguous species alignment.",
              call. = FALSE)
    }
    P_use <- P_raw[, keep_sp, drop = FALSE]
    # enforce combined eligibility mask BEFORE finiteness check, CT-RA2, calibration, and sampling!
    if (packed || inherits(comb_mask, "esmverse_bitmat_v1")) {
      P_use <- fnull_bitmat_weights_cpp(M_use, P_use, comb_mask)
    } else if (!is.null(comb_mask)) {
      bad_obs <- which(M_use != 0L & comb_mask == 0L, arr.ind = TRUE)
      if (nrow(bad_obs) > 0L) {
        stop(sprintf("Observed presence at (%d, %d) lies outside combined eligible/admissible support.",
                     bad_obs[1L, 1L], bad_obs[1L, 2L]), call. = FALSE)
      }
      P_use[comb_mask == 0L] <- 0.0
    }
    if (any(!is.finite(P_use)) || any(P_use < 0)) {
      stop("`prob_mat` must contain finite non-negative weights/probabilities on eligible sites.", call. = FALSE)
    }
    if (weight_scheme == "ct_ra2") {
      # ct_ra2 sets observed presences to 1.0 (incompatible with Bernoulli where p=1 locks presences!)
      if (sampler == "bernoulli") {
        stop("`weight_scheme = 'ct_ra2'` sets observed presences to 1.0 and is incompatible with `sampler = 'bernoulli'` (which would lock all observed presences into every draw); use `sampler = 'ecospat_rank'` or `'pps_successive'`, or `weight_scheme = 'ct_ra1'`.",
             call. = FALSE)
      }
      # Relativize each species column to [0, 1] before setting observed presences to 1.0 (Peres-Neto et al., 2001)
      for (s in seq_len(S)) {
        mx <- max(P_use[, s], na.rm = TRUE)
        if (is.finite(mx) && mx > 0) P_use[, s] <- P_use[, s] / mx
      }
      if (packed) P_use <- fnull_bitmat_weights_cpp(M_use, P_use, comb_mask, TRUE)
      else P_use[M_use != 0L] <- 1.0
    }
    if (sampler == "bernoulli") {
      if (max(P_use) > 1.0 + 1e-9) stop("`sampler = 'bernoulli'` requires `prob_mat` probabilities in [0, 1].", call. = FALSE)
      if (isTRUE(calibrate_incidence)) {
        r_obs <- .fnull_col_sums(M_use)
        for (s in seq_len(S)) P_use[, s] <- .fnull_calibrate_bernoulli_col(P_use[, s], r_obs[s], sp_name = sp_use[s])
      }
    }
    samp_code <- switch(sampler, ecospat_rank = 0L, pps_successive = 1L, bernoulli = 2L)
    raw <- cooc_env_constrained_cpp(
      X_obs = M_use, P_mat = P_use, sampler_code = samp_code,
      n_rep = n_rep, compute_pairwise = isTRUE(pairwise),
      seed = as.integer(seed), n_threads = nt
    )
  } else {
    # preserve combined explicit + raster species-specific NA mask even when passing M_use!
    x_for_rand <- if (method == "spatial_swap" || !is.null(site_groups)) x else M_use
    rnd <- null_randomize(
      x_for_rand,
      method               = if (method == "spatial_swap") "sim9" else method,
      n_rep                = n_rep,
      site_groups          = site_groups,
      spatial_swap         = identical(method, "spatial_swap"),
      spatial_radius_cells = spatial_radius_cells,
      admissible_mask      = if (identical(x_for_rand, x)) admissible_mask else comb_mask,
      burnin_trades        = burnin_trades,
      thin_trades          = thin_trades,
      n_chains             = n_chains,
      seed                 = seed,
      n_threads            = nt,
      output               = if (packed) "bitpacked" else "matrices"
    )
    mats_use <- if (ncol(rnd$matrices[[1L]]) != S) {
      lapply(rnd$matrices, .fnull_bitmat_subset, columns = keep_sp)
    } else rnd$matrices
    raw <- cooc_from_matrices_cpp(
      X_obs = M_use, null_mats = mats_use,
      compute_pairwise = isTRUE(pairwise), n_threads = nt
    )
  }

  mk_stat_row <- function(nm, ov, nv) {
    fv <- nv[is.finite(nv)]
    n_val <- length(fv)
    mu <- if (n_val > 0L) mean(fv) else NA_real_
    sdv <- if (n_val > 1L) stats::sd(fv) else NA_real_
    tol <- 1e-12 * max(1.0, abs(ov))
    # require >= 2 draws for empirical constant_in_null; preserve NA SD when n_val == 1!
    is_const <- (n_val >= 2L) && is.finite(sdv) && (sdv <= tol) && (max(abs(fv - ov)) <= tol)
    if (is_const) {
      sdv <- 0.0; ses <- NA_real_; p_hi <- 1.0; p_lo <- 1.0; p2 <- 1.0; st <- "constant_in_null"
    } else {
      ses <- if (is.finite(ov) && is.finite(mu) && is.finite(sdv) && sdv > 0) (ov - mu) / sdv else NA_real_
      p_hi <- if (n_val > 0L) (sum(fv >= ov - tol) + 1.0) / (n_val + 1.0) else NA_real_
      p_lo <- if (n_val > 0L) (sum(fv <= ov + tol) + 1.0) / (n_val + 1.0) else NA_real_
      p2 <- if (is.finite(p_hi) && is.finite(p_lo)) min(1.0, 2.0 * min(p_hi, p_lo)) else NA_real_
      st <- "ok"
    }
    data.frame(
      metric = nm, observed = ov, null_mean = mu, null_sd = sdv, SES = ses,
      p_upper = p_hi, p_lower = p_lo, p_two_sided = p2,
      n_requested = n_rep, n_valid = n_val, status = st,
      stringsAsFactors = FALSE
    )
  }

  sum_df <- rbind(
    mk_stat_row("C_score", raw$obs_c_score, raw$null_c_score),
    mk_stat_row("perfect_checkerboards", raw$obs_perfect, raw$null_perfect),
    mk_stat_row("togetherness", raw$obs_tog, raw$null_tog)
  )
  rownames(sum_df) <- NULL

  pw_df <- NULL
  if (isTRUE(pairwise) && length(raw$pairwise) > 0L) {
    prs <- utils::combn(sp_use, 2L)
    pw <- raw$pairwise
    ses_p <- ifelse(is.finite(pw$null_sd) & pw$null_sd > 0, (pw$obs - pw$null_mean) / pw$null_sd, NA_real_)
    p2_p  <- pmin(1.0, 2.0 * pmin(pw$p_upper, pw$p_lower))
    pw_df <- data.frame(
      species1    = prs[1L, ],
      species2    = prs[2L, ],
      obs_C       = pw$obs,
      null_mean   = pw$null_mean,
      null_sd     = pw$null_sd,
      SES         = ses_p,
      p_upper     = pw$p_upper,
      p_lower     = pw$p_lower,
      p_two_sided = p2_p,
      p_adj_BH    = stats::p.adjust(p2_p, method = "BH"),
      stringsAsFactors = FALSE
    )
  }

  null_df <- data.frame(
    rep                   = seq_len(n_rep),
    C_score               = raw$null_c_score,
    perfect_checkerboards = raw$null_perfect,
    togetherness          = raw$null_tog,
    n_empty_species       = raw$null_empty_sp,
    stringsAsFactors = FALSE
  )

  out <- structure(
    list(
      summary   = sum_df,
      null_dist = null_df,
      pairwise  = pw_df,
      metadata  = list(
        method                = method,
        weight_scheme         = if (method == "env_constrained") weight_scheme else NA_character_,
        ct_ra2_order          = if (method == "env_constrained" && weight_scheme == "ct_ra2") "relativize_then_set_observed_1" else NA_character_,
        sampler               = if (method == "env_constrained") sampler else NA_character_,
        calibrate_incidence   = if (method == "env_constrained" && sampler == "bernoulli") isTRUE(calibrate_incidence) else NA,
        include_empty_species = isTRUE(include_empty_species),
        n_sites               = N,
        n_species             = S,
        n_pairs               = as.numeric(S) * (as.numeric(S) - 1.0) / 2.0,
        n_draws_with_empty_sp = sum(raw$null_empty_sp > 0L),
        n_rep                 = n_rep,
        seed                  = as.integer(seed)
      )
    ),
    class = "null_cooccurrence"
  )
  if (method == "sim9") out$metadata$n_ones <- rnd$metadata$n_ones
  .fnull_attach_comm_meta(
    out,
    burnin_trades = if (method == "sim9") rnd$metadata$burnin_trades else NA_integer_,
    thin_trades = if (method == "sim9") rnd$metadata$thin_trades else NA_integer_,
    n_chains = if (method == "sim9") n_chains else NA_integer_,
    function_name = "null_cooccurrence",
    null_model    = if (method == "env_constrained") paste0("env_constrained_", sampler) else method,
    n_rand        = n_rep,
    n_threads     = nt,
    seed          = as.integer(seed),
    parity_ref    = if (method == "env_constrained") "Peres-Neto et al. (2001) / ecospat" else "Gotelli (2000) / Stone & Roberts (1990)"
  )
}

#' @export
print.null_cooccurrence <- function(x, ...) {
  m <- x$metadata
  cat(sprintf("<null_cooccurrence> method='%s'%s | %d sites x %d sp (%d pairs) | n_rep=%d\n",
              m$method,
              if (identical(m$method, "env_constrained")) sprintf(" (%s / %s)", m$weight_scheme, m$sampler) else "",
              m$n_sites, m$n_species, m$n_pairs, m$n_rep))
  print(x$summary[, c("metric", "observed", "null_mean", "null_sd", "SES", "p_two_sided", "status")], row.names = FALSE)
  invisible(x)
}

#' C++17 OpenMP Presence--Absence Matrix (PAM) Dispersion & Diversity Field Nulls
#'
#' Computes site **dispersion fields** (both conditional mean \eqn{(Xr)_i / q_i}
#' and `bamm`-compatible summed range field \eqn{X(r/n)}), species **diversity
#' fields** (conditional mean \eqn{(X^\top q)_j / r_j} and summed richness field
#' \eqn{X^\top q}), finite-population variances (\eqn{\mathrm{Var}_{\text{sites}}(q)},
#' \eqn{\mathrm{Var}_{\text{species}}(r)}), Schluter's variance ratio \eqn{V},
#' and Whittaker's \eqn{\beta_W} against Gotelli `SIM1`--`SIM9` or
#' dispersal-constrained nulls (Arita et al., 2008, 2012; Osorio-Olvera &
#' Soberón, 2022).
#'
#' Explicitly detects statistics that are mathematically invariant under the
#' chosen null (e.g., `var_sites`, `var_species`, `schluter_V`, `whittaker_beta_W`
#' under fixed-marginal `sim9`), reporting `null_sd = 0`, `SES = NA`,
#' `p_value = 1`, and `status = "invariant_by_design"` in place of `NaN` or `Inf`.
#'
#' @param x Sites \eqn{\times} Species binary matrix, `SpatRaster`,
#'   or `"esmverse_bitmat_v1"` record. See [null_randomize()] for the binary
#'   presence, missing-value and admissibility rules.
#' @param method Null model: `"sim9"` (default; alias `"curveball"`),
#'   `"sim1"`..`"sim8"`, or `"dispersal_constrained"` (requires
#'   species-specific anchored `admissible_mask` or spatial raster with
#'   `dispersal_radius_cells`).
#' @param n_rep Number of null replicates (default `99L`).
#' @param admissible_mask Optional binary `nrow(x) x ncol(x)` matrix encoding
#'   species-specific accessible/dispersal bounds (anchored to observed ranges).
#' @param dispersal_radius_cells When `method = "dispersal_constrained"` and
#'   `admissible_mask = NULL`, automatically builds a species-specific anchored
#'   buffer mask of radius `dispersal_radius_cells` around each species'
#'   observed occupied cells on the grid (default `3L`).
#' @param include_empty_species Logical; if `FALSE` (default, matching
#'   [null_cooccurrence()]), freezes the analyzed species roster to species
#'   with observed incidence \eqn{r_j > 0} so \eqn{\gamma} and \eqn{\beta_W}
#'   are not inflated by absent columns (set `TRUE` to keep all columns).
#' @param site_groups,burnin_trades,thin_trades,n_chains For sim9, omitted
#'   trade counts scale with the number of presences. Forwarded to
#'   [null_randomize()].
#' @param seed Deterministic integer seed (default `123L`).
#' @param n_threads Integer OpenMP threads (default `1L`).
#'
#' @return An object of class `"null_pam"` with `$summary` (8 global PAM
#'   statistics with explicit `status` column), `$dispersion_field` (per-site
#'   conditional mean & summed fields + null SES/p), `$diversity_field`
#'   (per-species conditional mean & summed fields + null SES/p), `$null_global`,
#'   `$metadata`, and `esmverse_meta_v1`.
#' @references
#' Arita, H. T., Christen, J. A., Rodríguez, P. & Soberón, J. (2008). Species
#' diversity and distribution in presence-absence matrices: mathematical
#' relationships and biological implications. *The American Naturalist*,
#' 172(4), 519-532. <https://doi.org/10.1086/590954>.
#'
#' Arita, H. T., Christen, A., Rodríguez, P. & Soberón, J. (2012). The
#' presence-absence matrix reloaded: the use and interpretation of range-diversity
#' plots. *Global Ecology and Biogeography*, 21(2), 282-292.
#' <https://doi.org/10.1111/j.1466-8238.2011.00662.x>.
#'
#' Osorio-Olvera, L. & Soberón, J. (2022). *bamm: Species Distribution Models
#' as a Function of Biotic, Abiotic and Movement Factors (BAM)*. R package
#' version 0.4.3. <https://doi.org/10.32614/CRAN.package.bamm>.
#' @examples
#' M <- matrix(c(1L, 1L, 0L, 0L, 1L,
#'               1L, 1L, 1L, 0L, 0L,
#'               0L, 1L, 1L, 1L, 0L,
#'               0L, 0L, 1L, 1L, 1L,
#'               1L, 0L, 0L, 1L, 1L), nrow = 5L, ncol = 5L, byrow = TRUE)
#' pm <- null_pam(M, method = "sim2", n_rep = 19L, seed = 1L)
#' pm$summary
#' @export
null_pam <- function(x,
                            method = c("sim9", "sim2", "sim3", "sim1", "sim4",
                                       "sim5", "sim6", "sim7", "sim8",
                                       "dispersal_constrained"),
                            n_rep = 99L,
                            admissible_mask = NULL,
                            dispersal_radius_cells = 3L,
                            include_empty_species = FALSE,
                            site_groups = NULL,
                            burnin_trades = 1000L,
                            thin_trades = 100L,
                            n_chains = 4L,
                            seed = 123L,
                            n_threads = 1L) {
  if (is.character(method) && length(method) == 1L && identical(tolower(method), "curveball")) {
    method <- "sim9"
  }
  method        <- match.arg(method)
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
  if (method == "dispersal_constrained" && is.null(admissible_mask)) {
    dispersal_radius_cells <- .fnull_validate_int_scalar(dispersal_radius_cells, "dispersal_radius_cells", 1L)
  }

  parsed <- .fnull_as_site_species_matrix(x, binary = TRUE)
  M_full <- parsed$mat
  packed <- inherits(M_full, "esmverse_bitmat_v1")
  # freeze species roster to r_j > 0 by default (matching null_cooccurrence)
  keep_sp <- if (isTRUE(include_empty_species)) seq_len(ncol(M_full)) else which(.fnull_col_sums(M_full) > 0L)
  if (length(keep_sp) < 1L) stop("PAM analysis requires at least 1 occupied species.", call. = FALSE)
  M <- .fnull_bitmat_subset(M_full, keep_sp)
  N <- nrow(M); S <- ncol(M)

  rand_method <- method
  mask_use <- .fnull_admissible_mask(admissible_mask, M_full)
  if (!is.null(mask_use)) mask_use <- .fnull_bitmat_subset(mask_use, keep_sp)
  if (!is.null(parsed$admissible_from_na)) {
    na_sub <- parsed$admissible_from_na[, keep_sp, drop = FALSE]
    mask_use <- .fnull_intersect_masks(mask_use, na_sub)
  }
  if (method == "dispersal_constrained") {
    rand_method <- "sim2"
    if (is.null(admissible_mask)) {
      if (is.null(parsed$grid_meta) || is.null(parsed$grid_meta$valid_cells)) {
        stop("`method = 'dispersal_constrained'` requires either an explicit `admissible_mask` or spatial `grid_meta` (`SpatRaster`/`esm_cube`).",
             call. = FALSE)
      }
      vc <- as.integer(parsed$grid_meta$valid_cells)
      nc_g <- as.integer(parsed$grid_meta$ncol)
      r0 <- (vc - 1L) %/% nc_g
      c0 <- (vc - 1L) %% nc_g
      rad <- max(1L, as.integer(dispersal_radius_cells))
      if (packed) {
        bits <- fnull_bitmat_dispersal_mask_cpp(M, r0, c0, rad)
        buf_mask <- .fnull_new_bitmat(bits, N, S, rownames(M), colnames(M), parsed$grid_meta)
      } else {
        buf_mask <- matrix(0L, nrow = N, ncol = S)
        for (s in seq_len(S)) {
          occ_s <- which(M[, s] != 0L)
          if (!length(occ_s)) next
          adm_s <- logical(N)
          for (oi in occ_s) {
            adm_s <- adm_s | (abs(r0 - r0[oi]) <= rad & abs(c0 - c0[oi]) <= rad)
          }
          buf_mask[adm_s, s] <- 1L
        }
      }
      mask_use <- .fnull_intersect_masks(mask_use, buf_mask)
    }
  }

  rnd <- null_randomize(
    if (!is.null(site_groups)) x else M,
    method          = rand_method,
    n_rep           = n_rep,
    site_groups     = site_groups,
    admissible_mask = if (!is.null(site_groups)) admissible_mask else mask_use,
    burnin_trades   = burnin_trades,
    thin_trades     = thin_trades,
    n_chains        = n_chains,
    seed            = seed,
    n_threads       = nt,
    output          = if (packed) "bitpacked" else "matrices"
  )
  mats_use <- if (ncol(rnd$matrices[[1L]]) != S) {
    lapply(rnd$matrices, .fnull_bitmat_subset, columns = keep_sp)
  } else rnd$matrices

  raw <- pam_metrics_from_matrices_cpp(X_obs = M, null_mats = mats_use, n_threads = nt)

  stat_names <- c("var_sites", "var_species", "schluter_V", "whittaker_beta_W",
                  "mean_dispersion_field", "var_dispersion_field",
                  "mean_summed_dispersion", "mean_diversity_field")
  colnames(raw$null_global) <- stat_names

  # explicit analytic invariance table by null method (never conflate frozen chains with analytic invariance!)
  analytic_inv <- switch(
    rand_method,
    sim9 = c("var_sites", "var_species", "schluter_V", "whittaker_beta_W", "mean_summed_dispersion"),
    sim2 = c("var_species", "whittaker_beta_W", "mean_summed_dispersion"),
    sim4 = c("var_species", "whittaker_beta_W", "mean_summed_dispersion"),
    sim3 = c("var_sites", "whittaker_beta_W"),
    sim5 = c("var_sites", "whittaker_beta_W"),
    c("whittaker_beta_W")
  )

  sum_rows <- lapply(seq_along(stat_names), function(k) {
    nm <- stat_names[k]
    ov <- raw$obs_global[k]
    nv <- raw$null_global[, k]
    fv <- nv[is.finite(nv)]
    n_val <- length(fv)
    mu <- if (n_val > 0L) mean(fv) else NA_real_
    sdv <- if (n_val > 1L) stats::sd(fv) else NA_real_
    tol <- 1e-12 * max(1.0, abs(if (is.finite(ov)) ov else 0.0))
    is_const <- is.finite(ov) && (n_val >= 2L) && is.finite(sdv) && (sdv <= tol) && (max(abs(fv - ov)) <= tol)
    if (nm %in% analytic_inv && is.finite(ov) && n_val > 0L) {
      sdv <- 0.0; ses <- NA_real_; p_v <- 1.0; st <- "invariant_by_design"
    } else if (is_const) {
      sdv <- 0.0; ses <- NA_real_; p_v <- 1.0; st <- "constant_in_null"
    } else if (!is.finite(ov) || n_val == 0L) {
      ses <- NA_real_; p_v <- NA_real_; st <- "undefined"
    } else {
      ses <- if (is.finite(sdv) && sdv > 0) (ov - mu) / sdv else NA_real_
      p_hi <- (sum(fv >= ov - tol) + 1.0) / (n_val + 1.0)
      p_lo <- (sum(fv <= ov + tol) + 1.0) / (n_val + 1.0)
      p_v <- min(1.0, 2.0 * min(p_hi, p_lo))
      st <- "ok"
    }
    data.frame(
      metric = nm, observed = ov, null_mean = mu, null_sd = sdv, SES = ses,
      p_value = p_v, n_requested = n_rep, n_valid = n_val, status = st,
      stringsAsFactors = FALSE
    )
  })
  sum_df <- do.call(rbind, sum_rows)
  rownames(sum_df) <- NULL

  disp_df <- data.frame(
    site            = if (!is.null(rownames(M))) rownames(M) else seq_len(N),
    richness        = .fnull_row_sums(M),
    dispersion_cond = raw$dispersion_cond$obs,
    dispersion_sum  = raw$dispersion_sum,
    null_mean       = raw$dispersion_cond$null_mean,
    null_sd         = raw$dispersion_cond$null_sd,
    SES             = raw$dispersion_cond$SES,
    p_value         = raw$dispersion_cond$p_value,
    n_valid         = raw$dispersion_cond$n_valid,
    status          = ifelse(raw$dispersion_cond$invariant == 1L, "constant_in_null",
                             ifelse(is.finite(raw$dispersion_cond$obs), "ok", "empty_site")),
    stringsAsFactors = FALSE
  )
  div_df <- data.frame(
    species        = if (!is.null(colnames(M))) colnames(M) else paste0("sp", seq_len(S)),
    incidence      = .fnull_col_sums(M),
    diversity_cond = raw$diversity_cond$obs,
    diversity_sum  = raw$diversity_sum,
    null_mean      = raw$diversity_cond$null_mean,
    null_sd        = raw$diversity_cond$null_sd,
    SES            = raw$diversity_cond$SES,
    p_value        = raw$diversity_cond$p_value,
    n_valid        = raw$diversity_cond$n_valid,
    status         = ifelse(raw$diversity_cond$invariant == 1L, "constant_in_null",
                            ifelse(is.finite(raw$diversity_cond$obs), "ok", "empty_species")),
    stringsAsFactors = FALSE
  )

  out <- structure(
    list(
      summary          = sum_df,
      dispersion_field = disp_df,
      diversity_field  = div_df,
      null_global      = as.data.frame(raw$null_global),
      metadata         = list(
        method    = method,
        n_sites   = N,
        n_species = S,
        n_rep     = n_rep,
        seed      = as.integer(seed)
      )
    ),
    class = "null_pam"
  )
  if (method == "sim9") out$metadata$n_ones <- rnd$metadata$n_ones
  .fnull_attach_comm_meta(
    out,
    burnin_trades = if (method == "sim9") rnd$metadata$burnin_trades else NA_integer_,
    thin_trades = if (method == "sim9") rnd$metadata$thin_trades else NA_integer_,
    n_chains = if (method == "sim9") n_chains else NA_integer_,
    function_name = "null_pam",
    null_model    = method,
    n_rand        = n_rep,
    n_threads     = nt,
    seed          = as.integer(seed),
    parity_ref    = "Arita et al. (2008, 2012) / bamm"
  )
}

#' @export
print.null_pam <- function(x, ...) {
  m <- x$metadata
  cat(sprintf("<null_pam> method='%s' | %d sites x %d species | n_rep=%d\n",
              m$method, m$n_sites, m$n_species, m$n_rep))
  print(x$summary[, c("metric", "observed", "null_mean", "null_sd", "SES", "p_value", "status")], row.names = FALSE)
  invisible(x)
}
