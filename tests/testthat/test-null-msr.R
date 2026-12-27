test_that("exact_mem singleton, pair gap bound, univariate triplet, and 1^perp deflation", {
  expect_true(utils::packageVersion("fastnulls") >= "1.0.0")

  # 10x10 regular grid with 3 spatially structured + correlated predictors (includes degenerate eigenvalues!)
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000, ymin = 0, ymax = 10000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  set.seed(11)
  v1 <- sin(xy[, 1] / 2500) + 0.5 * cos(xy[, 2] / 2500) + stats::rnorm(100, 0, 0.1)
  v2 <- 0.7 * v1 + 0.4 * (xy[, 2] / 10000) + stats::rnorm(100, 0, 0.15)
  v3 <- exp(0.5 * v1) # strictly positive predictor for support-violation check
  stk <- c(terra::setValues(r, v1), terra::setValues(r, v2), terra::setValues(r, v3))
  names(stk) <- c("bio1", "bio2", "prec")

  # Singleton: exact Moran's I and exact cross-predictor correlation (<= 1e-10), 1T == 2T
  m1 <- suppressWarnings(null_msr(stk, n_rep = 4L, engine = "exact_mem", graph = "queen",
                                      msr_type = "singleton", return_basis = TRUE,
                                      seed = 42L, n_threads = 1L))
  m2 <- suppressWarnings(null_msr(stk, n_rep = 4L, engine = "exact_mem", graph = "queen",
                                      msr_type = "singleton", return_basis = FALSE,
                                      seed = 42L, n_threads = 2L))
  expect_s3_class(m1, "null_msr")
  expect_identical(m1$replicates, m2$replicates)
  expect_lt(max(abs(m1$diagnostics$delta_moran)), 1e-10)
  expect_lt(m1$diagnostics$max_cor_err, 1e-10)
  # Check exact 1^perp deflation of all basis eigenvectors
  V <- m1$basis$single_basis$vectors
  expect_lt(max(abs(colSums(V))), 1e-12)
  expect_lt(max(abs(crossprod(V) - diag(ncol(V)))), 1e-10)

  # Pair: exact covariance and realized |delta I| <= analytical pair_gap_bound
  mp <- suppressWarnings(null_msr(stk, n_rep = 5L, engine = "exact_mem", graph = "queen",
                                      msr_type = "pair", basis = m1$basis, seed = 43L))
  expect_lt(mp$diagnostics$max_cor_err, 1e-10)
  realized_gap <- max(abs(sweep(mp$diagnostics$null_moran_by_rep, 2L, mp$diagnostics$obs_moran, "-")))
  expect_lte(realized_gap, mp$diagnostics$max_pair_gap_bound + 1e-10)

  # Triplet: strictly univariate (p > 1 errors cleanly); p = 1 preserves exact Moran's I & variance
  expect_error(
    null_msr(stk, n_rep = 2L, engine = "exact_mem", msr_type = "triplet"),
    "univariate"
  )
  mt <- null_msr(stk[[1L]], n_rep = 4L, engine = "exact_mem", graph = "queen",
                     msr_type = "triplet", seed = 44L)
  expect_lt(max(abs(mt$diagnostics$delta_moran)), 1e-10)
  obs_var <- stats::var(v1)
  sim_vars <- vapply(mt$replicates, function(M) stats::var(M[, 1L]), numeric(1))
  expect_lt(max(abs(sim_vars - obs_var)), 1e-10)
})

test_that("4-site rank-loss witness, zero V_K/V_K^perp mixing, and Block Lanczos", {
  # 4-site rank-loss witness (n = 4, p = 3, K = 1 -> dim({1, V_K}^perp) = 2 < p!)
  # Old projected-permutation + Cholesky collapsed rank; shared orthogonal Householder preserves Z^T Z EXACTLY!
  coords4 <- data.frame(x = c(0, 1, 2, 3), y = c(0, 0, 0, 0))
  X4 <- cbind(
    a = c(1.0, 2.0, 3.0, 4.0),
    b = c(2.0, 1.0, 4.0, 3.0),
    c = c(1.0, 4.0, 2.0, 3.0)
  )
  Z4 <- scale(X4, scale = FALSE)
  G4 <- crossprod(Z4)
  m4 <- suppressWarnings(null_msr(
    X4, coords = coords4, n_rep = 5L, engine = "lanczos_mem",
    graph = "knn", knn_k = 2L, k_mem = 1L,
    residual_mode = "orthogonal_householder", seed = 7L
  ))
  for (r in seq_len(5L)) {
    Zr <- scale(m4$replicates[[r]], scale = FALSE)
    expect_lt(max(abs(crossprod(Zr) - G4)), 1e-10)
  }

  # Zero V_K / V_K^perp mixing witness (I ~ 0.95 smooth col vs noisy col)
  n_big <- 441L # 21x21 > 400 -> exercises full Thick-Restart Block Lanczos Krylov loop!
  r21 <- terra::rast(nrows = 21, ncols = 21, xmin = 0, xmax = 21000, ymin = 0, ymax = 21000,
                     crs = "EPSG:32634")
  xy21 <- terra::xyFromCell(r21, seq_len(n_big))
  set.seed(77)
  smooth_col <- sin(xy21[, 1] / 6000) + cos(xy21[, 2] / 6000)
  noisy_col  <- 0.25 * smooth_col + stats::rnorm(n_big, 0, 1.0)
  stk21 <- c(terra::setValues(r21, smooth_col), terra::setValues(r21, noisy_col))
  names(stk21) <- c("smooth", "noisy")

  ml1 <- suppressWarnings(null_msr(
    stk21, n_rep = 3L, engine = "lanczos_mem", graph = "queen", k_mem = 32L,
    residual_mode = "orthogonal_householder", return_basis = TRUE, seed = 99L, n_threads = 1L
  ))
  ml2 <- suppressWarnings(null_msr(
    stk21, n_rep = 3L, engine = "lanczos_mem", graph = "queen", k_mem = 32L,
    residual_mode = "orthogonal_householder", basis = ml1$basis, seed = 99L, n_threads = 2L
  ))
  expect_identical(ml1$replicates, ml2$replicates)
  expect_lt(ml1$diagnostics$max_ritz_residual, 1e-6)
  expect_lt(ml1$diagnostics$max_cor_err, 1e-10)
  # Smooth column stays strongly spatially autocorrelated; noisy stays low (no mixing!)
  expect_gt(ml1$diagnostics$null_moran_mean["smooth"], 0.85)
  expect_lt(abs(ml1$diagnostics$delta_moran["smooth"]), 0.05)
  expect_lt(ml1$diagnostics$null_moran_mean["noisy"], 0.35)

  # Fingerprint mismatch triggers warning & fresh basis recomputation
  w_fp <- testthat::capture_warnings(
    null_msr(stk21, n_rep = 1L, engine = "lanczos_mem", graph = "rook",
                 k_mem = 32L, basis = ml1$basis, seed = 99L)
  )
  expect_true(any(grepl("fingerprint", w_fp, ignore.case = TRUE)))
})

test_that("24-island archipelago non-collapse (within_component) and dct/fft spectral", {
  # Build synthetic 24-island archipelago (4 x 6 islands of 3x3 cells separated by 2-cell sea channels)
  H <- 22L; W <- 32L
  r <- terra::rast(nrows = H, ncols = W, xmin = 0, xmax = W * 1000, ymin = 0, ymax = H * 1000,
                   crs = "EPSG:32634")
  mat1 <- matrix(NA_real_, H, W)
  mat2 <- matrix(NA_real_, H, W)
  set.seed(2026)
  for (ir in 0:3) {
    for (ic in 0:5) {
      r0 <- 2L + ir * 5L; c0 <- 2L + ic * 5L
      island_mean1 <- ir * 2.0 + ic * 0.5
      island_mean2 <- 10.0 + ic * 1.2 - ir * 0.4
      for (dr in 0:2) {
        for (dc in 0:2) {
          mat1[r0 + dr, c0 + dc] <- island_mean1 + 0.3 * dr - 0.2 * dc + stats::rnorm(1, 0, 0.05)
          mat2[r0 + dr, c0 + dc] <- island_mean2 + 0.2 * dr + 0.25 * dc + stats::rnorm(1, 0, 0.05)
        }
      }
    }
  }
  arch <- c(terra::setValues(r, as.vector(t(mat1))), terra::setValues(r, as.vector(t(mat2))))
  names(arch) <- c("tmean", "prec")

  # Default within_component handles all 24 islands with 100% success & preserves exact island means!
  ma <- null_msr(arch, n_rep = 4L, engine = "lanczos_mem", graph = "queen",
                     disconnected = "within_component", island_means = "fixed",
                     return_basis = TRUE, seed = 55L)
  expect_equal(ma$diagnostics$n_components, 24L)
  expect_equal(length(ma$replicates), 4L)
  # Exact island means preserved
  cid <- ma$basis$graph$comp_id
  obs_M <- terra::values(arch)[ma$valid_cells, , drop = FALSE]
  for (k in seq_len(24L)) {
    idx_k <- which(cid == k)
    expect_equal(colMeans(ma$replicates[[1L]][idx_k, , drop = FALSE]),
                 colMeans(obs_M[idx_k, , drop = FALSE]), tolerance = 1e-10)
  }

  # disconnected = "error" fails loudly; "bridge_mst" connects to 1 component
  expect_error(
    null_msr(arch, n_rep = 1L, graph = "queen", disconnected = "error"),
    "disconnected components"
  )
  mb <- null_msr(arch, n_rep = 2L, engine = "exact_mem", graph = "queen",
                     disconnected = "bridge_mst", seed = 56L)
  expect_equal(mb$diagnostics$n_components, 1L)
  expect_lt(mb$diagnostics$max_cor_err, 1e-10)

  # dct_spectral & fft_spectral on complete 16x16 rectangle (exact Neumann rook I + exact cor, 1T == 2T)
  r16 <- terra::rast(nrows = 16, ncols = 16, xmin = 0, xmax = 16000, ymin = 0, ymax = 16000,
                     crs = "EPSG:32634")
  xy16 <- terra::xyFromCell(r16, seq_len(256))
  set.seed(88)
  x1 <- sin(xy16[, 1] / 3500) + cos(xy16[, 2] / 4000)
  x2 <- 0.6 * x1 + 0.5 * sin((xy16[, 1] + xy16[, 2]) / 5000) + 5.0
  stk16 <- c(terra::setValues(r16, x1), terra::setValues(r16, x2))
  names(stk16) <- c("v1", "v2")

  d1 <- null_msr(stk16, n_rep = 3L, engine = "dct_spectral", graph = "rook", seed = 31L, n_threads = 1L)
  d2 <- null_msr(stk16, n_rep = 3L, engine = "dct_spectral", graph = "rook", seed = 31L, n_threads = 2L)
  expect_identical(d1$replicates, d2$replicates)
  # 2D DCT-II is exact singleton MSR of the reflecting Neumann rook-Laplacian L = D - W_rook:
  # verify exact Dirichlet edge-difference energy sum_{(i,j)} (x_i - x_j)^2 conservation (<= 1e-10)
  # AND exact cross-predictor correlation (<= 1e-10), plus small boundary-degree Moran's I shift
  neumann_energy <- function(v, H = 16L, W = 16L) {
    M <- matrix(v, nrow = H, ncol = W, byrow = TRUE)
    sum((M[-1L, ] - M[-H, ])^2) + sum((M[, -1L] - M[, -W])^2)
  }
  expect_lt(abs(neumann_energy(d1$replicates[[1L]][, 1L]) - neumann_energy(x1)), 1e-10)
  expect_lt(abs(neumann_energy(d1$replicates[[1L]][, 2L]) - neumann_energy(x2)), 1e-10)
  expect_lt(max(abs(d1$diagnostics$delta_moran)), 0.05)
  expect_lt(d1$diagnostics$max_cor_err, 1e-10)

  f1 <- null_msr(stk16, n_rep = 3L, engine = "fft_spectral", graph = "rook", seed = 32L, n_threads = 1L)
  f2 <- null_msr(stk16, n_rep = 3L, engine = "fft_spectral", graph = "rook", seed = 32L, n_threads = 2L)
  expect_identical(f1$replicates, f2$replicates)
  expect_lt(f1$diagnostics$max_cor_err, 1e-10)

  # rank_remap restores exact sorted observed marginals
  dr <- null_msr(stk16, n_rep = 2L, engine = "dct_spectral", marginal = "rank_remap", seed = 33L)
  expect_lt(max(abs(sort(dr$replicates[[1L]][, 2L]) - sort(x2))), 1e-12)

  # Masked coastal grid emits fill_fraction warning on dct_spectral & uses honest preservation label (M03)
  expect_warning(
    dm <- null_msr(arch, n_rep = 1L, engine = "dct_spectral", seed = 34L),
    "fill_fraction"
  )
  expect_true("approximate_masked_grid_spectral_structure" %in% dm$provenance$preserved)
  expect_true(all(c("land_var_ratio", "land_cov_max_diff") %in% names(dm$diagnostics)))
})

test_that("Haar orthogonal residual breaks R_null~R_obs identity, adaptive K, bucketed kNN parity", {
  # C01 regression witness: 30x30 grid (N=900) with k_mem=16 and high residual variance!
  # Former p+6 Householder reflection left cor(R_null, R_obs) ~ 0.995; Haar frame gives |cor| ~ 0!
  r30 <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30000, ymin = 0, ymax = 30000,
                     crs = "EPSG:32634")
  xy30 <- terra::xyFromCell(r30, seq_len(900L))
  set.seed(2026)
  g1 <- 0.3 * sin(xy30[, 1] / 6000) + stats::rnorm(900, 0, 1.0)
  g2 <- 0.5 * g1 + 0.3 * cos(xy30[, 2] / 6000) + stats::rnorm(900, 0, 1.0)
  g3 <- -0.4 * g1 + 0.4 * g2 + stats::rnorm(900, 0, 1.0)
  stk30 <- c(terra::setValues(r30, g1), terra::setValues(r30, g2), terra::setValues(r30, g3))
  names(stk30) <- c("x1", "x2", "x3")
  X_obs <- cbind(g1, g2, g3)
  G_obs <- crossprod(scale(X_obs, scale = FALSE))

  mc <- suppressWarnings(null_msr(
    stk30, n_rep = 10L, engine = "lanczos_mem", graph = "queen", k_mem = 16L,
    residual_mode = "orthogonal_householder", return_basis = TRUE, seed = 101L, n_threads = 2L
  ))
  V_K <- mc$basis$single_basis$vectors
  Z_obs <- scale(X_obs, scale = FALSE)
  R_obs <- Z_obs - V_K %*% crossprod(V_K, Z_obs)
  res_cors <- vapply(mc$replicates, function(Mr) {
    Zr <- scale(Mr, scale = FALSE)
    expect_lt(max(abs(crossprod(Zr) - G_obs)), 1e-9)
    Rr <- Zr - V_K %*% crossprod(V_K, Zr)
    # Orthogonal residual strictly in {1, V_K}^perp with exact Gram matrix R_obs^T R_obs!
    expect_lt(max(abs(colSums(Rr))), 1e-9)
    expect_lt(max(abs(crossprod(V_K, Rr))), 1e-9)
    expect_lt(max(abs(crossprod(Rr) - crossprod(R_obs))), 1e-9)
    mean(abs(diag(stats::cor(Rr, R_obs))))
  }, numeric(1))
  # Mean |cor(R_null, R_obs)| must be near 0 (1/sqrt(N-K-1) ~ 0.03), NEVER 0.995!
  expect_lt(mean(res_cors), 0.15)

  # H02: adaptive Lanczos K stepping reaches min_var_explained on smooth field automatically
  sm1 <- sin(xy30[, 1] / 8000) + cos(xy30[, 2] / 8000)
  sm2 <- 0.6 * sm1 + sin((xy30[, 1] + xy30[, 2]) / 10000)
  stk_sm <- c(terra::setValues(r30, sm1), terra::setValues(r30, sm2)); names(stk_sm) <- c("s1", "s2")
  m_ad <- null_msr(stk_sm, n_rep = 2L, engine = "lanczos_mem", graph = "queen",
                       min_var_explained = 0.95, k_max = 128L, seed = 5L)
  expect_lt(max(m_ad$diagnostics$residual_share), 0.05 + 1e-9)

  # M06: bucketed exact 2D kNN on N = 600 (> 512 threshold) matches brute-force exact neighbor set!
  set.seed(606)
  pts <- data.frame(x = stats::runif(600, 0, 1000), y = stats::runif(600, 0, 1000))
  g_knn <- fastnulls:::msr_build_graph_cpp(
    x = pts$x, y = pts$y, valid_cells_1b = integer(0), H = 0L, W = 0L,
    graph_code = 2L, style_code = 0L, knn_k = 6L, max_dist = NA_real_,
    disc_code = 0L, is_lonlat = FALSE
  )
  expect_equal(g_knn$n_components, 1L)
  # Spot-check 15 random nodes against exact brute-force Euclidean k=6 nearest neighbors
  D_all <- as.matrix(stats::dist(pts))
  diag(D_all) <- Inf
  for (i in seq(1L, 600L, by = 40L)) {
    bf_nb <- order(D_all[i, ])[1:6]
    # CSR stores symmetric union of directed kNN edges -> bf_nb must all be present in row i!
    st <- g_knn$row_ptr[i] + 1L; en <- g_knn$row_ptr[i + 1L]
    csr_nb <- g_knn$col_idx[st:en] + 1L
    expect_true(all(bf_nb %in% csr_nb))
  }
})
