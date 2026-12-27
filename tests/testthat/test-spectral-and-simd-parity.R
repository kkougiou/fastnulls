# Spectral subsets, SIMD parity and worker thread limits

test_that("null_msr(..., rows = idx) is identical() to full[idx, ] across engines & marginals", {
  # 1. exact_mem (connected, with unsorted & duplicate rows)
  set.seed(20261)
  n_ex <- 48L
  coords_ex <- data.frame(x = stats::runif(n_ex, 0, 10000), y = stats::runif(n_ex, 0, 10000))
  X_ex <- cbind(
    bio1 = sin(coords_ex$x / 3000) + 0.3 * stats::rnorm(n_ex),
    bio2 = cos(coords_ex$y / 3000) + 0.5 * sin(coords_ex$x / 4000),
    const_v = rep(42.0, n_ex)
  )
  idx_ex <- c(25L, 3L, 25L, 48L, 1L, 12L)

  for (marg in c("spectral", "rank_remap")) {
    full_m <- suppressWarnings(null_msr(
      X_ex, coords = coords_ex, n_rep = 4L, engine = "exact_mem",
      marginal = marg, seed = 701L, n_threads = 1L
    ))
    sub_m1 <- suppressWarnings(null_msr(
      X_ex, coords = coords_ex, n_rep = 4L, engine = "exact_mem",
      marginal = marg, rows = idx_ex, seed = 701L, n_threads = 1L
    ))
    sub_m2 <- suppressWarnings(null_msr(
      X_ex, coords = coords_ex, n_rep = 4L, engine = "exact_mem",
      marginal = marg, rows = idx_ex, seed = 701L, n_threads = 2L
    ))
    expect_identical(sub_m1$replicates, sub_m2$replicates)
    for (r in seq_len(4L)) {
      expect_identical(sub_m1$replicates[[r]], full_m$replicates[[r]][idx_ex, , drop = FALSE])
    }
  }

  # 2. lanczos_mem (21x21 = 441 > 400 -> exercises Thick-Restart Block Lanczos + Haar residual + parallel Lanczos 1T==2T)
  r21 <- terra::rast(nrows = 21L, ncols = 21L, xmin = 0, xmax = 21000, ymin = 0, ymax = 21000, crs = "EPSG:32634")
  xy21 <- terra::xyFromCell(r21, seq_len(441L))
  set.seed(20262)
  v1 <- sin(xy21[, 1L] / 5000) + 0.4 * stats::rnorm(441L)
  v2 <- 0.6 * v1 + cos(xy21[, 2L] / 5000) + 0.3 * stats::rnorm(441L)
  stk21 <- c(terra::setValues(r21, v1), terra::setValues(r21, v2))
  names(stk21) <- c("v1", "v2")
  idx_l <- c(400L, 17L, 222L, 17L, 5L, 441L)

  # Fresh Lanczos basis 1T == 2T bit-identity
  l_1t <- suppressWarnings(null_msr(
    stk21, n_rep = 3L, engine = "lanczos_mem", graph = "queen", k_mem = 20L,
    residual_mode = "orthogonal_householder", return_basis = TRUE,
    return_raster = FALSE, seed = 702L, n_threads = 1L
  ))
  l_2t <- suppressWarnings(null_msr(
    stk21, n_rep = 3L, engine = "lanczos_mem", graph = "queen", k_mem = 20L,
    residual_mode = "orthogonal_householder", return_basis = TRUE,
    return_raster = FALSE, seed = 702L, n_threads = 2L
  ))
  expect_identical(l_1t$basis$single_basis$vectors, l_2t$basis$single_basis$vectors)
  expect_identical(l_1t$basis$single_basis$values, l_2t$basis$single_basis$values)
  expect_identical(l_1t$replicates, l_2t$replicates)

  for (marg in c("spectral", "rank_remap")) {
    full_l <- suppressWarnings(null_msr(
      stk21, n_rep = 3L, engine = "lanczos_mem", graph = "queen", k_mem = 20L,
      marginal = marg, basis = l_1t$basis, return_raster = FALSE, seed = 703L, n_threads = 1L
    ))
    sub_l <- suppressWarnings(null_msr(
      stk21, n_rep = 3L, engine = "lanczos_mem", graph = "queen", k_mem = 20L,
      marginal = marg, basis = l_1t$basis, rows = idx_l, seed = 703L, n_threads = 2L
    ))
    expect_null(sub_l$rasters)
    for (r in seq_len(3L)) {
      expect_identical(sub_l$replicates[[r]], full_l$replicates[[r]][idx_l, , drop = FALSE])
    }
  }

  # 3. dct_spectral and fft_spectral on prime/non-pow2 grid (17 x 19) with rows subset
  r17 <- terra::rast(nrows = 17L, ncols = 19L, xmin = 0, xmax = 19000, ymin = 0, ymax = 17000, crs = "EPSG:32634")
  xy17 <- terra::xyFromCell(r17, seq_len(17L * 19L))
  stk17 <- c(
    terra::setValues(r17, sin(xy17[, 1L] / 4000) + cos(xy17[, 2L] / 3500)),
    terra::setValues(r17, 0.5 * xy17[, 1L] / 19000 - 0.3 * xy17[, 2L] / 17000)
  )
  names(stk17) <- c("a", "b")
  idx_s <- c(323L, 1L, 160L, 42L, 160L)
  for (eng in c("dct_spectral", "fft_spectral")) {
    for (marg in c("spectral", "rank_remap")) {
      full_s <- null_msr(stk17, n_rep = 3L, engine = eng, marginal = marg,
                         return_raster = FALSE, seed = 704L, n_threads = 1L)
      sub_s <- null_msr(stk17, n_rep = 3L, engine = eng, marginal = marg,
                        rows = idx_s, seed = 704L, n_threads = 2L)
      for (r in seq_len(3L)) {
        expect_identical(sub_s$replicates[[r]], full_s$replicates[[r]][idx_s, , drop = FALSE])
      }
    }
  }

  # 4. Archipelago within_component with rows subset (both spectral & rank_remap)
  r_arch <- terra::rast(nrows = 9L, ncols = 9L, xmin = 0, xmax = 9000, ymin = 0, ymax = 9000, crs = "EPSG:32634")
  m1 <- matrix(NA_real_, 9L, 9L); m2 <- matrix(NA_real_, 9L, 9L)
  m1[1:3, 1:3] <- matrix(1:9, 3L, 3L) + 0.1
  m2[1:3, 1:3] <- matrix(9:1, 3L, 3L) + 0.2
  m1[6:8, 6:8] <- matrix(11:19, 3L, 3L) + 0.3
  m2[6:8, 6:8] <- matrix(19:11, 3L, 3L) + 0.4
  stk_a <- c(terra::setValues(r_arch, as.vector(t(m1))), terra::setValues(r_arch, as.vector(t(m2))))
  names(stk_a) <- c("x1", "x2")
  idx_a <- c(18L, 2L, 10L, 2L)
  for (marg in c("spectral", "rank_remap")) {
    full_a <- null_msr(stk_a, n_rep = 3L, engine = "exact_mem", disconnected = "within_component",
                       island_means = "permute_similar_area", marginal = marg,
                       return_raster = FALSE, seed = 705L, n_threads = 1L)
    sub_a <- null_msr(stk_a, n_rep = 3L, engine = "exact_mem", disconnected = "within_component",
                      island_means = "permute_similar_area", marginal = marg,
                      rows = idx_a, seed = 705L, n_threads = 2L)
    for (r in seq_len(3L)) {
      expect_identical(sub_a$replicates[[r]], full_a$replicates[[r]][idx_a, , drop = FALSE])
    }
  }

  # 5. Guard rails on invalid rows / return_raster conflict
  expect_error(null_msr(stk17, rows = integer(0)), "rows")
  expect_error(null_msr(stk17, rows = c(0L, 1L)), "rows")
  expect_error(null_msr(stk17, rows = c(1L, 9999L)), "rows")
  expect_error(null_msr(stk17, rows = c(1.5, 2.0)), "rows")
  expect_error(null_msr(stk17, rows = 1:5, return_raster = TRUE), "return_raster")
})

test_that("32x32 tiled transpose & Bluestein Fft1DPlan across >32 non-pow2 grids", {
  r35 <- terra::rast(nrows = 35L, ncols = 37L, xmin = 0, xmax = 37000, ymin = 0, ymax = 35000, crs = "EPSG:32634")
  xy35 <- terra::xyFromCell(r35, seq_len(35L * 37L))
  stk35 <- c(
    terra::setValues(r35, sin(xy35[, 1L] / 7000) + cos(xy35[, 2L] / 6000)),
    terra::setValues(r35, cos(xy35[, 1L] / 5000) - sin(xy35[, 2L] / 8000))
  )
  names(stk35) <- c("e1", "e2")

  d1 <- null_msr(stk35, n_rep = 2L, engine = "dct_spectral", return_raster = FALSE, seed = 710L, n_threads = 1L)
  d2 <- null_msr(stk35, n_rep = 2L, engine = "dct_spectral", return_raster = FALSE, seed = 710L, n_threads = 2L)
  expect_identical(d1$replicates, d2$replicates)
  expect_lt(d1$diagnostics$max_cor_err, 1e-10)

  f1 <- null_msr(stk35, n_rep = 2L, engine = "fft_spectral", return_raster = FALSE, seed = 711L, n_threads = 1L)
  f2 <- null_msr(stk35, n_rep = 2L, engine = "fft_spectral", return_raster = FALSE, seed = 711L, n_threads = 2L)
  expect_identical(f1$replicates, f2$replicates)
  expect_lt(f1$diagnostics$max_cor_err, 1e-10)
})

test_that("lon/lat Haversine a-space binning & multi-species incremental Wasserstein-1", {
  # Fine ~1 km geographic lon/lat grid with lattice distance ties
  r_ll <- terra::rast(nrows = 12L, ncols = 12L, xmin = 22.0, xmax = 22.12, ymin = 37.0, ymax = 37.12, crs = "EPSG:4326")
  terra::values(r_ll) <- 1.0
  xy_ll <- terra::xyFromCell(r_ll, seq_len(144L))

  ms_ll <- rbind(
    data.frame(species = "spA", x = xy_ll[c(14L, 15L, 26L, 27L, 38L, 50L), 1L], y = xy_ll[c(14L, 15L, 26L, 27L, 38L, 50L), 2L]),
    data.frame(species = "spB", x = xy_ll[c(64L, 65L, 76L, 77L, 88L), 1L],      y = xy_ll[c(64L, 65L, 76L, 77L, 88L), 2L]),
    data.frame(species = "spC", x = xy_ll[c(100L, 101L, 112L, 124L), 1L],       y = xy_ll[c(100L, 101L, 112L, 124L), 2L])
  )

  # Lon/lat Osborne KL + rare_endemic JSD (inter & inter_sep)
  for (md in c("inter", "inter_sep")) {
    fx_kl1 <- null_distance_matched(ms_ll, mask_raster = r_ll, mode = md, variant = "osborne",
                                divergence = "kl", n_rep = 2L, max_iter = 300L, patience = 150L,
                                seed = 720L, n_threads = 1L)
    fx_kl2 <- null_distance_matched(ms_ll, mask_raster = r_ll, mode = md, variant = "osborne",
                                divergence = "kl", n_rep = 2L, max_iter = 300L, patience = 150L,
                                seed = 720L, n_threads = 2L)
    expect_identical(fx_kl1$replicates, fx_kl2$replicates)
    expect_identical(fx_kl1$diagnostics, fx_kl2$diagnostics)
    expect_true(all(fx_kl1$diagnostics$kl_final <= fx_kl1$diagnostics$kl_init))

    fx_jsd <- null_distance_matched(ms_ll, mask_raster = r_ll, mode = md, variant = "rare_endemic",
                                divergence = "jsd", optimizer = "metropolis",
                                n_rep = 2L, max_iter = 300L, patience = 150L,
                                seed = 721L, n_threads = 2L)
    expect_true(all(is.finite(fx_jsd$diagnostics$kl_final)))

    # Multi-species Wasserstein-1 (greedy & metropolis) testing exact incremental multiset updates!
    fx_w1a <- null_distance_matched(ms_ll, mask_raster = r_ll, mode = md, variant = "rare_endemic",
                                divergence = "wasserstein", optimizer = "metropolis",
                                n_rep = 2L, max_iter = 300L, patience = 150L,
                                seed = 722L, n_threads = 1L)
    fx_w1b <- null_distance_matched(ms_ll, mask_raster = r_ll, mode = md, variant = "rare_endemic",
                                divergence = "wasserstein", optimizer = "metropolis",
                                n_rep = 2L, max_iter = 300L, patience = 150L,
                                seed = 722L, n_threads = 2L)
    expect_identical(fx_w1a$replicates, fx_w1b$replicates)
    expect_identical(fx_w1a$diagnostics, fx_w1b$diagnostics)
    expect_true(all(fx_w1a$diagnostics$kl_final <= fx_w1a$diagnostics$kl_init))
  }
})

test_that("forced scalar-vs-AVX2+POPCNT bitset parity on >256-bit widths", {
  set.seed(20263)
  # Co-occurrence: N = 300 sites (W_N = 5 uint64 words: 1 full 4-word AVX2 vector + 1 tail word)
  X_cooc <- matrix(stats::rbinom(300L * 14L, 1L, 0.32), nrow = 300L, ncol = 14L)
  X_cooc[, 1L] <- 0L # include empty species edge case
  p_cooc <- fastnulls:::cooc_simd_parity_cpp(X_cooc)
  expect_identical(p_cooc$scalar, p_cooc$simd)

  # Curveball: S = 300 species (W = 5 uint64 words: 1 full 4-word AVX2 vector + 1 tail word)
  X_cb <- matrix(stats::rbinom(24L * 300L, 1L, 0.35), nrow = 24L, ncol = 300L)
  mask_cb <- matrix(1L, nrow = 24L, ncol = 300L)
  mask_cb[X_cb == 0L & stats::runif(24L * 300L) < 0.2] <- 0L

  p_cb0 <- fastnulls:::randomize_simd_parity_cpp(X_cb, matrix(0L, 0L, 0L), FALSE, 250L, 730L)
  expect_identical(p_cb0$scalar_mat, p_cb0$simd_mat)
  expect_identical(p_cb0$scalar_att, p_cb0$simd_att)
  expect_identical(p_cb0$scalar_eff, p_cb0$simd_eff)

  p_cb1 <- fastnulls:::randomize_simd_parity_cpp(X_cb, mask_cb, TRUE, 250L, 731L)
  expect_identical(p_cb1$scalar_mat, p_cb1$simd_mat)
  expect_identical(p_cb1$scalar_att, p_cb1$simd_att)
  expect_identical(p_cb1$scalar_eff, p_cb1$simd_eff)
})

test_that("PSOCK worker 1-thread auto-clamp & boolean env-flag parsing (zero parallel:::)", {
  old_w <- Sys.getenv("ESMVERSE_PSOCK_WORKER", unset = NA_character_)
  old_l <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  old_nc <- Sys.getenv("NOT_CRAN", unset = NA_character_)
  on.exit({
    if (is.na(old_w)) Sys.unsetenv("ESMVERSE_PSOCK_WORKER") else Sys.setenv("ESMVERSE_PSOCK_WORKER" = old_w)
    if (is.na(old_l)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_l)
    if (is.na(old_nc)) Sys.unsetenv("NOT_CRAN") else Sys.setenv("NOT_CRAN" = old_nc)
  }, add = TRUE)

  Sys.setenv("NOT_CRAN" = "true")
  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "1")
  expect_true(fastnulls:::.fnull_is_psock_worker())
  expect_identical(fastnulls:::.fnull_resolve_threads(8L), 1L)

  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "TRUE")
  expect_identical(fastnulls:::.fnull_resolve_threads(6L), 1L)

  # Falsy strings must NOT clamp
  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "0")
  expect_false(fastnulls:::.fnull_is_psock_worker())
  expect_identical(fastnulls:::.fnull_resolve_threads(6L), 6L)

  Sys.setenv("ESMVERSE_PSOCK_WORKER" = "false")
  expect_identical(fastnulls:::.fnull_resolve_threads(6L), 6L)

  # _R_CHECK_LIMIT_CORES_ boolean semantics ("false"/"0" do not cap; "warn"/"TRUE" cap at 2L)
  Sys.unsetenv("ESMVERSE_PSOCK_WORKER")
  Sys.unsetenv("NOT_CRAN")
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "false")
  expect_identical(fastnulls:::.fnull_resolve_threads(6L), 6L)
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "0")
  expect_identical(fastnulls:::.fnull_resolve_threads(6L), 6L)
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "warn")
  expect_identical(fastnulls:::.fnull_resolve_threads(6L), 2L)
})

test_that("live PSOCK cluster worker auto-clamps .fnull_resolve_threads() to 1L", {
  skip_on_cran()
  cl <- parallel::makePSOCKcluster(1L)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  lib_paths <- .libPaths()
  res <- parallel::clusterCall(cl, function(lp) {
    .libPaths(lp)
    list(
      is_worker = fastnulls:::.fnull_is_psock_worker(),
      threads   = fastnulls:::.fnull_resolve_threads(8L)
    )
  }, lib_paths)[[1L]]
  expect_true(res$is_worker)
  expect_identical(res$threads, 1L)
})
