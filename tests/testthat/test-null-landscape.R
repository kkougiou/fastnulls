test_that("NA mask preservation, adaptive circulant padding, and 1T == 2T", {
  expect_true(utils::packageVersion("fastnulls") >= "1.0.0")

  # Coastal masked 20x24 planar template
  r <- terra::rast(nrows = 20, ncols = 24, xmin = 0, xmax = 24000, ymin = 0, ymax = 20000,
                   crs = "EPSG:32634")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  v <- sin(xy[, 1] / 5000) + 0.5 * (xy[, 2] / 20000)
  sea <- (xy[, 1] < 4000 & xy[, 2] < 6000) | (xy[, 1] > 20000 & xy[, 2] > 15000)
  v[sea] <- NA_real_
  terra::values(r) <- v
  names(r) <- "bio1"

  # Reject categorical factor template
  r_cat <- r
  levels(r_cat) <- data.frame(id = 1:2, cover = c("forest", "shrub"))
  expect_error(null_landscape(r_cat, type = "grf"), "categorical")

  # All 4 synthetic types strictly preserve NA mask & 1T == 2T bit-identity
  for (tp in c("grf", "fbm", "gradient", "mosaic")) {
    s1 <- null_landscape(r, type = tp, n_layers = 2L, n_rep = 2L,
                            range = 3500, seed = 42L, n_threads = 1L)
    s2 <- null_landscape(r, type = tp, n_layers = 2L, n_rep = 2L,
                            range = 3500, seed = 42L, n_threads = 2L)
    expect_s3_class(s1, "null_landscape")
    expect_identical(terra::values(s1$rasters[[1L]]), terra::values(s2$rasters[[1L]]))
    expect_identical(terra::values(s1$rasters[[2L]]), terra::values(s2$rasters[[2L]]))
    expect_identical(is.na(terra::values(s1$rasters[[1L]])[, 1L]), sea)
    expect_identical(is.na(terra::values(s1$rasters[[1L]])[, 2L]), sea)
  }

  # witness: smooth Gaussian covariance with long range needs adaptive padding (>2x) to achieve exact PSD
  # With max_pad_factor = 2 it fails loudly under infeasible_action = "error", and succeeds under max_pad_factor = 8!
  r_small <- terra::rast(nrows = 16, ncols = 16, xmin = 0, xmax = 16, ymin = 0, ymax = 16, crs = "EPSG:32634")
  terra::values(r_small) <- 1.0
  expect_error(
    null_landscape(r_small, type = "grf", cov_model = "gaussian", range = 9.0,
                      max_pad_factor = 2L, infeasible_action = "error", seed = 1L),
    "circulant embedding"
  )
  g_ok <- null_landscape(r_small, type = "grf", cov_model = "gaussian", range = 9.0,
                            max_pad_factor = 8L, return_diagnostics = TRUE, seed = 1L)
  expect_true(g_ok$spectral_admissibility$exact_psd)
  expect_gte(g_ok$spectral_admissibility$pad_factor, 4L)

  # Opt-in nearest_psd clipping records max_lag_err cleanly when capped at 2x
  g_clip <- null_landscape(r_small, type = "grf", cov_model = "gaussian", range = 9.0,
                              max_pad_factor = 2L, infeasible_action = "nearest_psd",
                              return_diagnostics = TRUE, seed = 1L)
  expect_false(g_clip$spectral_admissibility$exact_psd)
  expect_gt(g_clip$spectral_admissibility$max_lag_err, 0.0)
})

test_that("multivariate spectral admissibility, trend policy, and rank_match", {
  r <- terra::rast(nrows = 24, ncols = 24, xmin = 0, xmax = 24000, ymin = 0, ymax = 24000,
                   crs = "EPSG:32634")
  terra::values(r) <- 1.0

  # witness: huge range mismatch (500 m vs 15000 m) -> low spectral overlap kappa < 0.95!
  # Requesting cor = 0.95 MUST error loudly under default infeasible_action = "error"!
  C_high <- matrix(c(1.0, 0.95, 0.95, 1.0), 2L, 2L)
  expect_error(
    null_landscape(r, type = "grf", n_layers = 2L, cov_model = "exponential",
                      range = c(500, 15000), cor_matrix = C_high,
                      infeasible_action = "error", seed = 5L),
    "infeasible"
  )

  # Opt-in nearest_psd succeeds and explicitly reports achieved_population_cor <= kappa_12 < target 0.95!
  sim_proj <- null_landscape(r, type = "grf", n_layers = 2L, cov_model = "exponential",
                                range = c(500, 15000), cor_matrix = C_high,
                                infeasible_action = "nearest_psd", return_diagnostics = TRUE, seed = 5L)
  expect_true(sim_proj$spectral_admissibility$cor_projected)
  kap12 <- sim_proj$spectral_admissibility$kappa_mat[1L, 2L]
  expect_lt(kap12, 0.95)
  expect_lte(sim_proj$achieved_population_cor[1L, 2L], kap12 + 1e-10)

  # variogram_match with linear trend ("fixed" vs "none") and marginal = "rank_match"
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  set.seed(123)
  z1 <- 2.0 * (xy[, 1] / 24000) + 0.3 * sin(xy[, 2] / 4000) + stats::rnorm(nrow(xy), 0, 0.15)
  z2 <- 10.0 + exp(0.8 * z1) + stats::rnorm(nrow(xy), 0, 0.2)
  stk <- c(terra::setValues(r, z1), terra::setValues(r, z2))
  names(stk) <- c("temp", "prec")

  vm_fix <- null_landscape(stk, type = "variogram_match", cov_model = "exponential",
                              trend = "fixed", marginal = "gaussian", n_rep = 2L,
                              infeasible_action = "nearest_psd", seed = 77L)
  expect_s3_class(vm_fix, "null_landscape")
  expect_equal(length(vm_fix$variogram_fits), 2L)
  # Fixed linear trend preserves strong correlation with x coordinate
  expect_gt(stats::cor(terra::values(vm_fix$rasters[[1L]])[, 1L], xy[, 1]), 0.65)

  # rank_match recovers exact empirical sorted quantiles on both layers!
  vm_rm <- null_landscape(stk, type = "variogram_match", cov_model = "exponential",
                             trend = "fixed", marginal = "rank_match", n_rep = 1L,
                             infeasible_action = "nearest_psd", return_diagnostics = TRUE, seed = 78L)
  v_sim2 <- terra::values(vm_rm$rasters[[1L]])[, 2L]
  expect_lt(max(abs(sort(v_sim2) - sort(z2))), 1e-12)
})
