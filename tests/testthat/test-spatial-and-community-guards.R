# Input validation for spatial and community null models

test_that("MSR, NLMR, fauxcurrence guards", {
  lon <- c(-179.99, 179.99, -179.3, 179.3, rep(seq(-150, 150, length.out = 51), each = 10))
  lat <- c(0, 0, 0, 0, rep(seq(-60, 60, length.out = 10), 51))
  g <- fastnulls:::msr_build_graph_cpp(lon, lat, integer(), 0L, 0L, 2L, 0L, 1L, NA_real_, 0L, TRUE)
  nbr1 <- g$col_idx[seq.int(g$row_ptr[1L] + 1L, g$row_ptr[2L])] + 1L
  nbr2 <- g$col_idx[seq.int(g$row_ptr[2L] + 1L, g$row_ptr[3L])] + 1L
  expect_true(2L %in% nbr1)
  expect_true(1L %in% nbr2)

  lon_big <- c(-179.99, 179.99, -179.2, 179.2, 0.0, 180.0,
               rep(seq(-160, 160, length.out = 70), each = 30))
  lat_big <- c(0.0, 0.0, 0.0, 0.0, 89.99, 89.99,
               rep(seq(-75, 75, length.out = 30), 70))
  gb <- fastnulls:::msr_build_graph_cpp(lon_big, lat_big, integer(), 0L, 0L, 2L, 0L, 1L, NA_real_, 0L, TRUE)
  nbr1_big <- gb$col_idx[seq.int(gb$row_ptr[1L] + 1L, gb$row_ptr[2L])] + 1L
  nbr5_big <- gb$col_idx[seq.int(gb$row_ptr[5L] + 1L, gb$row_ptr[6L])] + 1L
  expect_true(2L %in% nbr1_big)
  expect_true(6L %in% nbr5_big)

  expect_error(
    fastnulls:::msr_build_graph_cpp(c(0, 1), c(0, 95), integer(), 0L, 0L, 2L, 0L, 1L, NA_real_, 0L, TRUE),
    "latitudes"
  )

  x <- matrix(c(-1, 1, 1, -1), 4L)
  V <- matrix(c(1, 1, -1, -1) / 2, 4L)
  f <- function(s) {
    fastnulls:::msr_draw_from_basis_cpp(x * s, V, 1, 2L, 0L, 0L, FALSE, 1L, 1L)$replicates[[1L]]
  }
  ratios <- vapply(c(1, 1e-8, 1e-12), function(s) {
    stats::var(c(f(s))) / stats::var(c(x * s))
  }, numeric(1))
  expect_equal(ratios, c(1, 1, 1), tolerance = 1e-10)

  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4, crs = "EPSG:32634")
  terra::values(r) <- seq_len(16L)
  expect_error(null_landscape(r, sill = Inf, return_diagnostics = TRUE), "finite")
  expect_error(null_landscape(r, range = Inf), "finite")
  expect_error(null_landscape(r, nugget = NaN), "finite")
  expect_error(null_landscape(r, n_rep = 0L), "integer >= 1")
  expect_error(null_landscape(r, n_rep = 1.5), "integer >= 1")
  expect_error(null_msr(r, n_rep = 0L), "integer >= 1")
  expect_error(null_msr(r, n_rep = NA), "integer >= 1")
  expect_error(null_distance_matched(data.frame(x = c(0.5, 1.5, 2.5, 3.5), y = c(0.5, 1.5, 2.5, 3.5)),
                                 mask_raster = r, n_rep = 0L), "integer >= 1")
  expect_error(fastnulls:::csr_morans_i_cpp(c(0L, 5L, 2L), c(0L, 1L), c(1, 1), 2.0, matrix(1:4, 2L, 2L)), "Invalid CSR")
  expect_error(fastnulls:::msr_draw_from_basis_cpp(matrix(1:4, 4L, 1L), matrix(0.5, 4L, 2L), c(1.0), 1L, 0L, 0L, FALSE, 1L, 1L), "evals")

  r12 <- terra::rast(nrows = 12, ncols = 12, xmin = 0, xmax = 12, ymin = 0, ymax = 12, crs = "EPSG:32634")
  xy12 <- terra::xyFromCell(r12, seq_len(terra::ncell(r12)))
  r_smooth <- terra::setValues(r12, as.numeric(scale(xy12[, 1] + xy12[, 2])))
  set.seed(123)
  r_noise  <- terra::setValues(r12, stats::rnorm(terra::ncell(r12)))
  m_smooth <- null_msr(r_smooth, engine = "lanczos_mem", k_max = 120L, min_var_explained = 0.90,
                       return_basis = TRUE, seed = 1L)
  m_fresh  <- suppressWarnings(null_msr(r_noise, engine = "lanczos_mem", k_max = 120L, min_var_explained = 0.90,
                                        return_basis = TRUE, seed = 1L))
  m_cached <- suppressWarnings(null_msr(r_noise, engine = "lanczos_mem", k_max = 120L, min_var_explained = 0.90,
                                        basis = m_smooth$basis, return_basis = TRUE, seed = 1L))
  expect_gt(ncol(m_cached$basis$single_basis$vectors), ncol(m_smooth$basis$single_basis$vectors))
  expect_equal(ncol(m_cached$basis$single_basis$vectors), ncol(m_fresh$basis$single_basis$vectors))
  expect_true(is.logical(m_smooth$diagnostics$lanczos_converged))
  expect_true(is.numeric(m_smooth$diagnostics$lanczos_tol))
  expect_true(is.integer(m_smooth$diagnostics$lanczos_restarts))
})

test_that("community null guards", {
  # random_hex center-to-center spacing
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:32634")
  set.seed(8207L)
  M <- matrix(stats::rbinom(36L * 4L, 1L, 0.4), nrow = 36L, ncol = 4L)
  colnames(M) <- paste0("sp", 1:4)
  stk <- terra::rast(lapply(seq_len(4L), function(j) terra::setValues(r, M[, j])))
  names(stk) <- colnames(M)
  expect_warning(
    rnd_small <- null_randomize(
      stk, method = "sim9", n_rep = 3L,
      site_groups = list(mode = "random_hex", cell_size = 500),
      burnin_trades = 100L, thin_trades = 20L, seed = 11L
    ),
    "0 effective trades"
  )
  expect_identical(rnd_small$diagnostics$effective_trades, 0)

  # mask/spatial_swap/quantize/name checks
  set.seed(8209L)
  M_num <- matrix(stats::runif(20L), nrow = 5L, ncol = 4L)
  M_cat <- matrix(sample(c("A", "B", "C"), 20L, replace = TRUE), nrow = 5L, ncol = 4L)
  M_bin <- matrix(c(1L, 0L, 1L, 0L, 1L, 0L, 1L, 0L, 1L, 0L,
                    1L, 1L, 0L, 0L, 1L, 0L, 0L, 1L, 1L, 0L), nrow = 5L, ncol = 4L)
  colnames(M_bin) <- paste0("sp", 1:4)
  mask_ok <- matrix(1L, nrow = 5L, ncol = 4L)
  expect_error(null_randomize(M_num, method = "binned_curveball", admissible_mask = mask_ok, n_rep = 2L), "admissible_mask")
  expect_error(null_randomize(M_cat, method = "categorical_curveball", admissible_mask = mask_ok, n_rep = 2L), "admissible_mask")
  expect_error(null_randomize(M_cat, method = "categorical_swap",  admissible_mask = mask_ok, n_rep = 2L), "admissible_mask")
  expect_error(null_randomize(M_num, method = "strata_shuffle", admissible_mask = mask_ok, n_rep = 2L), "admissible_mask")
  expect_error(null_randomize(M_num, method = "binned_curveball", spatial_swap = TRUE, n_rep = 2L), "spatial_swap")

  r2 <- terra::rast(nrows = 2, ncols = 3, xmin = 0, xmax = 3000, ymin = 0, ymax = 2000, crs = "EPSG:32634")
  stk2 <- terra::rast(lapply(1:3, function(j) terra::setValues(r2, c(1, 0, 1, 0, 1, 0))))
  expect_error(
    null_randomize(stk2, method = "sim9", spatial_swap = TRUE, site_groups = c(1L, 1L, 1L, 2L, 2L, 2L), n_rep = 2L),
    "cannot be combined"
  )
  M_inf <- M_num; M_inf[1L, 1L] <- Inf
  expect_error(null_randomize(M_inf, method = "binned_curveball", n_rep = 2L), "Inf")
  M_eps <- matrix(1.0 + rep(c(0.0, 2.22e-16), 6L), nrow = 4L, ncol = 3L)
  expect_s3_class(null_randomize(M_eps, method = "binned_curveball", n_strata = 4L, n_rep = 2L, burnin_trades = 10L, thin_trades = 5L),
                  "null_randomize")
  expect_error(null_pam(M_bin, method = "sim9", admissible_mask = matrix(1L, nrow = 5L, ncol = 6L), n_rep = 2L), "dimensions must match")
  expect_warning(null_cooccurrence(M_bin, method = "env_constrained", prob_mat = matrix(0.5, 5L, 4L), n_rep = 3L, seed = 1L), "no column names")

  # H05: null_community_test callback alignment & error capture
  i <- 0L
  f_swap <- function(z) { i <<- i + 1L; if (i == 1L) c(richness = 1, occupancy = 9) else c(occupancy = 9, richness = 1) }
  nt <- null_community_test(diag(2L), f_swap, method = "sim2", n_rep = 5L, seed = 1L)
  expect_equal(nt$summary$null_mean[nt$summary$statistic == "richness"], 1.0)
  expect_equal(nt$summary$null_mean[nt$summary$statistic == "occupancy"], 9.0)
  j <- 0L
  f_bad <- function(z) { j <<- j + 1L; if (j == 1L) c(a = 1, b = 2) else c(a = 1, c = 2) }
  expect_error(null_community_test(diag(2L), f_bad, method = "sim2", n_rep = 3L, seed = 1L), "statistic names changed")
  k <- 0L
  f_err <- function(z) { k <<- k + 1L; if (k == 1L) c(s1 = sum(z)) else if (k == 3L) stop("boom_draw_2") else c(s1 = sum(z)) }
  expect_warning(nt_e <- null_community_test(diag(2L), f_err, method = "sim2", n_rep = 3L, seed = 1L), "boom_draw_2")
  expect_equal(nt_e$diagnostics$n_callback_errors, 1L)
  expect_identical(nt_e$diagnostics$callback_errors$rep, 2L)

  # H06/H07/H08/M08/M10/H10
  x <- diag(2L)
  colnames(x) <- c("species_a", "species_b")
  expect_error(null_cooccurrence(x, method = "env_constrained", prob_mat = 1 - x, admissible_mask = x, n_rep = 3L), "positive suitability|outside")
  r3 <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3000, ymin = 0, ymax = 3000, crs = "EPSG:32634")
  stk3 <- c(terra::setValues(r3, c(NA, 1, 1, 0, 0, 1, 0, 0, 0)), terra::setValues(r3, c(1, 0, 0, 1, 1, 0, 0, 1, 0)))
  names(stk3) <- c("a", "b")
  prob3 <- c(terra::setValues(r3, 0.6), terra::setValues(r3, 0.7)); names(prob3) <- names(stk3)
  expect_error(null_cooccurrence(stk3, method = "env_constrained", prob_mat = terra::shift(prob3, dx = 100000), n_rep = 3L), "geometry")
  co1 <- null_cooccurrence(stk3, method = "env_constrained", prob_mat = prob3, n_rep = 5L, seed = 7L)
  co2 <- null_cooccurrence(stk3, method = "env_constrained", prob_mat = prob3[[2:1]], n_rep = 5L, seed = 7L)
  expect_identical(co1$null_dist, co2$null_dist)
  expect_error(fastnulls:::.fnull_calibrate_bernoulli_col(c(1, 1, 0.5), 1, sp_name = "spA"), "attainable range")
  expect_error(fastnulls:::.fnull_calibrate_bernoulli_col(c(0, 0, 0.5), 2, sp_name = "spB"), "attainable range")
  expect_equal(sum(fastnulls:::.fnull_calibrate_bernoulli_col(c(1, 0, 0.4, 0.6), 2, sp_name = "spC")), 2.0, tolerance = 1e-8)
  co_ra2 <- null_cooccurrence(stk3, method = "env_constrained", prob_mat = prob3, weight_scheme = "ct_ra2", n_rep = 3L, seed = 7L)
  expect_identical(co_ra2$metadata$ct_ra2_order, "relativize_then_set_observed_1")

  m <- matrix(c(1L, 0L, 0L, 1L, 1L, 0L, 0L, 1L), 4L, 2L)
  co_s1 <- null_cooccurrence(m, method = "sim9", n_rep = 1L, burnin_trades = 10L, thin_trades = 5L, seed = 1L)
  expect_true(all(is.na(co_s1$summary$null_sd)))
  pm_s1 <- null_pam(m, method = "sim2", n_rep = 1L, seed = 1L)
  non_inv <- pm_s1$summary[pm_s1$summary$status != "invariant_by_design", ]
  expect_true(all(is.na(non_inv$null_sd)))
  expect_error(null_randomize(diag(2L), method = "sim2", n_rep = 0L), "integer >= 1")
  expect_error(null_community_test(diag(2L), sum, method = "sim2", n_rep = 0L), "integer >= 1")
  expect_error(null_cooccurrence(diag(2L), method = "sim2", n_rep = 0L), "integer >= 1")
  expect_error(null_pam(diag(2L), method = "sim2", n_rep = 0L), "integer >= 1")
  expect_error(fastnulls:::cooc_env_constrained_cpp(diag(2L), matrix(0.5, 2L, 2L), 9L, 2L, FALSE, 1L, 1L), "sampler_code")
  expect_error(fastnulls:::biodiv_randomize_binary_cpp(diag(2L), 99L, 1L, matrix(0L, 0L, 0L), FALSE, 0L, integer(), numeric(), numeric(), 1, 1, list(), 10L, 5L, 1L, 1L, 1L), "method_code")
})
