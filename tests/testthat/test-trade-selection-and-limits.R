# Trade selection, numerical bounds and thread limits

test_that("static tile selection is weighted by choose(|g|, 2) rather than uniform", {
  # Group 1 has 20 rows (choose(20, 2) = 190 pairs); Group 2 has 2 rows (choose(2, 2) = 1 pair).
  # Every row in both groups has checkerboard pairs with other rows in its group.
  # Under choose(|g|, 2) weighting, Group 1 should receive ~190/191 of trade attempts, so with
  # 40 trades on a fresh draw, Group 1 mixes heavily while Group 2 rarely swaps.
  g1 <- matrix(0L, nrow = 20L, ncol = 4L)
  g1[1:10, 1:2] <- 1L
  g1[11:20, 3:4] <- 1L
  g2 <- matrix(c(1L, 0L, 1L, 0L,
                 0L, 1L, 0L, 1L), nrow = 2L, ncol = 4L, byrow = TRUE)
  M <- rbind(g1, g2)
  grp <- c(rep(1L, 20L), rep(2L, 2L))

  # Run 60 independent single-burnin chains of 20 trades (so P(g2 never touched in 20 trades)
  # is (190/191)^20 ~= 0.90 under choose(|g|,2) vs (1/2)^20 ~= 1e-6 under uniform weighting!)
  g2_changed <- 0L
  g1_changed <- 0L
  for (s in seq_len(60L)) {
    res <- null_randomize(M, method = "sim9", n_rep = 1L, site_groups = grp,
                          burnin_trades = 20L, thin_trades = 1L, seed = 5000L + s)
    mat <- res$matrices[[1L]]
    if (!identical(unname(mat[21:22, ]), unname(g2))) g2_changed <- g2_changed + 1L
    if (!identical(unname(mat[1:20, ]),  unname(g1))) g1_changed <- g1_changed + 1L
  }
  expect_equal(g1_changed, 60L)
  # Under uniform group choice g2_changed would be ~30 (half the chains swap parity in 10 attempts);
  # under choose(|g|,2) expected g2_changed is ~60 * (1 - (190/191)^20) * 0.5 ~= 3 (well below 15).
  expect_lt(g2_changed, 15L)
})

test_that("3x3 Latin square unfreezes under categorical and binned Curveball, and 16-category cycle mixes", {
  L3 <- matrix(c(
    1L, 2L, 3L,
    2L, 3L, 1L,
    3L, 1L, 2L
  ), nrow = 3L, ncol = 3L, byrow = TRUE)

  # swapcat remains pure 2x2 and frozen on L3
  r_sw <- null_randomize(L3, method = "categorical_swap", n_rep = 4L, burnin_trades = 200L, thin_trades = 40L, seed = 601L)
  expect_equal(r_sw$diagnostics$effective_trades, 0)
  expect_equal(r_sw$diagnostics$frozen_cell_fraction, 1.0)

  # curvecat now mixes L3 via 3-row/cycle moves while preserving exact row & column multisets
  r_cc <- null_randomize(L3, method = "categorical_curveball", n_rep = 8L, burnin_trades = 200L, thin_trades = 40L, seed = 602L)
  expect_gt(r_cc$diagnostics$effective_trades, 0)
  expect_lt(r_cc$diagnostics$frozen_cell_fraction, 1.0)
  expect_true(any(vapply(r_cc$matrices, function(m) !identical(m, L3), logical(1L))))
  for (m in r_cc$matrices) {
    for (i in 1:3) expect_identical(sort(m[i, ]), 1:3)
    for (j in 1:3) expect_identical(sort(m[, j]), 1:3)
  }

  # Continuous quantize (n_strata = 3, fixed = "cell") on a Latin-square-structured matrix mixes too!
  L3_num <- matrix(as.numeric(L3), nrow = 3L, ncol = 3L)
  r_q3 <- null_randomize(L3_num, method = "binned_curveball", n_strata = 3L, fixed = "cell",
                         n_rep = 6L, burnin_trades = 200L, thin_trades = 40L, seed = 603L)
  expect_gt(r_q3$diagnostics$effective_trades, 0)
  expect_lt(r_q3$diagnostics$frozen_cell_fraction, 1.0)
  expect_equal(sort(as.numeric(r_q3$matrices[[1L]])), sort(as.numeric(L3_num)), tolerance = 1e-12)

  # 16-category single-cycle 2x16 matrix (plen = 16 > old hard cap 8) MUST mix under curvecat!
  K <- 16L
  C16 <- rbind(seq_len(K), c(seq.int(2L, K), 1L))
  r_c16 <- null_randomize(C16, method = "categorical_curveball", n_rep = 5L, burnin_trades = 120L, thin_trades = 30L, seed = 604L)
  expect_gt(r_c16$diagnostics$effective_trades, 0)
  expect_lt(r_c16$diagnostics$frozen_cell_fraction, 1.0)
  for (m in r_c16$matrices) {
    expect_identical(sort(m[1L, ]), seq_len(K))
    expect_identical(sort(m[2L, ]), seq_len(K))
    for (j in seq_len(K)) expect_identical(sort(m[, j]), sort(C16[, j]))
  }
})

test_that("odd-significand 1-ULP pair in n_strata = 2 binned Curveball does not collapse", {
  eps <- .Machine$double.eps
  a <- 1.0 + eps        # odd significand
  b <- 1.0 + 2.0 * eps  # 1 ULP above a: 0.5*(a+b) rounds to b in IEEE-754!
  M_ulp <- matrix(c(
    a, b, a, b,
    b, a, b, a,
    a, a, b, b,
    b, b, a, a
  ), nrow = 4L, ncol = 4L, byrow = TRUE)

  rq <- null_randomize(M_ulp, method = "binned_curveball", n_strata = 2L, fixed = "cell",
                       n_rep = 6L, burnin_trades = 120L, thin_trades = 30L, seed = 701L)
  expect_gt(rq$diagnostics$effective_trades, 0)
  expect_true(any(vapply(rq$matrices, function(m) !identical(m, M_ulp), logical(1L))))
  for (m in rq$matrices) {
    expect_identical(sort(as.numeric(m)), sort(as.numeric(M_ulp)))
  }
})

test_that("ingress bounds, finiteness, and fbm double padding-budget guards", {
  # fbm padding-budget overflow check uses double arithmetic and rejects cleanly
  r8 <- terra::rast(nrows = 8, ncols = 8, xmin = 0, xmax = 800, ymin = 0, ymax = 800, crs = "EPSG:32634")
  terra::values(r8) <- seq_len(64L)
  expect_error(
    null_landscape(r8, type = "fbm", max_pad_cells = 16, n_rep = 1L),
    "max_pad_cells"
  )

  # Direct C++ ingress guards across modules
  expect_error(
    fastnulls:::nlmr_simulate_spectral_cpp(
      4L, 4L, 4L, 4L,
      list(matrix(c(1.0, NA_real_, rep(1.0, 14L)), 4L, 4L)),
      matrix(1.0, 1L, 1L), 1L, 1L, 1L
    ),
    "finite"
  )
  expect_error(
    fastnulls:::nlmr_simulate_spectral_cpp(
      4L, 4L, 4L, 4L,
      list(matrix(1.0, 4L, 4L)),
      matrix(1.0, 1L, 1L), 1L, 1L, 0L
    ),
    "thread"
  )
  expect_error(
    fastnulls:::nlmr_voronoi_mosaic_cpp(4L, 4L, 1.0, 1.0, 2L, 1L, 1L, 1L, 0L),
    "thread"
  )
  expect_error(
    fastnulls:::nlmr_empirical_variogram_cpp(c(0, NaN, 2, 3), c(0, 1, 2, 3), c(1, 2, 3, 4), 10.0, 5L, 100L, FALSE),
    "finite"
  )
  expect_error(
    fastnulls:::msr_draw_from_basis_cpp(matrix(c(1, Inf, 2, 3), 4L, 1L), matrix(0.5, 4L, 1L), 1.0,
                                        1L, 0L, 0L, FALSE, 1L, 1L),
    "finite"
  )
  expect_error(
    fastnulls:::msr_spectral_grid_cpp(matrix(c(1, NaN, 2, 3), 4L, 1L), 1:4, 2L, 2L, 1L, 0L, FALSE, 1L, 1L),
    "finite"
  )
  expect_error(
    fastnulls:::fauxcurrence_sim_cpp(c(0, 1, 2, 3), c(0, 1, 2, 3), rep(1L, 4L),
                                     c(0, 1, 2, 3, 4), c(0, 1, 2, 3, 4),
                                     1L, 0L, 0L, 0L, 0L,
                                     1L, 5L, 5L, 10L, NaN, FALSE, 0.5, FALSE, 6371008.8, 1L, 1L),
    "kl_tol"
  )
  expect_error(
    fastnulls:::cooc_env_constrained_cpp(diag(2L), matrix(0.5, 2L, 2L), 0L, 1L, FALSE, 1L, 0L),
    "n_threads"
  )
})

test_that("CRAN thread limiter caps at <= 2L under _R_CHECK_LIMIT_CORES_", {
  old_limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  old_not_cran <- Sys.getenv("NOT_CRAN", unset = NA_character_)
  on.exit({
    if (is.na(old_limit)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_limit)
    if (is.na(old_not_cran)) Sys.unsetenv("NOT_CRAN") else Sys.setenv("NOT_CRAN" = old_not_cran)
  }, add = TRUE)

  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
  Sys.unsetenv("NOT_CRAN")
  expect_identical(fastnulls:::.fnull_resolve_threads(8L), 2L)
  expect_identical(fastnulls:::.fnull_resolve_threads(1L), 1L)

  Sys.setenv("NOT_CRAN" = "true")
  expect_identical(fastnulls:::.fnull_resolve_threads(8L), 8L)
})

test_that("multi-thread draws are reproducible outside CRAN", {
  skip_on_cran()
  set.seed(810)
  M <- matrix(stats::rbinom(80L, 1L, 0.45), nrow = 10L, ncol = 8L)
  r1 <- null_randomize(M, method = "sim9", n_rep = 8L, burnin_trades = 80L, thin_trades = 20L,
                       seed = 811L, n_threads = 1L)
  r4 <- null_randomize(M, method = "sim9", n_rep = 8L, burnin_trades = 80L, thin_trades = 20L,
                       seed = 811L, n_threads = 4L)
  expect_identical(r1$matrices, r4$matrices)
})
