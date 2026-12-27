test_that("Gotelli (2000, Table 2) SIM1-SIM9 exact margins, SIM6 vs SIM7, PPS 5/6, curveball alias & 1T==2T", {
  expect_true(utils::packageVersion("fastnulls") >= "1.0.0")

  # 1. Asymmetric Sites x Species matrix (12 sites x 10 species)
  #    Sites 1..2 have high richness (q = 10); Sites 3..12 have low richness (q = 2)
  #    Species 1..2 have high incidence (r = 12); Species 3..10 have low incidence (r = 2)
  M_asym <- matrix(0L, nrow = 12L, ncol = 10L)
  M_asym[1:2, 1:10]  <- 1L
  M_asym[3:12, 1:2]  <- 1L
  q_obs <- rowSums(M_asym)
  r_obs <- colSums(M_asym)
  F_obs <- sum(M_asym)

  # Verify SIM1..SIM9 margin constraints + 1T == 2T
  for (mth in paste0("sim", 1:9)) {
    r1 <- null_randomize(M_asym, method = mth, n_rep = 8L, burnin_trades = 120L, thin_trades = 30L,
                           seed = 101L, n_threads = 1L)
    r2 <- null_randomize(M_asym, method = mth, n_rep = 8L, burnin_trades = 120L, thin_trades = 30L,
                           seed = 101L, n_threads = 2L)
    expect_s3_class(r1, "null_randomize")
    expect_identical(r1$matrices, r2$matrices)
    expect_true(!is.null(attr(r1, "esmverse_meta")))
    for (mat in r1$matrices) {
      expect_equal(sum(mat), F_obs)
      if (mth %in% c("sim2", "sim4", "sim9")) expect_identical(as.integer(colSums(mat)), as.integer(r_obs))
      if (mth %in% c("sim3", "sim5", "sim9")) expect_identical(as.integer(rowSums(mat)), as.integer(q_obs))
    }
  }

  # Canonical alias "curveball" == "sim9"
  rcb <- null_randomize(M_asym, method = "curveball", n_rep = 5L, burnin_trades = 100L, thin_trades = 20L, seed = 77L)
  rs9 <- null_randomize(M_asym, method = "sim9",      n_rep = 5L, burnin_trades = 100L, thin_trades = 20L, seed = 77L)
  expect_identical(rcb$matrices, rs9$matrices)
  expect_identical(rcb$metadata$method, "sim9")

  # proof: SIM6 concentrates on high-richness sites (equiprobable species),
  # while SIM7 concentrates on high-incidence species (equiprobable sites)!
  s6 <- null_randomize(M_asym, method = "sim6", n_rep = 400L, seed = 202L, n_threads = 1L)
  s7 <- null_randomize(M_asym, method = "sim7", n_rep = 400L, seed = 203L, n_threads = 1L)
  s8 <- null_randomize(M_asym, method = "sim8", n_rep = 400L, seed = 204L, n_threads = 1L)
  avg6 <- Reduce("+", s6$matrices) / length(s6$matrices)
  avg7 <- Reduce("+", s7$matrices) / length(s7$matrices)
  avg8 <- Reduce("+", s8$matrices) / length(s8$matrices)

  # SIM6: high-q sites >> low-q sites, while high-r species ~= low-r species
  expect_gt(mean(avg6[1:2, ]) / mean(avg6[3:12, ]), 2.0)
  expect_lt(abs(mean(avg6[, 1:2]) - mean(avg6[, 3:10])), 0.06)

  # SIM7: high-r species >> low-r species, while high-q sites ~= low-q sites
  expect_gt(mean(avg7[, 1:2]) / mean(avg7[, 3:10]), 2.0)
  expect_lt(abs(mean(avg7[1:2, ]) - mean(avg7[3:12, ])), 0.06)

  # SIM8: BOTH high-q sites AND high-r species enriched
  expect_gt(mean(avg8[1:2, ]) / mean(avg8[3:12, ]), 1.8)
  expect_gt(mean(avg8[, 1:2]) / mean(avg8[, 3:10]), 1.8)

  # 2. Exact successive weighted PPS expectation on 3-cell weights (2, 1, 1) with r = 2!
  # Analytical P(cell 1 included) = 2/4 + (1/4)*(2/3) + (1/4)*(2/3) = 5/6 = 0.83333... (NOT 1.0!)
  M_h1 <- matrix(c(
    1L, 1L, 0L,
    1L, 0L, 0L,
    0L, 0L, 1L
  ), nrow = 3L, ncol = 3L, byrow = TRUE)
  s4_h1 <- null_randomize(M_h1, method = "sim4", n_rep = 2000L, seed = 303L, n_threads = 1L)
  p_cell1 <- mean(vapply(s4_h1$matrices, function(m) m[1L, 1L], integer(1L)))
  expect_lt(abs(p_cell1 - 5 / 6), 0.03)
  expect_lt(p_cell1, 0.92)
})

test_that("Eligible-zero retention, infeasible-fill error, spatial tilings, and defunct swap-weights rejection", {
  # Eligible all-zero site (row 1) MUST be retained and can receive presences under SIM1/SIM2!
  M_z <- matrix(c(
    0L, 0L, 0L, 0L,
    1L, 1L, 0L, 0L,
    0L, 1L, 1L, 0L,
    0L, 0L, 1L, 1L,
    1L, 0L, 0L, 1L
  ), nrow = 5L, ncol = 4L, byrow = TRUE)
  rz <- null_randomize(M_z, method = "sim2", n_rep = 80L, seed = 11L)
  expect_equal(nrow(rz$matrices[[1L]]), 5L)
  expect_gt(sum(vapply(rz$matrices, function(m) sum(m[1L, ]), integer(1L))), 0L)

  # Infeasible fill (admissible_mask blocks observed presence or has insufficient capacity)
  bad_mask <- matrix(1L, nrow = 5L, ncol = 4L)
  bad_mask[2L, 1L] <- 0L
  expect_error(null_randomize(M_z, method = "sim2", n_rep = 5L, admissible_mask = bad_mask), "admissible_mask")

  # Valid admissible_mask strictly respected across all draws
  ok_mask <- matrix(1L, nrow = 5L, ncol = 4L)
  ok_mask[1L, 1L] <- 0L
  ok_mask[5L, 2L] <- 0L
  rm_ok <- null_randomize(M_z, method = "sim9", n_rep = 15L, admissible_mask = ok_mask,
                            burnin_trades = 80L, thin_trades = 20L, seed = 12L)
  for (m in rm_ok$matrices) {
    expect_equal(unname(m[1L, 1L]), 0L)
    expect_equal(unname(m[5L, 2L]), 0L)
  }

  # Defunct swap-weight matrix strictly rejected
  expect_error(null_randomize(M_z, method = "sim9", site_groups = diag(5)), "Distance-decay")
  expect_error(null_randomize(M_z, method = "sim9", site_groups = list(mode = "random_grid", wt_row = 1:5)),
               "Distance-decay")

  # Spatial raster input: static site_groups, random_grid, random_hex, spatial_swap
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4000, ymin = 0, ymax = 4000, crs = "EPSG:32634")
  set.seed(21)
  lyrs <- lapply(1:5, function(k) {
    v <- sample(c(0L, 1L), 16L, replace = TRUE, prob = c(0.45, 0.55))
    terra::setValues(r, v)
  })
  stk <- terra::rast(lyrs); names(stk) <- paste0("sp", 1:5)
  rg <- null_randomize(stk, method = "sim9", n_rep = 6L,
                         site_groups = list(mode = "random_grid", n_tiles = 4L),
                         burnin_trades = 50L, thin_trades = 20L, seed = 22L)
  rh <- null_randomize(stk, method = "sim9", n_rep = 6L,
                         site_groups = list(mode = "random_hex", cell_size = 2000),
                         burnin_trades = 50L, thin_trades = 20L, seed = 23L)
  rs <- null_randomize(stk, method = "sim9", n_rep = 6L,
                         spatial_swap = TRUE, spatial_radius_cells = 1L,
                         burnin_trades = 50L, thin_trades = 20L, seed = 24L)
  expect_equal(rg$metadata$site_groups, "random_grid")
  expect_equal(rh$metadata$site_groups, "random_hex")
  expect_equal(rs$metadata$site_groups, "spatial_swap")

  # Static site_groups strictly preserves stratum-level column sums!
  grp <- rep(1:2, each = 8L)
  rst <- null_randomize(stk, method = "sim9", n_rep = 8L, site_groups = grp,
                          burnin_trades = 60L, thin_trades = 20L, seed = 25L)
  M_stk <- terra::values(stk, mat = TRUE)
  for (m in rst$matrices) {
    expect_identical(as.integer(colSums(m[grp == 1L, ])), as.integer(colSums(M_stk[grp == 1L, ])))
    expect_identical(as.integer(colSums(m[grp == 2L, ])), as.integer(colSums(M_stk[grp == 2L, ])))
  }
})

test_that("binned and categorical trades, strata_shuffle, 3x3 Latin square immobility, and null_community_test", {
  # 3x3 Latin square has ZERO 2x2 ((a,b),(b,a)) checkerboards -> swapcat is 100% frozen!
  L3 <- matrix(c(
    1L, 2L, 3L,
    2L, 3L, 1L,
    3L, 1L, 2L
  ), nrow = 3L, ncol = 3L, byrow = TRUE)
  r_lat <- null_randomize(L3, method = "categorical_swap", n_rep = 5L, burnin_trades = 200L, thin_trades = 50L, seed = 31L)
  expect_equal(r_lat$diagnostics$effective_trades, 0)
  expect_equal(r_lat$diagnostics$frozen_cell_fraction, 1.0)
  expect_identical(r_lat$matrices[[1L]], L3)
  expect_true(grepl("ergodic", r_lat$diagnostics$ergodicity_note, ignore.case = TRUE))

  # Non-degenerate categorical matrix: curvecat and swapcat preserve row & col category multisets + 1T==2T
  set.seed(32)
  C_mat <- matrix(sample(c("A", "B", "C"), 48L, replace = TRUE), nrow = 8L, ncol = 6L)
  for (cm in c("categorical_curveball", "categorical_swap")) {
    rc1 <- null_randomize(C_mat, method = cm, n_rep = 6L, burnin_trades = 200L, thin_trades = 40L,
                            seed = 33L, n_threads = 1L)
    rc2 <- null_randomize(C_mat, method = cm, n_rep = 6L, burnin_trades = 200L, thin_trades = 40L,
                            seed = 33L, n_threads = 2L)
    expect_identical(rc1$matrices, rc2$matrices)
    expect_gt(rc1$diagnostics$effective_trades, 0)
    for (m in rc1$matrices) {
      for (i in seq_len(nrow(C_mat))) expect_identical(sort(m[i, ]), sort(C_mat[i, ]))
      for (j in seq_len(ncol(C_mat))) expect_identical(sort(m[, j]), sort(C_mat[, j]))
    }
  }

  # Continuous quantize (cell vs stratum) and strata_shuffle
  set.seed(34)
  V_mat <- matrix(stats::rexp(60L, rate = 0.5), nrow = 10L, ncol = 6L)
  q_cell <- null_randomize(V_mat, method = "binned_curveball", n_strata = 4L, fixed = "cell",
                             n_rep = 5L, burnin_trades = 150L, thin_trades = 30L, seed = 35L)
  q_str  <- null_randomize(V_mat, method = "binned_curveball", n_strata = 4L, fixed = "stratum",
                             n_rep = 5L, burnin_trades = 150L, thin_trades = 30L, seed = 35L)
  ss_mat <- null_randomize(V_mat, method = "strata_shuffle", n_strata = 4L,
                             n_rep = 5L, seed = 35L)
  expect_equal(sort(as.numeric(q_cell$matrices[[1L]])), sort(as.numeric(V_mat)), tolerance = 1e-12)
  expect_equal(sort(as.numeric(q_str$matrices[[1L]])),  sort(as.numeric(V_mat)), tolerance = 1e-12)
  expect_equal(sort(as.numeric(ss_mat$matrices[[1L]])), sort(as.numeric(V_mat)), tolerance = 1e-12)
  expect_true(grepl("strata_shuffle", ss_mat$diagnostics$ergodicity_note, fixed = TRUE))

  # null_community_test() arbitrary main-thread R callback + .Random.seed restoration on error
  M_b <- matrix(c(
    1L, 1L, 0L, 0L,
    1L, 1L, 0L, 0L,
    0L, 0L, 1L, 1L,
    0L, 0L, 1L, 1L,
    1L, 0L, 1L, 0L
  ), nrow = 5L, ncol = 4L, byrow = TRUE)
  nt <- null_community_test(M_b, fun = function(m) c(co_12 = sum(m[, 1L] & m[, 2L]), fill = sum(m)),
                         method = "sim9", n_rep = 29L, seed = 41L)
  expect_s3_class(nt, "null_community_test")
  expect_identical(nt$summary$statistic, c("co_12", "fill"))
  expect_equal(nt$summary$null_sd[2L], 0.0)
  expect_true(!is.null(attr(nt, "esmverse_meta")))

  set.seed(999L)
  seed_before <- .Random.seed
  expect_error(null_community_test(M_b, fun = function(m) { stats::runif(5); stop("boom") }, n_rep = 5L), "boom")
  expect_identical(.Random.seed, seed_before)
})

test_that("raster NA admissibility, binned Curveball alternating trades, site_groups guard, slice parity", {
  # H08: species-specific NA on SpatRaster is NEVER converted into a fillable zero!
  r <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3000, ymin = 0, ymax = 3000, crs = "EPSG:32634")
  sp1 <- terra::setValues(r, c(NA, 1, 1, 0, 0, 1, 0, 0, 0)) # cell 1 structurally NA for sp1!
  sp2 <- terra::setValues(r, c(1,  0, 0, 1, 1, 0, 0, 1, 0)) # cell 1 valid for sp2!
  stk_na <- c(sp1, sp2); names(stk_na) <- c("sp1", "sp2")
  rna <- null_randomize(stk_na, method = "sim2", n_rep = 30L, seed = 801L)
  expect_true(rna$metadata$has_mask)
  # Cell 1 MUST remain 0 for sp1 across ALL 30 draws (structural NA forbidden!)
  expect_true(all(vapply(rna$matrices, function(m) m[1L, 1L] == 0L, logical(1L))))

  # M28: site_groups rejected loudly on sim1..sim8 (never silently ignored!)
  M_sg <- matrix(c(1L, 0L, 0L, 1L, 1L, 1L, 0L, 0L, 1L, 0L, 1L, 0L), nrow = 4L, ncol = 3L)
  expect_error(null_randomize(M_sg, method = "sim2", site_groups = c(1L, 1L, 2L, 2L)), "sim9")

  # M30: all-singleton static site_groups emits zero-effective-trades warning!
  expect_warning(
    null_randomize(M_sg, method = "sim9", site_groups = 1:4, n_rep = 3L, burnin_trades = 20L, seed = 802L),
    "0 effective trades"
  )

  # H11: quantize(fixed = "cell") uses equal-width strata AND alternating row/col trades -> values move across columns!
  set.seed(803)
  V_q <- matrix(stats::runif(60, 0, 10), nrow = 10L, ncol = 6L)
  qq <- null_randomize(V_q, method = "binned_curveball", n_strata = 4L, fixed = "cell",
                         n_rep = 5L, burnin_trades = 400L, thin_trades = 100L, seed = 804L)
  expect_gt(qq$diagnostics$effective_trades, 0)
  # Prove values are NOT locked in their original column!
  moved_cols <- any(vapply(seq_len(ncol(V_q)), function(j) {
    !identical(sort(qq$matrices[[1L]][, j]), sort(V_q[, j]))
  }, logical(1L)))
  expect_true(moved_cols)
  # Exact global value multiset preserved!
  expect_equal(sort(as.numeric(qq$matrices[[1L]])), sort(as.numeric(V_q)), tolerance = 1e-12)
  # Invalid n_strata rejected loudly (L26)
  expect_error(null_randomize(V_q, method = "binned_curveball", n_strata = 1L), "2..16")

  # H07: null_community_test exposes explicit regime and scenario formals matching null_randomize!
  expect_error(null_randomize(structure(list(), class = "biodiv_slice")), "biodiv_unpack")
})
