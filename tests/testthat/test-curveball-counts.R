test_that("binary Curveball counts ones on the effective matrix and preserves margins", {
  set.seed(1701)
  group <- rep(1:2, each = 50)
  sparse <- matrix(rbinom(4000, 1, .12), 100)
  sparse[, 1] <- 1L
  dense <- matrix(rbinom(4000, 1, .75), 100)
  dense[, 1] <- 1L
  for (m in list(sparse, dense)) {
    n <- sum(m)
    result <- null_randomize(m, method = "curveball", n_rep = 9L, site_groups = group)
    meta <- attr(result, "esmverse_meta")
    expect_equal(meta$burnin_trades, max(10000, 5*n))
    expect_equal(meta$thin_trades, max(100, ceiling(n/2)))
    expect_equal(meta$n_chains, 4)
    expect_equal(result$metadata$n_ones, n)
    expect_equal(result$diagnostics$attempted_trades, 4*meta$burnin_trades + 5*meta$thin_trades)
    direct <- null_randomize(m, "sim9", 9L, site_groups = group, burnin_trades = max(10000, 5*n),
                             thin_trades = max(100, ceiling(n/2)))
    expect_identical(result$matrices, direct$matrices)
    for (z in result$matrices) {
      expect_equal(unname(rowSums(z)), rowSums(m))
      expect_equal(unname(rowsum(z, group)), unname(rowsum(m, group)))
    }
  }
  expect_error(.fnull_curveball_controls(5e8, NULL, NULL), "representable")
  expect_equal(.fnull_curveball_controls(429, NULL, NULL)$thin, 215)
  manual <- null_randomize(sparse, "sim9", 5L, burnin_trades = 25L, thin_trades = 3L)
  expect_equal(manual$diagnostics$attempted_trades, 103)
  expect_true(is.na(attr(null_randomize(sparse, "sim2", 3L), "esmverse_meta")$thin_trades))
  empty <- cbind(sparse, 0)
  expect_equal(attr(null_pam(empty, method = "sim9", n_rep = 5L), "esmverse_meta")$thin_trades,
               ceiling(sum(sparse)/2))
  expect_equal(attr(null_cooccurrence(empty, method = "sim9", n_rep = 5L),
                    "esmverse_meta")$burnin_trades, 10000)
})