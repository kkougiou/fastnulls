test_that("S3 plot() methods delegate cleanly to fastrelief 2.2.1 biodiv_plot_null()", {
  skip_if_not_installed("fastrelief")
  skip_if_not_installed("ggplot2")

  M <- matrix(
    c(1L, 0L, 1L, 0L, 1L,
      1L, 0L, 0L, 1L, 0L,
      0L, 1L, 1L, 0L, 1L,
      0L, 1L, 0L, 1L, 0L,
      1L, 1L, 0L, 0L, 1L),
    nrow = 5L, ncol = 5L, byrow = TRUE
  )

  co <- null_cooccurrence(
    M, method = "sim9", n_rep = 15L,
    burnin_trades = 40L, thin_trades = 10L, seed = 1L
  )
  p_co <- plot(co, metric = c("C_score", "togetherness"))
  expect_s3_class(p_co, "ggplot")
  expect_identical(attr(p_co, "esmverse_meta")$schema, "esmverse_meta_v1")
  expect_identical(attr(p_co, "esmverse_meta")$source_class, "null_cooccurrence")

  pm <- null_pam(
    M, method = "sim9", n_rep = 15L,
    burnin_trades = 40L, thin_trades = 10L, seed = 2L
  )
  p_pm <- plot(pm, metric = c("mean_dispersion_field", "schluter_V"))
  expect_s3_class(p_pm, "ggplot")
  expect_identical(attr(p_pm, "esmverse_meta")$source_class, "null_pam")

  ct <- null_community_test(
    M,
    fun = function(m) c("Richness SD" = stats::sd(rowSums(m))),
    method = "sim2", n_rep = 15L, seed = 3L
  )
  p_ct <- plot(ct)
  expect_s3_class(p_ct, "ggplot")
  expect_identical(attr(p_ct, "esmverse_meta")$source_class, "null_community_test")
})
