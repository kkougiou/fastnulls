test_that("the deflated REML basis does not retain systematic self-correlation", {
  xy <- expand.grid(x = 1:6, y = 1:5)
  field <- sin(xy$x / 3) + cos(xy$y / 2)
  draws <- 999L
  result <- null_msr_test(seq_along(field), field, xy, n_rep = draws, seed = 41L)
  expect_identical(result$graph, "reml_kernel")
  expect_equal(result$n_complete, draws)
  # A bounded correlation has SD at most one. Allow five Monte Carlo SEs.
  expect_lt(abs(result$mean_surrogate_self_cor), 5 / sqrt(draws))
})
