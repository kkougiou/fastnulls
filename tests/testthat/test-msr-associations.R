test_that("a single randomised field is compared with the same tied reference on every draw", {
  xy <- expand.grid(x = 1:6, y = 1:4)
  x <- rep(c(0, 0, 1, 2, 1, 3), 4)
  y <- rep(c(-1, 1, -2, 3, 0, 0, 1, 2), 3)
  stopifnot(identical(formals(null_msr)$n_rep, 1L))
  expect_identical(formals(null_msr_test)$n_rep, 499L)
  result <- null_msr_test(x, y, xy, graph = "inv_dist", max_dist = 1.01, n_rep = 999L, seed = 41L)
  simulated <- null_msr(matrix(y, ncol = 1), coords = xy, n_rep = 999L, seed = 41L,
                        engine = "exact_mem", graph = "inv_dist", max_dist = 1.01)
  observed <- cor(rank(x), rank(y))
  scores <- vapply(simulated$replicates, function(v) cor(rank(x), rank(v[, 1])), numeric(1))
  expect_equal(result$observed, observed)
  expect_equal(result$p_raw, (1 + sum(abs(scores) >= abs(observed))) / 1000)
  expect_equal(result$n_complete, 999)
  expect_equal(result$moran_i_obs, unname(simulated$diagnostics$obs_moran))
  expect_equal(result$moran_i_surr_q025, unname(quantile(simulated$diagnostics$null_moran_by_rep, .025)))
  expect_true(result$moran_i_reproduced)
  expect_type(result$multi_scale_moran_pass, "logical")
  expect_equal(result$mean_surrogate_self_cor,
               mean(vapply(simulated$replicates, function(v) cor(rank(y), rank(v[, 1])), numeric(1))))
  joint <- null_msr(cbind(x - 1, y), coords = xy, n_rep = 9L, seed = 41L,
                    engine = "exact_mem", graph = "inv_dist", max_dist = 1.01)
  expect_equal(vapply(joint$replicates, function(z) cor(z[, 1], z[, 2]), numeric(1)),
               rep(cor(x, y), 9))
  expect_gt(stats::sd(scores), .01)
})

test_that("failures stay in planned BH families and part-whole tests remain separate", {
  xy <- expand.grid(x = 1:6, y = 1:5)
  set.seed(164)
  x <- rnorm(30)
  x[8] <- NA
  fields <- cbind(one = rnorm(30), two = rnorm(30), bad = 1, three = rnorm(30), part = rnorm(30))
  groups <- c("a", "a", "a", "b", "b")
  expect_warning(out <- null_msr_test(x, fields, xy, groups = groups, graph = "inv_dist", max_dist = 1.01,
                                      part_whole = c(FALSE, FALSE, FALSE, FALSE, TRUE),
                                      method = "pearson", n_rep = 49L), "part-whole")
  expect_equal(out$n_valid, rep(29, 5))
  expect_equal(out$global_planned, c(4,4,4,4,1))
  expect_equal(out$group_planned, c(3,3,3,1,1))
  expect_equal(out$p_bh_global[1:4], p.adjust(out$p_raw[1:4], "BH", n = 4))
  expect_equal(out$p_bh_group[1:3], p.adjust(out$p_raw[1:3], "BH", n = 3))
  expect_equal(out$p_bh_group[4:5], out$p_raw[4:5])
  expect_match(out$failure[3], "constant")
  expect_true(all(is.na(out[3, c("p_raw","p_bh_global","p_bh_group")])))
  expect_true(is.na(.fnull_msr_tail(.5, c(-.5, NA, .4), 3L)))
  expect_true(is.na(.fnull_msr_tail(.5, c(-.5, .4), 3L)))
  expect_equal(.fnull_msr_tail(.5, c(-.5, .5, .4), 3L), .75)
  expect_error(null_msr_test(x, fields, xy, groups = "a"), "groups")
})

test_that("a narrow within-island null warns and reports diagnostics at both graph lags", {
  xy <- expand.grid(x = c(1:4, 9:12), y = 1:5)
  set.seed(161)
  field <- ifelse(xy$x < 5, -10, 10) + rnorm(nrow(xy), sd = .1)
  alerts <- character()
  out <- withCallingHandlers(
    null_msr_test(rnorm(nrow(xy)), field, xy, graph = "inv_dist", max_dist = 1.01,
                  disconnected = "within_component", n_rep = 99L),
    warning = function(w) {
      alerts <<- c(alerts, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_equal(length(alerts), 2)
  expect_true(any(grepl("Component means", alerts)))
  expect_true(any(grepl("self-correlation", alerts)))
  expect_equal(out$n_components, 2L)
  expect_gt(out$mean_surrogate_self_cor, .50)
  expect_false(out$diagnostic_pass)
  expect_true(is.finite(out$moran_i_lag2_obs))
  expect_equal(out$multi_scale_moran_pass, out$moran_i_reproduced && out$moran_i_lag2_reproduced)
})