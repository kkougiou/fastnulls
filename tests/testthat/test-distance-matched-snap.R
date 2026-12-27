test_that("fauxcurrence snaps and deduplicates coordinate pools on the chosen distance scale", {
  pool <- data.frame(x = c(1, 0, 3, 5, 7, 9), y = c(40, 40.9, 41, 42, 43, 46))
  observed <- rbind(data.frame(x = c(0, 0), y = c(40, 40)), pool[3:5, ])
  spherical <- null_distance_matched(observed, bg_coords = pool, dedup_cells = TRUE,
                                 is_lonlat = TRUE, max_iter = 1L)
  planar <- null_distance_matched(observed, bg_coords = pool, dedup_cells = TRUE,
                              is_lonlat = FALSE, max_iter = 1L)

  expect_identical(spherical$provenance$observed_pool_rows[[1L]], c(1L, 3L, 4L, 5L))
  expect_identical(planar$provenance$observed_pool_rows[[1L]], c(2L, 3L, 4L, 5L))
  expect_identical(spherical$provenance$n_obs_used, 4L)
  expect_identical(spherical$diagnostics$binned_divergence, spherical$diagnostics$kl_final)
  expect_identical(spherical$diagnostics$divergence_final, spherical$diagnostics$kl_final)
  expect_true(spherical$diagnostics$stopped_by %in% c("max_iter", "zero_init"))
})
