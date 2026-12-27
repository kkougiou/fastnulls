test_that("fastesm 1.2.0 origin and fauxcurrence standalone parity", {
  expect_true(utils::packageVersion("fastnulls") >= "1.0.0")

  # Synthetic 25x25 planar grid
  r <- terra::rast(nrows = 25, ncols = 25, xmin = 0, xmax = 25000, ymin = 0, ymax = 25000,
                   crs = "EPSG:32634")
  terra::values(r) <- 1.0
  # Clumped rare endemic (n = 12)
  set.seed(42)
  obs <- data.frame(
    x = c(3000, 3800, 4200, 4600, 5100, 5500, 12000, 12400, 13000, 13600, 14100, 14500),
    y = c(4000, 4400, 4900, 5300, 4100, 5800, 15000, 15600, 16000, 15200, 16400, 16900)
  )

  # Osborne parity rejects non-KL or metropolis
  expect_error(
    null_distance_matched(obs, mask_raster = r, variant = "osborne", divergence = "jsd"),
    "variant = 'osborne'"
  )
  expect_error(
    null_distance_matched(obs, mask_raster = r, variant = "osborne", optimizer = "metropolis"),
    "variant = 'osborne'"
  )
  expect_error(
    null_distance_matched(obs[1:3, ], mask_raster = r),
    ">= 4"
  )

  # Osborne intra run (1T vs 2T bit-identical)
  fx1 <- null_distance_matched(obs, mask_raster = r, mode = "intra", variant = "osborne",
                              n_rep = 4L, max_iter = 4000L, patience = 1500L,
                              dedup_cells = TRUE, seed = 101L, n_threads = 1L)
  fx2 <- null_distance_matched(obs, mask_raster = r, mode = "intra", variant = "osborne",
                              n_rep = 4L, max_iter = 4000L, patience = 1500L,
                              dedup_cells = TRUE, seed = 101L, n_threads = 2L)
  expect_s3_class(fx1, "null_distance_matched")
  expect_identical(fx1$replicates, fx2$replicates)
  expect_identical(fx1$diagnostics, fx2$diagnostics)
  expect_true(all(fx1$diagnostics$kl_final <= fx1$diagnostics$kl_init))
  expect_true(stats::median(fx1$diagnostics$kl_final) < 0.25 * stats::median(fx1$diagnostics$kl_init))
  expect_true(is.finite(fx1$replicate_jaccard))
  expect_true(!is.null(attr(fx1, "esmverse_meta")))
  # dedup_cells = TRUE guarantees unique pool_row per replicate
  expect_true(all(vapply(fx1$replicates, function(df) !anyDuplicated(df$pool_row), logical(1))))

  # dedup_cells = FALSE accepts duplicate observed coordinates on same cell cleanly
  obs_dup <- rbind(obs[1:6, ], obs[1:2, ])
  fx_dup <- null_distance_matched(obs_dup, mask_raster = r, variant = "osborne",
                                 n_rep = 2L, max_iter = 2000L, dedup_cells = FALSE, seed = 7L)
  expect_equal(nrow(fx_dup$replicates[[1L]]), 8L)

  # Multi-species unequal abundance: inter & inter_sep
  ms_obs <- rbind(
    data.frame(species = "spA", x = obs$x[1:10], y = obs$y[1:10]),
    data.frame(species = "spB", x = obs$x[3:8] + 2000, y = obs$y[3:8] + 1000),
    data.frame(species = "spC", x = c(18000, 18800, 19400, 20100), y = c(6000, 6800, 7400, 8100))
  )
  fx_inter <- null_distance_matched(ms_obs, mask_raster = r, mode = "inter", variant = "osborne",
                                   n_rep = 2L, max_iter = 4000L, patience = 1500L, seed = 11L)
  expect_equal(as.integer(table(fx_inter$replicates[[1L]]$species)[c("spA", "spB", "spC")]), c(10L, 6L, 4L))
  expect_true(all(fx_inter$diagnostics$kl_final < fx_inter$diagnostics$kl_init))

  fx_sep <- null_distance_matched(ms_obs, mask_raster = r, mode = "inter_sep", variant = "osborne",
                                 n_rep = 2L, max_iter = 4000L, patience = 1500L, seed = 12L)
  expect_true(all(fx_sep$diagnostics$kl_final < fx_sep$diagnostics$kl_init))

  # Small-n rare_endemic variant with JSD, Wasserstein, and Metropolis
  obs6 <- obs[1:6, ]
  fx_jsd <- null_distance_matched(obs6, mask_raster = r, variant = "rare_endemic",
                                 divergence = "jsd", optimizer = "metropolis",
                                 n_rep = 2L, max_iter = 3000L, patience = 1500L, seed = 21L)
  expect_true(all(is.finite(fx_jsd$diagnostics$kl_final)))
  fx_w1 <- null_distance_matched(obs6, mask_raster = r, variant = "rare_endemic",
                                divergence = "wasserstein", optimizer = "greedy",
                                n_rep = 2L, max_iter = 3000L, patience = 1500L, seed = 22L)
  expect_true(all(fx_w1$diagnostics$kl_final <= fx_w1$diagnostics$kl_init))

  # duplicate coordinate rows in bg_coords are canonicalised when dedup_cells = TRUE
  bg_unique <- expand.grid(x = seq(1000, 10000, by = 1000), y = seq(1000, 10000, by = 1000))
  bg_duped <- rbind(bg_unique, bg_unique, bg_unique)
  fx_bg <- null_distance_matched(obs6, bg_coords = bg_duped, variant = "osborne",
                                 n_rep = 4L, max_iter = 2000L, dedup_cells = TRUE, seed = 31L)
  expect_true(all(vapply(fx_bg$replicates, function(df) {
    !anyDuplicated(paste(df$x, df$y, sep = "_"))
  }, logical(1))))
  expect_true("binned_pairwise_distance_distribution" %in% fx_bg$provenance$preserved)
  expect_false("empirical_pairwise_distance_distribution" %in% fx_bg$provenance$preserved)
})
