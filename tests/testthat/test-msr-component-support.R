test_that("exact component modes can change global Moran's I", {
  grid <- terra::rast(nrows = 1L, ncols = 7L, xmin = 0, xmax = 7000,
                      ymin = 0, ymax = 1000, crs = "EPSG:3035")
  observed <- c(2, -1, 2, -1, -1, -1)
  terra::values(grid) <- c(observed[1:3], NA, observed[4:6])
  names(grid) <- "climate"

  moran_on_paths <- function(values) {
    centred <- values - mean(values)
    edge_products <- centred[c(1L, 2L, 4L, 5L)] * centred[c(2L, 3L, 5L, 6L)]
    (length(values) / 8) * 2 * sum(edge_products) / sum(centred^2)
  }
  expect_equal(moran_on_paths(observed), -0.25)
  expect_equal(moran_on_paths(c(0, 3, 0, -1, -1, -1)), 0.25)

  result <- null_msr(grid, n_rep = 12L, graph = "rook", engine = "exact_mem",
                     disconnected = "within_component", seed = 41L, return_raster = FALSE)
  diagnostics <- result$diagnostics
  expect_equal(unname(diagnostics$obs_moran), -0.25)
  expect_equal(as.numeric(diagnostics$null_moran_by_rep),
               vapply(result$replicates, moran_on_paths, 0.0), tolerance = 1e-12)
  expect_true(any(abs(diagnostics$null_moran_by_rep - 0.25) < 1e-12))
  expect_true(all(diagnostics$component_guarantees$exact_centred_moran))
  expect_true(all(diagnostics$component_guarantees$exact_covariance))
  expect_false("exact_per_predictor_morans_I" %in% result$provenance$preserved)
})

test_that("a nearly complete grid is still masked for spectral guarantees", {
  grid <- terra::rast(nrows = 1L, ncols = 1200L, xmin = 0, xmax = 1200000,
                      ymin = 0, ymax = 1000, crs = "EPSG:3035")
  values <- sin(seq_len(1200L))
  values[600L] <- NA_real_
  terra::values(grid) <- values
  expect_warning(
    result <- null_msr(grid, engine = "dct_spectral", graph = "rook", return_raster = FALSE),
    "masked grid"
  )
  expect_gt(result$diagnostics$fill_fraction, 0.999)
  expect_false(result$diagnostics$is_complete_rect)
  expect_false("neumann_dct_spectrum_full_rectangle" %in% result$provenance$preserved)
})
