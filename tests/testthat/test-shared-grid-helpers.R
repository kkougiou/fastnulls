# Equality tests for copied helpers in fastnulls vs source packages
# Test-only ::: is permitted here; zero ::: in R/.

test_that("fastnulls copied helpers match fastbiodiv and fastesm source copies identically", {
  skip_if_not_installed("fastbiodiv")
  skip_if_not_installed("fastesm")

  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6000, ymin = 0, ymax = 6000, crs = "EPSG:3035")
  terra::values(r) <- seq_len(36L)
  gm_fn <- fastnulls:::.fnull_grid_metrics(r, valid_cells = seq_len(36L), compute_area = TRUE)
  gm_fb <- fastbiodiv:::.fb_grid_metrics(r, valid_cells = seq_len(36L), compute_area = TRUE)
  expect_identical(gm_fn, gm_fb)

  # Static, random_grid, and random_hex site_groups parity
  for (sg in list(
    NULL,
    rep(1:3, each = 12L),
    list(mode = "random_grid", cell_size = 2000),
    list(mode = "random_hex", n_tiles = 6L)
  )) {
    out_fn <- fastnulls:::.fnull_prepare_site_groups(sg, n_cells = 36L, occ_rows = seq_len(36L),
                                                     r_tmpl = r, valid_cells = seq_len(36L))
    out_fb <- fastbiodiv:::.fb_prepare_site_groups(sg, n_cells = 36L, occ_rows = seq_len(36L),
                                                   r_tmpl = r, valid_cells = seq_len(36L))
    expect_identical(out_fn, out_fb)
  }

  # Scalar integer validator, digest_hex, and with_seed parity
  expect_identical(
    fastnulls:::.fnull_validate_int_scalar(5, "x", 1L),
    fastesm:::.fesm_validate_int_scalar(5, "x", 1L)
  )
  expect_identical(
    fastnulls:::.fnull_digest_hex(list(a = 1:5, b = "test")),
    fastesm:::.fesm_digest_hex(list(a = 1:5, b = "test"))
  )
  expect_identical(
    fastnulls:::.fnull_with_seed(99L, stats::runif(5L)),
    fastesm:::.fesm_with_seed(99L, stats::runif(5L))
  )
})
