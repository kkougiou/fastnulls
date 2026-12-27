##============================================================================##
## Monte Carlo tails and reproducibility ----
##============================================================================##

test_that("inclusive Monte Carlo tails retain exact ties in either unit", {
  # The first cell is occupied in seven of the 19 seeded draws. Negation swaps the tails.
  expected <- c(0, 0, 1, 0, 1, 1, 1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0)
  for (scale in c(1, 1e-14)) {
    replay <- null_community_test(
      diag(3),
      function(m) scale * m[1, 1],
      method = "sim2",
      n_rep = 19L,
      seed = 123L,
      alternative = "greater"
    )
    expect_identical(replay$null_dist[[1]], scale * expected)
    expect_identical(sum(replay$null_dist[[1]] >= replay$observed), 7L)
    expect_identical(replay$summary$p_value, 8 / 20)

    # A missing callback value excludes only its own draw and statistic.
    statistic <- function(m) {
      value <- scale * unname(m[1, 1])
      c(positive = value, negative = -value, partial = if (value == 0) NA_real_ else value)
    }
    tails <- list(greater = c(0.4, 1, 1), less = c(1, 0.4, 1), two.sided = c(0.8, 0.8, 1))
    for (alternative in names(tails)) {
      result <- null_community_test(
        diag(3),
        statistic,
        method = "sim2",
        n_rep = 19L,
        seed = 123L,
        alternative = alternative
      )
      expect_identical(result$summary$n_valid, c(19L, 19L, 7L))
      expect_identical(result$summary$p_greater, tails$greater)
      expect_identical(result$summary$p_less, tails$less)
      expect_identical(result$summary$p_value, tails[[alternative]])
    }
  }
})

test_that("the OpenMP query neither creates nor advances the caller's RNG state", {
  # Restore the session even when an expectation fails.
  previous <- get0(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit(
    {
      if (!is.null(previous)) {
        assign(".Random.seed", previous, .GlobalEnv)
      } else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  if (!is.null(previous)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }
  enabled <- fastnulls_has_openmp()
  absent <- !exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  set.seed(42L)
  before <- serialize(.GlobalEnv$.Random.seed, NULL)
  repeat_query <- fastnulls_has_openmp()
  after <- serialize(.GlobalEnv$.Random.seed, NULL)
  expect_true(absent)
  expect_identical(after, before)
  expect_identical(repeat_query, enabled)
})

##============================================================================##

##============================================================================##
## Community support, masks and degenerate margins ----
##============================================================================##

test_that("dense habitat masks respect the identity and order of each named axis", {
  x <- diag(3)
  dimnames(x) <- list(c("a", "b", "c"), c("sp 1", "sp +", "sp 3"))
  allowed <- x == 1
  allowed[1, 2] <- NA
  draw <- function(mask) {
    null_randomize(x, method = "sim2", admissible_mask = mask, n_rep = 1L)$matrices[[1]]
  }
  expect_identical(draw(allowed), (x > 0) * 1L)
  expect_identical(draw(unname(allowed)), draw(allowed))

  # A different order, a foreign label or a duplicate makes the habitat bounds ambiguous.
  for (axis in 1:2) {
    labels <- dimnames(x)[[axis]]
    for (values in list(rev(labels), c("other", labels[-1]), rep("a", 3), c("", "b", "c"))) {
      bad <- allowed
      dimnames(bad)[[axis]] <- values
      expect_error(draw(bad), "admissible_mask.*(site|species)")
    }
  }
  for (value in list(Inf, -Inf, 2, -1, 0.5, "1")) {
    bad <- allowed
    bad[1, 2] <- value
    expect_error(draw(bad), "admissible_mask.*(binary|logical)")
  }
  allowed[1, 1] <- NA
  expect_error(draw(allowed), "admissible_mask")
  expect_error(null_pam(x, admissible_mask = allowed[3:1, ]), "admissible_mask.*site")
  expect_error(null_cooccurrence(x, admissible_mask = allowed[, 3:1]), "admissible_mask.*species")
})

test_that("positive finite entries define presence on the same eligible support", {
  grid <- terra::rast(
    nrows = 2,
    ncols = 3,
    nlyrs = 2,
    xmin = 0,
    xmax = 3000,
    ymin = 0,
    ymax = 2000,
    crs = "EPSG:3035"
  )
  values <- cbind(one = c(-1, 0, 0.25, 2, 1, 0), two = c(0, 1, 0, 1, 0, 0))
  names(grid) <- colnames(values)
  terra::values(grid) <- values
  parse_input <- fastnulls:::.fnull_as_site_species_matrix
  expected <- (values > 0) * 1L
  expect_identical(parse_input(values)$mat, expected)
  expect_identical(parse_input(grid)$mat, expected)
  for (value in c(Inf, -Inf)) {
    broken <- values
    broken[1, ] <- value
    expect_error(null_randomize(broken), "Inf")
    expect_error(null_randomize(terra::setValues(grid, broken)), "Inf")
  }

  # Missing raster layers restrict support. Missing matrix cells need an explicit mask.
  values[1, 1] <- NA
  values[6, ] <- NaN
  expect_error(null_randomize(values), "NA entries")
  masked <- terra::setValues(grid, values)
  parsed <- parse_input(masked)
  expect_equal(parsed$valid_cells, 1:5)
  expect_identical(parsed$admissible_from_na[1, 1], c(one = 0L))
  draws <- null_randomize(masked, "sim2", n_rep = 5L)$matrices
  expect_true(all(vapply(draws, function(m) m[1, 1] == 0L, logical(1))))
  expect_error(null_randomize(terra::setValues(grid, NA_real_)), "no finite cells")
  expect_error(null_randomize(matrix(NA_real_, 3, 2)), "NA entries")
  expect_error(null_randomize(matrix(NaN)), "NA entries")
})

test_that("empty dimensions fail before naming and fixed margins stay fixed", {
  for (empty in list(matrix(0, 3, 0), matrix(0, 0, 3), data.frame())) {
    expect_error(null_randomize(empty), "at least one site and one species")
  }
  # One row, one column, saturated and nested matrices offer no legal trade.
  nested <- rbind(c(1L, 1L, 1L), c(1L, 1L, 0L), c(1L, 0L, 0L))
  for (x in list(
    matrix(1L),
    nested[1, , drop = FALSE],
    nested[, 1, drop = FALSE],
    matrix(0L, 3, 2),
    matrix(1L, 3, 2),
    nested
  )) {
    fit <- null_randomize(x, n_rep = 1L, burnin_trades = 10L)
    expect_identical(unname(fit$matrices[[1]]), unname(x))
    expect_equal(fit$diagnostics$effective_trades, 0)
  }
  expect_warning(
    null_randomize(matrix(1L, 3, 2), n_rep = 1L, site_groups = rep(1L, 3), burnin_trades = 10L),
    "0 effective trades"
  )
  # A single cell is also a valid raster for a binary fixed-incidence draw.
  cell <- terra::rast(
    nrows = 1,
    ncols = 1,
    xmin = 0,
    xmax = 10,
    ymin = 0,
    ymax = 10,
    crs = "EPSG:3035"
  )
  draw <- null_randomize(terra::setValues(cell, 1), "sim2", n_rep = 1L)
  expect_identical(unname(draw$matrices[[1]]), matrix(1L))
  expect_error(null_randomize(matrix(1), "categorical_swap"), "2 distinct")
})

##============================================================================##

##============================================================================##
## Spatial support and coordinate units ----
##============================================================================##

test_that("spherical neighbours across the antimeridian differ from planar neighbours", {
  # The first occurrence is 0.2 degrees from the first site across the date line.
  pool <- data.frame(x = c(-179.9, 178, -178, -176.7, -175.1, -173.6), y = rep(-17, 6))
  observed <- rbind(data.frame(x = 179.9, y = -17), pool[3:5, ])
  snapped <- function(lonlat) {
    fit <- null_distance_matched(
      observed,
      bg_coords = pool,
      is_lonlat = lonlat,
      dedup_cells = TRUE,
      max_iter = 2L
    )
    fit$provenance$observed_pool_rows[[1]]
  }
  expect_identical(snapped(TRUE), c(1L, 3L, 4L, 5L))
  expect_identical(snapped(FALSE), c(2L, 3L, 4L, 5L))
  expect_error(
    null_distance_matched(observed[1:2, ], bg_coords = pool, is_lonlat = TRUE),
    "fewer than 4 usable occurrences"
  )

  # The kNN graph should be invariant to expressing western longitudes east of 180.
  coords <- rbind(observed[1, ], pool)
  graph <- function(points) {
    result <- null_msr(
      matrix(seq_len(nrow(points)), ncol = 1),
      coords = points,
      graph = "knn",
      knn_k = 2L,
      is_lonlat = TRUE,
      engine = "exact_mem",
      return_basis = TRUE
    )
    result$basis$graph
  }
  original <- graph(coords)
  expect_true(1L %in% original$col_idx[seq_len(original$row_ptr[2])])
  coords$x <- coords$x %% 360
  expect_identical(graph(coords)$col_idx, original$col_idx)
})

test_that("landscape and PAM draws retain disconnected cells and geographic units", {
  projected <- terra::rast(
    nrows = 3,
    ncols = 5,
    xmin = 0,
    xmax = 5000,
    ymin = 0,
    ymax = 3000,
    crs = "EPSG:3035"
  )
  southern <- terra::rast(
    nrows = 3,
    ncols = 5,
    xmin = -76,
    xmax = -71,
    ymin = -24,
    ymax = -21,
    crs = "EPSG:4326"
  )
  across_date_line <- terra::rast(
    nrows = 3,
    ncols = 5,
    xmin = 178,
    xmax = 182,
    ymin = -19,
    ymax = -16,
    crs = "EPSG:4326"
  )
  # The central column separates two islands, with two occurrences per species.
  values <- matrix(0, 15, 2)
  values[c(1, 6), 1] <- 1
  values[c(10, 15), 2] <- 1
  values[c(3, 8, 13), ] <- NA
  for (grid in list(projected, southern, across_date_line)) {
    stack <- terra::setValues(c(grid, grid), values)
    names(stack) <- c("one", "two")
    pam <- null_pam(
      stack,
      method = "dispersal_constrained",
      dispersal_radius_cells = 1L,
      n_rep = 3L
    )
    expect_equal(unname(pam$diversity_field$incidence), c(2, 2))
    expect_equal(pam$metadata$n_sites, 12)
    expect_error(
      null_cooccurrence(stack, method = "env_constrained", prob_mat = terra::shift(stack, dx = 1)),
      "geometry"
    )
  }
  # A different CRS cannot define the same habitat bounds even with identical coordinates.
  template <- terra::setValues(c(projected, projected), values)
  probabilities <- terra::rast(template)
  terra::crs(probabilities) <- "EPSG:32634"
  terra::values(probabilities) <- values
  expect_error(
    null_cooccurrence(template, method = "env_constrained", prob_mat = probabilities),
    "geometry"
  )
  for (grid in list(projected, southern)) {
    surface <- terra::setValues(grid, values[, 1] - 0.5)
    fit <- null_landscape(surface, type = "grf", range = 500, return_diagnostics = TRUE)
    unit <- if (terra::is.lonlat(grid)) "metres_geodesic_midlat" else "crs_units"
    expect_identical(fit$provenance$distance_unit, unit)
    expect_identical(is.na(terra::values(fit$rasters[[1]], mat = FALSE)), is.na(values[, 1]))
    msr <- null_msr(
      surface,
      graph = "rook",
      engine = "exact_mem",
      disconnected = "within_component",
      return_raster = FALSE
    )
    expect_length(msr$replicates[[1]], 12)
  }
  expect_error(null_landscape(terra::setValues(across_date_line, 1)), "antimeridian.*projected")
  expect_error(null_landscape(terra::setValues(projected, NA_real_)), "fewer than 4")
  for (size in list(c(1, 1), c(1, 4), c(4, 1))) {
    tiny <- terra::rast(nrows = size[1], ncols = size[2], crs = "EPSG:3035")
    expect_error(null_landscape(terra::setValues(tiny, 1)), "at least 2x2")
  }
})

##============================================================================##

##============================================================================##
## Packed draws, file integrity and thread invariance ----
##============================================================================##

test_that("sparse draws at word boundaries survive Unicode paths but reject broken payloads", {
  # Formatting with a decimal comma must not affect binary data or file names.
  previous <- options(OutDec = ",")
  on.exit(options(previous), add = TRUE)
  directory <- tempfile("space \u03b4\u03bf\u03ba\u03b9\u03bc\u03ae_nulls ")
  expect_true(dir.create(directory))
  sparse <- matrix(0L, 257, 129)
  sparse[cbind(c(1, 64, 128, 257), c(1, 64, 65, 129))] <- 1L
  simulate <- function(threads, path = NULL) {
    null_randomize(
      sparse,
      "sim2",
      n_rep = 3L,
      output = "bitpacked",
      disk_directory = path,
      n_threads = threads,
      seed = 52L
    )$matrices
  }
  memory <- simulate(1L)
  files <- simulate(2L, directory)
  expect_identical(lapply(files, null_read_bitmat), memory)
  expect_equal(unname(fastnulls:::.fnull_col_sums(memory[[1]])), colSums(sparse))

  # Flip an unused high bit in the last word, then truncate the same disposable draw.
  payload <- memory[[1]]$bits_raw
  payload[24] <- as.raw(128)
  writeBin(payload, files[[1]]$path)
  expect_error(null_read_bitmat(files[[1]]), "padding bits")
  writeBin(payload[-1], files[[1]]$path)
  expect_error(null_read_bitmat(files[[1]]), "file size")
})

test_that("categorical and quantitative draws use the same seed stream at one and two threads", {
  values <- matrix(rep(0:2, 4), nrow = 4)
  for (method in c(
    "categorical_swap",
    "categorical_curveball",
    "binned_curveball",
    "strata_shuffle"
  )) {
    draw <- function(threads) {
      null_randomize(
        values,
        method,
        n_rep = 4L,
        n_threads = threads,
        n_strata = 3L,
        burnin_trades = 20L,
        thin_trades = 4L,
        seed = 21L
      )$matrices
    }
    expect_identical(draw(1L), draw(2L))
  }
})

##============================================================================##
