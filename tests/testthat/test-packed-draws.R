packed_fixture <- function(matrix, eligibility = NULL) {
  stride <- ceiling(ncol(matrix) / 64) * 8L
  pack <- function(value) {
    result <- raw(nrow(value) * stride)
    positions <- which(value != 0L, arr.ind = TRUE)
    for (index in seq_len(nrow(positions))) {
      site <- positions[index, 1L]
      column <- positions[index, 2L] - 1L
      byte <- (site - 1L) * stride + column %/% 8L + 1L
      result[byte] <- as.raw(bitwOr(as.integer(result[byte]), bitwShiftL(1L, column %% 8L)))
    }
    result
  }
  structure(list(
    bits_raw = pack(matrix), n_sites = nrow(matrix), n_species = ncol(matrix),
    n_words = as.integer(stride / 8L), site_names = rownames(matrix),
    species_names = colnames(matrix), layout = "cell_major_u64_le",
    eligible_bits_raw = if (is.null(eligibility)) NULL else pack(eligibility)
  ), class = "esmverse_bitmat_v1")
}

test_that("packed simulations keep the dense seed order and strict tail bits", {
  set.seed(491L)
  for (species in c(1L, 63L, 64L, 65L)) {
    observed <- matrix(as.integer(stats::runif(8L * species) < 0.3), nrow = 8L)
    colnames(observed) <- paste0("taxon", seq_len(species))
    eligibility <- matrix(1L, nrow(observed), ncol(observed), dimnames = dimnames(observed))
    eligibility[which(observed == 0L)[1L]] <- 0L
    packed <- packed_fixture(observed, eligibility)
    for (method in c(paste0("sim", 1:9), "curveball")) {
      dense <- suppressWarnings(null_randomize(observed, method, n_rep = 3L,
                                              admissible_mask = eligibility, seed = 59L))
      packed_draws <- suppressWarnings(null_randomize(
        packed, method, n_rep = 3L, output = "bitpacked", seed = 59L, n_threads = 2L
      ))
      expect_identical(packed_draws$diagnostics, dense$diagnostics)
      for (draw in seq_along(dense$matrices)) {
        expect_identical(packed_draws$matrices[[draw]]$bits_raw,
                         packed_fixture(dense$matrices[[draw]])$bits_raw)
        expect_identical(packed_draws$matrices[[draw]]$eligible_bits_raw, packed$eligible_bits_raw)
      }
    }
    if (species %% 64L != 0L) {
      last_byte_of_first_row <- 8L * packed$n_words
      packed$bits_raw[last_byte_of_first_row] <- as.raw(128L)
      expect_error(null_randomize(packed, n_rep = 1L), "padding bits")
    }
  }
})

test_that("packed disk draws, co-occurrence, PAM and callback statistics agree", {
  observed <- matrix(c(1L, 0L, 1L, 0L, 1L,
                       1L, 1L, 0L, 0L, 1L,
                       0L, 1L, 0L, 1L, 1L,
                       0L, 0L, 0L, 0L, 0L), ncol = 4L)
  colnames(observed) <- letters[1:4]
  packed <- packed_fixture(observed)
  in_memory <- null_randomize(packed, n_rep = 5L, output = "bitpacked", seed = 92L)
  disk <- null_randomize(packed, n_rep = 5L, output = "bitpacked", seed = 92L,
                         disk_directory = tempdir())
  expect_identical(lapply(disk$matrices, null_read_bitmat), in_memory$matrices)
  expect_identical(disk$diagnostics, in_memory$diagnostics)

  dense_cooc <- null_cooccurrence(observed, n_rep = 5L, pairwise = TRUE, seed = 92L)
  packed_cooc <- null_cooccurrence(packed, n_rep = 5L, pairwise = TRUE, seed = 92L)
  expect_identical(packed_cooc$summary, dense_cooc$summary)
  expect_identical(packed_cooc$null_dist, dense_cooc$null_dist)
  dense_pam <- null_pam(observed, n_rep = 5L, seed = 92L)
  packed_pam <- null_pam(packed, n_rep = 5L, seed = 92L)
  expect_identical(packed_pam$summary, dense_pam$summary)
  expect_identical(packed_pam$null_global, dense_pam$null_global)
  test <- null_community_test(packed, function(draw) c(raw_bytes = length(draw$bits_raw)),
                              n_rep = 5L, seed = 92L)
  expect_equal(test$null_dist$raw_bytes, rep(length(packed$bits_raw), 5L))
})

test_that("indexed neighbours keep Curveball draws and packed dispersal support", {
  # Shuffled input, holes, a disconnected site and the 64/65 boundary.
  cells <- c(9L, 3L, 1L, 2L, 49L, 16L, 8L, 10L)
  r <- (cells - 1L) %/% 7L
  c0 <- (cells - 1L) %% 7L
  x <- matrix(as.integer(seq_len(8L * 65L) %% 5L == 1L), 8L)
  x[5L, ] <- 0L
  x[5L, 65L] <- 1L
  packed <- packed_fixture(x)
  packed$grid_meta <- list(nrow = 7L, ncol = 7L, ext = c(0, 7, 0, 7),
                           crs = "EPSG:3035", valid_cells = cells)
  nb <- lapply(seq_along(r), function(i) {
    which(abs(r - r[i]) <= 1L & abs(c0 - c0[i]) <= 1L & seq_along(r) != i) - 1L
  })
  old <- fastnulls:::biodiv_randomize_binary_cpp(
    packed, 9L, 4L, NULL, FALSE, 4L, integer(), numeric(), numeric(),
    1, 1, nb, 100L, 20L, 2L, 22L, 1L, TRUE
  )
  new <- null_randomize(packed, "sim9", n_rep = 4L, spatial_swap = TRUE,
                        spatial_radius_cells = 1L, burnin_trades = 100L,
                        thin_trades = 20L, n_chains = 2L, seed = 22L,
                        n_threads = 1L, output = "bitpacked")
  expect_identical(lapply(new$matrices, function(m) m$bits_raw), old$matrices)
  expect_equal(new$diagnostics$effective_trades, old$effective_trades)
  expected <- x
  for (i in seq_along(nb)) {
    expected[i, ] <- as.integer(colSums(x[c(i, nb[[i]] + 1L), , drop = FALSE]) > 0L)
  }
  expect_identical(fastnulls:::fnull_bitmat_dispersal_mask_cpp(packed, r, c0, 1L),
                   packed_fixture(expected)$bits_raw)
})
