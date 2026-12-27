.fnull_new_bitmat <- function(bits, sites, species, site_names, species_names,
                              grid_meta = NULL, eligibility = NULL) {
  structure(list(
    bits_raw = bits, n_sites = as.integer(sites), n_species = as.integer(species),
    n_words = as.integer(ceiling(species / 64)),
    site_names = site_names, species_names = species_names,
    layout = "cell_major_u64_le", grid_meta = grid_meta,
    eligible_bits_raw = eligibility
  ), class = "esmverse_bitmat_v1")
}

.fnull_validate_bitmat <- function(x) {
  fnull_validate_bitmat_cpp(x)
  axis_names <- list(x$site_names, x$species_names)
  axis_lengths <- c(x$n_sites, x$n_species)
  for (axis in seq_along(axis_names)) {
    labels <- axis_names[[axis]]
    if (!is.null(labels) && (!is.character(labels) || length(labels) != axis_lengths[axis] ||
        anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels))) {
      stop("Packed bit matrix labels must be unique and non-empty and match their axis.", call. = FALSE)
    }
  }
  grid <- x$grid_meta
  if (!is.null(grid)) {
    cells <- grid$valid_cells
    bounds <- grid$ext
    if (length(grid$nrow) != 1L || length(grid$ncol) != 1L ||
        !all(is.finite(c(grid$nrow, grid$ncol))) ||
        any(c(grid$nrow, grid$ncol) < 1 | c(grid$nrow, grid$ncol) %% 1 != 0) ||
        length(bounds) != 4L || !all(is.finite(bounds)) ||
        bounds[1L] >= bounds[2L] || bounds[3L] >= bounds[4L] ||
        length(grid$crs) != 1L || is.na(grid$crs) || !nzchar(grid$crs) ||
        length(cells) != x$n_sites || anyNA(cells) || anyDuplicated(cells) ||
        any(cells %% 1 != 0 | cells < 1 | cells > as.double(grid$nrow) * grid$ncol)) {
      stop("Packed bit matrix grid metadata must describe its exact distinct site cells.", call. = FALSE)
    }
  }
  invisible(x)
}

#' @export
dim.esmverse_bitmat_v1 <- function(x) c(x$n_sites, x$n_species)

#' @export
dimnames.esmverse_bitmat_v1 <- function(x) list(x$site_names, x$species_names)

.fnull_bitmat_subset <- function(x, columns) {
  if (!inherits(x, "esmverse_bitmat_v1")) return(x[, columns, drop = FALSE])
  if (identical(as.integer(columns), seq_len(x$n_species))) return(x)
  selected <- fnull_bitmat_subset_cpp(x, as.integer(columns))
  .fnull_new_bitmat(
    selected$bits_raw, x$n_sites, length(columns), x$site_names,
    x$species_names[columns], x$grid_meta,
    if (length(selected$eligible_bits_raw)) selected$eligible_bits_raw else NULL
  )
}

.fnull_col_sums <- function(x) {
  if (inherits(x, "esmverse_bitmat_v1")) {
    return(stats::setNames(as.numeric(fnull_bitmat_sums_cpp(x)$species), x$species_names))
  }
  colSums(x)
}

.fnull_row_sums <- function(x) {
  if (inherits(x, "esmverse_bitmat_v1")) {
    return(stats::setNames(as.numeric(fnull_bitmat_sums_cpp(x)$sites), x$site_names))
  }
  rowSums(x)
}

.fnull_admissible_mask <- function(mask, observed) {
  if (is.null(mask)) return(NULL)
  if (!identical(as.integer(dim(mask)), as.integer(dim(observed)))) {
    stop("`admissible_mask` dimensions must match Sites x Species dimensions of `x`.", call. = FALSE)
  }
  if (inherits(mask, "esmverse_bitmat_v1")) {
    .fnull_validate_bitmat(mask)
    for (axis in seq_len(2L)) {
      labels <- dimnames(mask)[[axis]]
      expected <- dimnames(observed)[[axis]]
      if (!is.null(labels) && !is.null(expected) && !identical(labels, expected)) {
        stop("Packed admissible mask axes must have the same ordering as `x`.", call. = FALSE)
      }
    }
    if (!is.null(mask$grid_meta) && inherits(observed, "esmverse_bitmat_v1") &&
        !identical(mask$grid_meta, observed$grid_meta)) {
      stop("Packed admissible mask grid must match `x`.", call. = FALSE)
    }
    return(mask)
  }
  mask <- as.matrix(mask)
  # A named bound belongs to a specific site or species, even if dimensions match.
  for (axis in seq_len(2L)) {
    labels <- dimnames(mask)[[axis]]
    if (is.null(labels)) next
    expected <- dimnames(observed)[[axis]]
    if (anyNA(labels) || any(!nzchar(trimws(labels))) || anyDuplicated(labels) ||
        !identical(labels, expected)) {
      domain <- c("site", "species")[[axis]]
      stop("`admissible_mask` ", domain, " labels must be unique and match `x` in order.",
           call. = FALSE)
    }
  }

  # Missing bounds forbid occupancy. Only an explicit one can allow a cell.
  if ((!is.logical(mask) && !is.numeric(mask)) ||
      any(!is.na(mask) & mask != 0 & mask != 1)) {
    stop("`admissible_mask` must contain logical or binary values (0, 1 or NA).", call. = FALSE)
  }
  matrix(as.integer(!is.na(mask) & mask == 1), nrow = nrow(observed), ncol = ncol(observed),
         dimnames = dimnames(mask))
}

.fnull_intersect_masks <- function(first, second) {
  if (is.null(first)) return(second)
  if (is.null(second)) return(first)
  if (inherits(first, "esmverse_bitmat_v1") || inherits(second, "esmverse_bitmat_v1")) {
    template <- if (inherits(first, "esmverse_bitmat_v1")) first else second
    template$bits_raw <- fnull_bitmat_intersect_cpp(first, second)
    template$eligible_bits_raw <- NULL
    return(template)
  }
  matrix(as.integer(first != 0L & second != 0L), nrow = nrow(first), ncol = ncol(first))
}

#' Read one disk-backed packed null draw
#'
#' @param x A reference returned in `$matrices` by `null_randomize()` with
#'   `output = "bitpacked"` and a `disk_directory`.
#' @return An `esmverse_bitmat_v1` record with a validated in-memory raw payload.
#' @export
null_read_bitmat <- function(x) {
  if (!inherits(x, "null_bitmat_file")) {
    stop("`x` must reference a disk-backed null draw.", call. = FALSE)
  }
  bytes <- 8 * as.double(x$n_sites) * x$n_words
  size <- file.size(x$path)
  if (!is.finite(bytes) || is.na(size) || size != bytes) {
    stop("Packed null draw has an unexpected file size.", call. = FALSE)
  }
  x$bits_raw <- readBin(x$path, "raw", n = bytes)
  x$path <- NULL
  class(x) <- "esmverse_bitmat_v1"
  .fnull_validate_bitmat(x)
  x
}
