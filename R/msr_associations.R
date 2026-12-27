##============================================================================##
## 1. Cache coordinate-dependent decompositions independently of the response ----
##============================================================================##

.fnull_kernel_matrix <- function(distance, family, range) {
  kernel <- switch(family,
    exp = exp(-distance / range),
    matern15 = {
      z <- sqrt(3) * distance / range
      (1 + z) * exp(-z)
    },
    gauss = exp(-distance^2 / (2 * range^2))
  )
  diag(kernel) <- 1 + 1e-6
  kernel
}

.fnull_kernel_bank <- function(xy, cache) {
  xy <- unname(xy)
  # Reuse only an exact match, including coordinate order.
  for (entry in cache$msr_banks) {
    if (identical(entry$xy, xy)) return(entry)
  }
  distance <- as.matrix(stats::dist(xy))
  n <- nrow(xy)
  diameter <- max(distance)
  diag(distance) <- Inf
  step <- stats::median(apply(distance, 1L, min))
  diag(distance) <- 0
  if (!is.finite(diameter) || !is.finite(step) || step <= 0 || diameter <= step) {
    stop("Invalid domain diameter or nearest-neighbour distance.")
  }
  ends <- if (.5 * diameter <= .75 * step) c(.5 * step, diameter) else c(.75 * step, .5 * diameter)
  ranges <- exp(seq(log(ends[1]), log(ends[2]), length.out = 7L))
  bank <- new.env(parent = emptyenv())
  bank$xy <- xy
  bank$distance <- distance
  bank$step <- step
  bank$ring <- .fnull_annulus(distance, step)
  bank$grid <- expand.grid(range = ranges, family = c("exp", "matern15", "gauss"),
                           stringsAsFactors = FALSE)
  bank$fits <- vector("list", nrow(bank$grid))
  bank$models <- lapply(seq_len(nrow(bank$grid)), function(i) {
    k <- .fnull_kernel_matrix(distance, bank$grid$family[i], bank$grid$range[i])
    ev <- eigen(k, symmetric = TRUE)
    lambda <- pmax(ev$values, 1e-10)
    v1 <- colSums(ev$vectors)
    inv_q1 <- sum(v1^2 / lambda)
    list(v = ev$vectors, lambda = lambda, v1 = v1, inv_q1 = inv_q1,
         constant = sum(log(lambda)) + log(inv_q1))
  })
  # Evict older supports before retaining another large set of dense bases.
  old <- cache$msr_banks
  footprint <- function(b) 8 * nrow(b$xy)^2 * 80
  used <- footprint(bank)
  keep <- list(bank)
  for (item in old) {
    if (used + footprint(item) > 3 * 1024^3) break
    keep <- c(keep, list(item))
    used <- used + footprint(item)
  }
  cache$msr_banks <- keep
  bank
}

.fnull_select_kernel <- function(y, bank) {
  likelihood <- vapply(bank$models, function(k) {
    vy <- as.numeric(crossprod(k$v, y))
    mu <- sum(k$v1 * vy / k$lambda) / k$inv_q1
    quad <- sum((vy - mu * k$v1)^2 / k$lambda)
    if (!is.finite(quad) || quad <= 0) return(-Inf)
    -0.5 * ((length(y) - 1) * log(quad) + k$constant)
  }, numeric(1))
  if (!any(is.finite(likelihood))) stop("No finite REML score.")
  which.max(likelihood)
}

.fnull_deflated_basis <- function(bank, index) {
  if (!is.null(bank$fits[[index]])) return(bank$fits[[index]])
  family <- bank$grid$family[index]
  range <- bank$grid$range[index]
  k <- .fnull_kernel_matrix(bank$distance, family, range)
  n <- nrow(k)
  h <- diag(n) - matrix(1 / n, n, n)
  centred <- h %*% k %*% h
  ev <- eigen(.5 * (centred + t(centred)), symmetric = TRUE)
  constant <- which.max(abs(colSums(ev$vectors)))
  diag(k) <- 0
  # The graph contains precisely the positive off-diagonal weights.
  graph <- .fnull_binary_csr(k > 0)
  graph$w_val <- k[k > 0]
  graph$s0 <- sum(graph$w_val)
  graph$n_components <- graph$n_comp_raw <- 1L
  fit <- list(single_basis = list(vectors = ev$vectors[, -constant, drop = FALSE],
                                  values = ev$values[-constant]),
              graph = graph, family = family, range = range,
              fingerprint = .fnull_digest_hex(list("reml_kernel_v1", bank$xy, family, range)))
  bank$fits[[index]] <- fit
  fit
}

##============================================================================##
## 1. Inclusive two-sided tails and graph diagnostics ----
##============================================================================##

.fnull_msr_tail <- function(observed, draws, n_rep) {
  if (!is.finite(observed) || length(draws) != n_rep || any(!is.finite(draws))) return(NA_real_)
  (1 + sum(abs(draws) >= abs(observed))) / (1 + as.double(n_rep))
}

# Use a metric annulus even when the fitted graph spans the entire domain.
.fnull_annulus <- function(distance, step) {
  mask <- distance > 1.5 * step & distance <= 3 * step
  if (!any(mask)) return(NULL)
  .fnull_binary_csr(mask)
}

.fnull_binary_csr <- function(mask) {
  edges <- which(t(mask), arr.ind = TRUE)
  list(row_ptr = as.integer(c(0, cumsum(rowSums(mask)))),
       col_idx = as.integer(edges[, 1] - 1L), w_val = rep(1, nrow(edges)),
       s0 = as.double(nrow(edges)))
}

# The legacy finite-radius builder uses 1/d even for binary style. Refit a
# binary basis on the same edges only for an explicitly unweighted request.
.fnull_binary_basis <- function(basis) {
  g <- basis$graph
  n <- length(g$row_ptr) - 1L
  g$w_val <- rep(1, length(g$col_idx))
  g$s0 <- as.double(length(g$col_idx))
  basis$graph <- g
  if (!is.null(basis$single_basis)) {
    basis$single_basis <- msr_exact_basis_cpp(g$row_ptr, g$col_idx, g$w_val, n, g$s0)
  } else {
    mask <- matrix(FALSE, n, n)
    mask[cbind(rep(seq_len(n), diff(g$row_ptr)), g$col_idx + 1L)] <- TRUE
    basis$comp_bases <- lapply(basis$comp_bases, function(part) {
      if (is.null(part)) return(NULL)
      idx <- part$idx
      sub <- .fnull_binary_csr(mask[idx, idx, drop = FALSE])
      fit <- msr_exact_basis_cpp(sub$row_ptr, sub$col_idx, sub$w_val, length(idx), sub$s0)
      fit$idx <- idx
      fit
    })
  }
  basis
}

.fnull_msr_i <- function(graph, fields) {
  if (is.null(graph) || graph$s0 <= 0) return(rep(NA_real_, ncol(fields)))
  as.numeric(csr_morans_i_cpp(graph$row_ptr, graph$col_idx, graph$w_val,
                              graph$s0, fields, n_threads = 1L))
}

.fnull_msr_interval <- function(observed, values) {
  if (!is.finite(observed) || !all(is.finite(values))) return(list(lo = NA_real_, hi = NA_real_, pass = FALSE))
  interval <- stats::quantile(values, c(.025, .975), names = FALSE)
  # Exact spectral equality can differ by roundoff across LAPACK builds.
  tol <- 64 * .Machine$double.eps * max(1, abs(observed))
  list(lo = interval[1], hi = interval[2],
       pass = observed >= interval[1] - tol && observed <= interval[2] + tol)
}

##============================================================================##
## 2. Stream singleton draws using the same basis and replicate indices as null_msr ----
##============================================================================##

.fnull_msr_block <- function(y, basis, start, count, seed) {
  if (!is.null(basis$single_basis)) {
    parts <- list(basis$single_basis)
    parts[[1]]$idx <- seq_along(y)
    offsets <- 0L
  } else {
    parts <- Filter(Negate(is.null), basis$comp_bases)
    offsets <- 37L * as.integer(names(parts))
  }
  if (!length(parts)) stop("No randomisable component.")
  values <- matrix(y, nrow = length(y), ncol = count)
  for (i in seq_along(parts)) {
    part <- parts[[i]]
    block <- msr_draw_from_basis_cpp(
      X = matrix(y[part$idx], ncol = 1), V_K = part$vectors, evals = part$values,
      n_rep = count, msr_type = 0L, residual_mode = 0L, rank_remap = FALSE,
      seed = as.integer(seed + offsets[i]), n_threads = 1L, rep_start = start - 1L
    )$replicates
    if (length(block) != count || any(lengths(block) != length(part$idx))) stop("Incomplete MSR block.")
    values[part$idx, ] <- unlist(block, use.names = FALSE)
  }
  if (any(!is.finite(values))) stop("Non-finite MSR draw.")
  values
}

.fnull_msr_association <- function(x, y, coords, n_rep, method, graph, max_dist, seed,
                                   style, disconnected, kernel_cache) {
  keep <- is.finite(x) & is.finite(y) & is.finite(coords[, 1]) & is.finite(coords[, 2])
  x <- x[keep]
  y <- y[keep]
  xy <- coords[keep, , drop = FALSE]
  result <- data.frame(
    selected_kernel = NA_character_, selected_range = NA_real_,
    n_valid = length(y), max_dist = if (is.null(max_dist)) NA_real_ else max_dist,
    local_step = NA_real_, n_comp_raw = NA_integer_, n_components = NA_integer_, n_complete = 0L,
    observed = NA_real_, exceedances = NA_integer_, p_raw = NA_real_,
    moran_i_obs = NA_real_, moran_i_surr_q025 = NA_real_, moran_i_surr_q975 = NA_real_,
    moran_i_reproduced = NA, mean_surrogate_self_cor = NA_real_,
    moran_i_lag2_obs = NA_real_, moran_i_lag2_q025 = NA_real_, moran_i_lag2_q975 = NA_real_,
    moran_i_lag2_reproduced = NA, multi_scale_moran_pass = NA, diagnostic_pass = FALSE,
    failure = NA_character_, fingerprint = NA_character_
  )
  tryCatch({
    if (length(y) < 3L) stop("Insufficient common support.")
    if (stats::sd(x) <= 1e-15 || stats::sd(y) <= 1e-15) stop("A field is constant.")
    if (anyDuplicated(as.data.frame(xy))) stop("Repeated coordinates.")
    if (length(y) > 2000L) stop("Exact calibration route limited to 2000 sites.")
    storage.mode(y) <- "double"
    transform <- if (method == "spearman") function(z) rank(z, ties.method = "average") else identity
    rx <- transform(x)
    ry <- transform(y)
    result$observed <- stats::cor(rx, ry)
    if (graph == "reml_kernel") {
      bank <- .fnull_kernel_bank(xy, kernel_cache)
      basis <- .fnull_deflated_basis(bank, .fnull_select_kernel(y, bank))
      result$selected_kernel <- basis$family
      result$selected_range <- basis$range
      result$fingerprint <- basis$fingerprint
      result$local_step <- bank$step
      ring <- bank$ring
    } else {
      distance <- as.matrix(stats::dist(xy))
      if (graph == "inv_dist" && is.null(max_dist)) {
        max_dist <- max(distance) / 2
        if (!is.finite(max_dist) || max_dist <= 0) stop("Invalid domain diameter.")
        result$max_dist <- max_dist
      }
      diag(distance) <- Inf
      result$local_step <- stats::median(apply(distance, 1, min))
      pilot <- null_msr(matrix(y, ncol = 1), coords = xy, n_rep = 1L, engine = "exact_mem",
                        graph = graph, style = style, max_dist = max_dist, disconnected = disconnected,
                        seed = seed, n_threads = 1L, return_basis = TRUE, is_lonlat = FALSE)
      basis <- pilot$basis
      if (graph == "inv_dist" && style == "binary") basis <- .fnull_binary_basis(basis)
      ring <- .fnull_annulus(distance, result$local_step)
      result$fingerprint <- as.character(pilot$provenance$fingerprint)
    }
    g <- basis$graph
    result$n_comp_raw <- g$n_comp_raw
    if (g$n_components > 1L && disconnected == "within_component") {
      warning("Component means remain fixed under global correlation.", call. = FALSE)
    }
    result$n_components <- g$n_components
    comparisons <- cbind(rx, ry)
    result$moran_i_obs <- .fnull_msr_i(g, matrix(y))
    result$moran_i_lag2_obs <- .fnull_msr_i(ring, matrix(y))
    scores <- self <- local <- second <- rep(NA_real_, n_rep)
    for (start in seq.int(1L, n_rep, by = 32L)) {
      indices <- seq.int(start, min(n_rep, start + 31))
      values <- .fnull_msr_block(y, basis, start, length(indices), seed)
      local[indices] <- .fnull_msr_i(g, values)
      second[indices] <- .fnull_msr_i(ring, values)
      draws <- if (method == "spearman") {
        vapply(seq_along(indices), function(j) transform(values[, j]), numeric(length(y)))
      } else values
      if (any(colSums((draws - colMeans(draws)[col(draws)])^2) <= 1e-30)) stop("Constant surrogate.")
      correlations <- stats::cor(comparisons, draws)
      scores[indices] <- correlations[1, ]
      self[indices] <- correlations[2, ]
      result$n_complete <- max(indices)
    }
    if (!all(is.finite(c(scores, self, local)))) stop("Incomplete draw statistics.")
    first_band <- .fnull_msr_interval(result$moran_i_obs, local)
    second_band <- .fnull_msr_interval(result$moran_i_lag2_obs, second)
    result$moran_i_surr_q025 <- first_band$lo
    result$moran_i_surr_q975 <- first_band$hi
    result$moran_i_reproduced <- first_band$pass
    result$moran_i_lag2_q025 <- second_band$lo
    result$moran_i_lag2_q975 <- second_band$hi
    result$moran_i_lag2_reproduced <- second_band$pass
    result$multi_scale_moran_pass <- first_band$pass && second_band$pass
    result$mean_surrogate_self_cor <- mean(self)
    result$diagnostic_pass <- result$multi_scale_moran_pass && mean(self) <= .50
    result$exceedances <- sum(abs(scores) >= abs(result$observed))
    result$p_raw <- .fnull_msr_tail(result$observed, scores, n_rep)
    result
  }, error = function(e) {
    result$failure <- conditionMessage(e)
    result$p_raw <- NA_real_
    result
  })
}

#' Compare spatial fields against a fixed reference by Moran spectral randomisation
#'
#' The reference stays fixed. Each response is randomised separately on its
#' common finite support with the reference using singleton exact MEM draws
#' on the fitted graph. Projected coordinates must use common units. The
#' exact method accepts at most 2,000 sites on each common finite support
#' (verified up to `N <= 2,000`; larger supports require an approximate solver).
#' Two-sided absolute tails count ties and use the plus-one correction.
#' A raw tail probability is descriptive when the multi-scale Moran or
#' surrogate self-correlation diagnostic checks fail. Lifecycle: experimental
#' (added in v1.2.0 / ESM-verse v2.4.0; separate from archived `v2.3.0`
#' empirical case studies).
#'
#' @param reference Numeric fixed field in coordinate order.
#' @param fields Numeric response vector or matrix with named response columns.
#' @param coords Two-column projected coordinate matrix or data frame.
#' @param groups Prespecified group name per field in column order.
#' @param part_whole Logical flag per field for a composite and its component.
#' @param n_rep Number of draws per response.
#' @param method Correlation measure. Spearman uses average ranks.
#' @param graph The default estimates a kernel from the response alone by
#'   profile REML over exponential, Matern 3/2 and Gaussian families with
#'   seven log-spaced ranges. Singleton signs randomise the centred kernel
#'   eigenvectors. The other options use neighbour graphs from [null_msr()].
#' @param kernel_cache Optional private empty environment for repeated coordinates.
#'   Reuse only within a trusted R session. Responses are never cached.
#' @param max_dist Distance cutoff in projected units for the inverse-distance graph.
#'   A missing cutoff uses half the common-support diameter for inverse distance.
#' @param style Edge weights, inverse distance by default or explicit binary.
#' @param disconnected Policy for disjoint components. The default bridges them
#'   with a minimum spanning tree. Within-component draws fix component means.
#' @param seed Common seed used separately for each comparison.
#' @return One row per field, including planned and complete counts, raw and
#'   adjusted probabilities, support, selected kernel and range, graph fingerprint and failure information.
#'   Global and grouped BH keep failed tests in each planned denominator and
#'   separate part-whole tests. Moran intervals use unranked response values
#'   on the fitted graph and an independent binary distance annulus from
#'   above 1.5 through 3 times the median nearest-neighbour
#'   distance. An unavailable annulus fails
#'   the multi-scale check. Mean self-correlation above 0.50 produces a warning.
#' @examples
#' set.seed(16)
#' xy <- expand.grid(x = 1:6, y = 1:4)
#' out <- null_msr_test(rnorm(24), rnorm(24), xy, n_rep = 49L)
#' out[, c("field", "observed", "p_raw", "diagnostic_pass")]
#' @export
null_msr_test <- function(reference, fields, coords, groups = NULL, part_whole = NULL,
                          n_rep = 499L, method = c("spearman", "pearson"),
                          graph = c("reml_kernel", "inv_dist", "knn"), max_dist = NULL, seed = 1L,
                          style = c("inv_dist", "binary"),
                          disconnected = c("bridge_mst", "within_component", "knn_fallback", "error"),
                          kernel_cache = NULL) {
  if (is.null(kernel_cache)) kernel_cache <- new.env(parent = emptyenv())
  if (!is.environment(kernel_cache)) stop("kernel_cache must be an environment.")
  style <- match.arg(style)
  disconnected <- match.arg(disconnected)
  method <- match.arg(method)
  graph <- match.arg(graph)
  if (graph == "reml_kernel" && (style != "inv_dist" || disconnected != "bridge_mst")) {
    stop("style and disconnected overrides require a neighbour graph.")
  }
  n_rep <- .fnull_validate_int_scalar(n_rep, "n_rep", 1L)
  seed <- .fnull_validate_int_scalar(seed, "seed", 0L)
  if (seed > .Machine$integer.max - 37 * length(reference)) stop("Seed overflow.")
  if (!is.null(max_dist) && (graph != "inv_dist" || !is.numeric(max_dist) ||
      length(max_dist) != 1L || !is.finite(max_dist) || max_dist <= 0)) stop("Invalid max_dist.")
  if (!is.numeric(reference) || !is.null(dim(reference))) stop("One fixed reference vector is required.")
  if (is.null(dim(fields))) fields <- cbind(response = fields)
  fields <- as.matrix(fields)
  coords <- as.matrix(coords)
  if (!is.numeric(fields) || !is.numeric(coords) || ncol(coords) != 2L ||
      nrow(fields) != length(reference) || nrow(coords) != length(reference)) stop("Invalid field support.")
  colnames(coords) <- c("x", "y")
  labels <- colnames(fields)
  m <- ncol(fields)
  if (!m || is.null(labels) || anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("Supply unique response names.")
  }
  if (is.null(groups)) groups <- rep("all", m)
  if (is.null(part_whole)) part_whole <- rep(FALSE, m)
  if (!is.character(groups) || length(groups) != m || anyNA(groups) || any(!nzchar(groups))) {
    stop("Supply planned groups for every field.")
  }
  if (!is.logical(part_whole) || length(part_whole) != m || anyNA(part_whole)) stop("Invalid part_whole.")
  if (any(part_whole)) warning("Declared part-whole contrasts form separate families.", call. = FALSE)
  result <- do.call(rbind, lapply(seq_len(m), function(j) {
    .fnull_msr_association(reference, fields[, j], coords, n_rep, method, graph, max_dist, seed,
                           style, disconnected, kernel_cache)
  }))
  result <- data.frame(field = labels, group = groups, part_whole = part_whole,
                       orientation = "reference fixed", graph = graph,
                       style = if (graph == "reml_kernel") "kernel" else style,
                       engine = "exact_mem", method = method,
                       disconnected = if (graph == "reml_kernel") NA_character_ else disconnected,
                       seed = seed, n_rep = n_rep, result)
  for (j in which(result$mean_surrogate_self_cor > .50)) {
    warning("Mean surrogate self-correlation exceeds 0.50 for ", labels[j], ".", call. = FALSE)
  }
  for (family in c("global", "group")) {
    key <- if (family == "global") part_whole else interaction(part_whole, groups, drop = TRUE)
    planned <- evaluable <- integer(m)
    adjusted <- rep(NA_real_, m)
    for (idx in split(seq_len(m), key)) {
      ok <- idx[is.finite(result$p_raw[idx])]
      planned[idx] <- length(idx)
      evaluable[idx] <- length(ok)
      if (length(ok)) adjusted[ok] <- stats::p.adjust(result$p_raw[ok], "BH", n = length(idx))
    }
    result[[paste0(family, "_planned")]] <- planned
    result[[paste0(family, "_evaluable")]] <- evaluable
    result[[paste0("p_bh_", family)]] <- adjusted
  }
  # Keep cached and uncached results identical, including their attributes.
  meta <- .fnull_make_esm_meta("null_msr_test", engine_used = "exact_mem",
                               seed = seed, null_method = graph)
  meta$timestamp_utc <- NA_character_
  attr(result, "esmverse_meta") <- meta
  result
}
