#' Plot Null-Model Diagnostics for `fastnulls` Objects
#'
#' S3 `plot()` methods for `"null_cooccurrence"`, `"null_pam"`, and
#' `"null_community_test"` delegating to `fastrelief::biodiv_plot_null()`
#' without requiring `fastrelief` as a hard import.
#'
#' @param x A `"null_cooccurrence"`, `"null_pam"`, or `"null_community_test"`
#'   object.
#' @param ... Additional arguments forwarded to `fastrelief::biodiv_plot_null()`.
#' @return A `ggplot` object carrying `esmverse_meta_v1` metadata.
#' @examples
#' if (requireNamespace("fastrelief", quietly = TRUE)) {
#'   M <- matrix(
#'     c(1L, 0L, 1L, 0L, 1L,
#'       1L, 0L, 0L, 1L, 0L,
#'       0L, 1L, 1L, 0L, 1L,
#'       0L, 1L, 0L, 1L, 0L,
#'       1L, 1L, 0L, 0L, 1L),
#'     nrow = 5L, ncol = 5L, byrow = TRUE
#'   )
#'   co <- null_cooccurrence(
#'     M, method = "sim9", n_rep = 19L,
#'     burnin_trades = 50L, thin_trades = 10L, seed = 1L
#'   )
#'   p <- plot(co, metric = "C_score")
#'   inherits(p, "ggplot")
#' }
#' @name fastnulls_plots
NULL

#' @rdname fastnulls_plots
#' @method plot null_cooccurrence
#' @export
plot.null_cooccurrence <- function(x, ...) {
  if (!requireNamespace("fastrelief", quietly = TRUE)) {
    stop("Install `fastrelief` (>= 2.2.0) to plot `null_cooccurrence` diagnostics.", call. = FALSE)
  }
  fastrelief::biodiv_plot_null(x, ...)
}

#' @rdname fastnulls_plots
#' @method plot null_pam
#' @export
plot.null_pam <- function(x, ...) {
  if (!requireNamespace("fastrelief", quietly = TRUE)) {
    stop("Install `fastrelief` (>= 2.2.0) to plot `null_pam` diagnostics.", call. = FALSE)
  }
  fastrelief::biodiv_plot_null(x, ...)
}

#' @rdname fastnulls_plots
#' @method plot null_community_test
#' @export
plot.null_community_test <- function(x, ...) {
  if (!requireNamespace("fastrelief", quietly = TRUE)) {
    stop("Install `fastrelief` (>= 2.2.0) to plot `null_community_test` diagnostics.", call. = FALSE)
  }
  fastrelief::biodiv_plot_null(x, ...)
}
