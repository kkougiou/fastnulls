# Resolve counts in double precision before conversion to native loop bounds.
.fnull_curveball_controls <- function(n_ones, burn, thin) {
  checked <- function(x, minimum, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x != floor(x) ||
        x < minimum || x > .Machine$integer.max) {
      stop(name, " must be a representable integer >= ", minimum, ".")
    }
    as.integer(x)
  }
  if (is.null(burn)) burn <- max(10000, 5 * as.double(n_ones))
  if (is.null(thin)) thin <- max(100, ceiling(as.double(n_ones) / 2))
  list(burn = checked(burn, 1L, "burnin_trades"), thin = checked(thin, 1L, "thin_trades"))
}
