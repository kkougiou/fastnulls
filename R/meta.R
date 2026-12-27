# Standardised internal esmverse_meta provenance helpers (zero new exports)
# Provenance: copied & adapted from fastesm@2055c58:R/meta.R:13-60 and fastbiodiv@63b61f4:R/meta.R:7-49

.fnull_make_esm_meta <- function(function_name,
                                 algorithm = NA_character_,
                                 engine_used = NA_character_,
                                 n_threads = 1L,
                                 seed = NA_integer_,
                                 weighting = NA_character_,
                                 null_method = NA_character_,
                                 partition_mode = NA_character_,
                                 parity_ref = NA_character_,
                                 extra = NULL) {
  alg_val <- if (is.null(algorithm) || !length(algorithm)) {
    NA_character_
  } else {
    paste(as.character(algorithm), collapse = ";")
  }
  eng_val <- if (is.null(engine_used) || !length(engine_used)) {
    NA_character_
  } else {
    paste(unique(as.character(engine_used)), collapse = ";")
  }
  meta <- list(
    schema         = "esmverse_meta_v1",
    package        = "fastnulls",
    pkg_version    = as.character(utils::packageVersion("fastnulls")),
    function_name  = as.character(function_name)[1L],
    r_version      = as.character(getRversion()),
    platform       = R.version$platform,
    algorithm      = alg_val,
    engine_used    = eng_val,
    n_threads      = if (is.null(n_threads) || !length(n_threads)) 1L else as.integer(n_threads)[1L],
    seed           = if (is.null(seed) || !length(seed)) NA_integer_ else as.integer(seed)[1L],
    weighting      = if (is.null(weighting) || !length(weighting)) NA_character_ else as.character(weighting)[1L],
    null_method    = if (is.null(null_method) || !length(null_method)) NA_character_ else as.character(null_method)[1L],
    partition_mode = if (is.null(partition_mode) || !length(partition_mode)) NA_character_ else as.character(partition_mode)[1L],
    parity_ref     = if (is.null(parity_ref) || !length(parity_ref)) NA_character_ else as.character(parity_ref)[1L],
    timestamp_utc  = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  if (is.list(extra) && length(extra) > 0L) {
    meta <- c(meta, extra)
  }
  meta
}

.fnull_attach_esm_meta <- function(x, ...) {
  attr(x, "esmverse_meta") <- .fnull_make_esm_meta(...)
  x
}

.fnull_make_comm_meta <- function(function_name,
                                  null_model = NA_character_,
                                  n_rand = NA_integer_,
                                  burnin_trades = NA_integer_,
                                  thin_trades = NA_integer_,
                                  n_chains = NA_integer_,
                                  multi_tree = FALSE,
                                  n_trees = 1L,
                                  site_groups_mode = NA_character_,
                                  n_threads = 1L,
                                  seed = NA_integer_,
                                  parity_ref = NA_character_,
                                  extra = NULL) {
  meta <- list(
    schema           = "esmverse_meta_v1",
    package          = "fastnulls",
    pkg_version      = as.character(utils::packageVersion("fastnulls")),
    function_name    = as.character(function_name)[1L],
    r_version        = as.character(getRversion()),
    platform         = R.version$platform,
    null_model       = if (is.null(null_model) || !length(null_model)) NA_character_ else as.character(null_model)[1L],
    n_rand           = if (is.null(n_rand) || !length(n_rand)) NA_integer_ else as.integer(n_rand)[1L],
    burnin_trades    = if (is.null(burnin_trades) || !length(burnin_trades)) NA_integer_ else as.integer(burnin_trades)[1L],
    thin_trades      = if (is.null(thin_trades) || !length(thin_trades)) NA_integer_ else as.integer(thin_trades)[1L],
    n_chains         = if (is.null(n_chains) || !length(n_chains)) NA_integer_ else as.integer(n_chains)[1L],
    multi_tree       = isTRUE(multi_tree),
    n_trees          = if (is.null(n_trees) || !length(n_trees)) 0L else as.integer(n_trees)[1L],
    site_groups_mode = if (is.null(site_groups_mode) || !length(site_groups_mode)) NA_character_ else as.character(site_groups_mode)[1L],
    n_threads        = as.integer(n_threads)[1L],
    seed             = if (is.null(seed) || !length(seed)) NA_integer_ else as.integer(seed)[1L],
    parity_ref       = if (is.null(parity_ref) || !length(parity_ref)) NA_character_ else as.character(parity_ref)[1L],
    timestamp_utc    = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  if (is.list(extra) && length(extra) > 0L) {
    meta <- c(meta, extra)
  }
  meta
}

.fnull_attach_comm_meta <- function(x, ...) {
  attr(x, "esmverse_meta") <- .fnull_make_comm_meta(...)
  x
}
