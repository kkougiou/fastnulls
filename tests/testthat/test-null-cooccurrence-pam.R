test_that("null_cooccurrence brute-force parity, ecospat_rank (0.75) vs pps_successive (2/3), bernoulli & 1T==2T", {
  # 1. Exact brute-force parity (<= 1e-12) on non-trivial Sites x Species matrix
  X <- matrix(c(
    1L, 0L, 1L, 0L, 1L,
    1L, 0L, 0L, 1L, 0L,
    0L, 1L, 1L, 0L, 1L,
    0L, 1L, 0L, 1L, 0L,
    1L, 1L, 0L, 0L, 1L,
    0L, 0L, 1L, 1L, 0L,
    0L, 0L, 0L, 0L, 0L
  ), nrow = 7L, ncol = 5L, byrow = TRUE)
  colnames(X) <- paste0("sp", 1:5)

  # Brute-force C-score, perfect checkerboards, togetherness
  N <- nrow(X); S <- ncol(X)
  c_vals <- numeric(0); p_vals <- numeric(0); t_vals <- numeric(0)
  for (i in seq_len(S - 1L)) {
    for (j in (i + 1L):S) {
      ri <- sum(X[, i]); rj <- sum(X[, j])
      a  <- sum(X[, i] == 1L & X[, j] == 1L)
      d  <- sum(X[, i] == 0L & X[, j] == 0L)
      c_vals <- c(c_vals, (ri - a) * (rj - a))
      p_vals <- c(p_vals, as.numeric(a == 0L && ri > 0L && rj > 0L))
      t_vals <- c(t_vals, a * d)
    }
  }

  co1 <- null_cooccurrence(X, method = "sim9", pairwise = TRUE, n_rep = 25L,
                             burnin_trades = 120L, thin_trades = 30L, seed = 101L, n_threads = 1L)
  co2 <- null_cooccurrence(X, method = "sim9", pairwise = TRUE, n_rep = 25L,
                             burnin_trades = 120L, thin_trades = 30L, seed = 101L, n_threads = 2L)
  expect_s3_class(co1, "null_cooccurrence")
  expect_identical(co1$summary, co2$summary)
  expect_identical(co1$pairwise, co2$pairwise)
  expect_equal(co1$summary$observed[co1$summary$metric == "C_score"], mean(c_vals), tolerance = 1e-12)
  expect_equal(co1$summary$observed[co1$summary$metric == "perfect_checkerboards"], sum(p_vals), tolerance = 1e-12)
  expect_equal(co1$summary$observed[co1$summary$metric == "togetherness"], mean(t_vals), tolerance = 1e-12)
  expect_equal(nrow(co1$pairwise), choose(S, 2L))
  expect_true("p_adj_BH" %in% names(co1$pairwise))
  expect_true(!is.null(attr(co1, "esmverse_meta")))

  # 2. analytical two-cell discriminator: weights (1, 0.5), r = 1!
  # Sp1 has weights (1, 0.5), Sp2 has weights (0.5, 1):
  #   ecospat_rank (U * p): P(Sp1 = site1) = 0.75, P(Sp2 = site2) = 0.75 -> E[C_score] = 0.75^2 + 0.25^2 = 0.625!
  #   pps_successive (u^{1/p}): P(Sp1 = site1) = 2/3, P(Sp2 = site2) = 2/3 -> E[C_score] = (2/3)^2 + (1/3)^2 = 5/9 = 0.5556!
  X2 <- matrix(c(1L, 0L, 0L, 1L), nrow = 2L, ncol = 2L)
  P2 <- matrix(c(1.0, 0.5, 0.5, 1.0), nrow = 2L, ncol = 2L)
  expect_warning(co_eco <- null_cooccurrence(X2, method = "env_constrained", prob_mat = P2,
                                weight_scheme = "ct_ra1", sampler = "ecospat_rank",
                                n_rep = 2500L, seed = 201L, n_threads = 1L), "aligning columns positionally")
  expect_warning(co_pps <- null_cooccurrence(X2, method = "env_constrained", prob_mat = P2,
                                weight_scheme = "ct_ra1", sampler = "pps_successive",
                                n_rep = 2500L, seed = 202L, n_threads = 1L), "aligning columns positionally")
  mu_eco <- co_eco$summary$null_mean[co_eco$summary$metric == "C_score"]
  mu_pps <- co_pps$summary$null_mean[co_pps$summary$metric == "C_score"]
  expect_lt(abs(mu_eco - 0.625), 0.03)
  expect_lt(abs(mu_pps - 5 / 9), 0.03)
  expect_gt(mu_eco - mu_pps, 0.03)

  # Positive-support feasibility error: r_s = 2 but only 1 positive weight!
  X_inf <- matrix(c(1L, 1L, 0L, 0L, 1L, 0L), nrow = 3L, ncol = 2L)
  P_inf <- matrix(c(0.9, 0.0, 0.0, 0.2, 0.8, 0.5), nrow = 3L, ncol = 2L)
  expect_warning(expect_error(null_cooccurrence(X_inf, method = "env_constrained", prob_mat = P_inf,
                                   sampler = "ecospat_rank", n_rep = 5L),
               "positive-weight|support|incidence"), "aligning columns positionally")

  # ct_ra2 sets observed presences to 1.0 (resolves zero-weight observed presence cleanly!)
  expect_warning(co_ra2 <- null_cooccurrence(X_inf, method = "env_constrained", prob_mat = P_inf,
                                weight_scheme = "ct_ra2", sampler = "ecospat_rank", n_rep = 10L, seed = 203L), "aligning columns positionally")
  expect_s3_class(co_ra2, "null_cooccurrence")

  # Calibrated Bernoulli matches column incidence in expectation & 1T == 2T
  P_b <- matrix(c(0.1, 0.2, 0.3, 0.4, 0.2, 0.1, 0.05,
                  0.3, 0.1, 0.2, 0.5, 0.3, 0.2, 0.1,
                  0.2, 0.2, 0.4, 0.1, 0.1, 0.3, 0.1,
                  0.1, 0.4, 0.1, 0.3, 0.2, 0.4, 0.05,
                  0.4, 0.1, 0.3, 0.2, 0.5, 0.1, 0.1), nrow = 7L, ncol = 5L)
  expect_warning(co_b1 <- null_cooccurrence(X, method = "env_constrained", prob_mat = P_b,
                               sampler = "bernoulli", calibrate_incidence = TRUE,
                               n_rep = 30L, seed = 204L, n_threads = 1L), "aligning columns positionally")
  expect_warning(co_b2 <- null_cooccurrence(X, method = "env_constrained", prob_mat = P_b,
                               sampler = "bernoulli", calibrate_incidence = TRUE,
                               n_rep = 30L, seed = 204L, n_threads = 2L), "aligning columns positionally")
  expect_identical(co_b1$summary, co_b2$summary)
  expect_true(all(is.finite(co_b1$summary$observed)))
})

test_that("null_pam exact brute-force parity, sim9 invariant_by_design (no undefined phi), and dispersal_constrained", {
  X <- matrix(c(
    1L, 1L, 0L, 0L, 1L,
    1L, 1L, 1L, 0L, 0L,
    0L, 1L, 1L, 1L, 0L,
    0L, 0L, 1L, 1L, 1L,
    1L, 0L, 0L, 1L, 1L,
    0L, 0L, 0L, 0L, 0L
  ), nrow = 6L, ncol = 5L, byrow = TRUE)
  colnames(X) <- paste0("sp", 1:5)
  rownames(X) <- paste0("site", 1:6)

  # Exact brute-force PAM metrics (finite-population variances, Schluter V, Whittaker beta_W, conditional & summed fields)
  N <- nrow(X); S <- ncol(X)
  q <- rowSums(X); r <- colSums(X); F_tot <- sum(X)
  var_sites_bf <- mean((q - mean(q))^2)
  var_sp_bf    <- mean((r - mean(r))^2)
  p_j          <- r / N
  schluter_bf  <- var_sites_bf / sum(p_j * (1 - p_j))
  betaW_bf     <- S / (F_tot / N)
  xr           <- as.numeric(X %*% r)
  disp_cond_bf <- ifelse(q > 0, xr / q, NA_real_)
  disp_sum_bf  <- xr / N
  xtq          <- as.numeric(t(X) %*% q)
  div_cond_bf  <- ifelse(r > 0, xtq / r, NA_real_)
  div_sum_bf   <- xtq

  # 1. sim9: exact invariant_by_design detection + brute-force parity + 1T == 2T!
  pm1 <- null_pam(X, method = "sim9", n_rep = 25L, burnin_trades = 120L, thin_trades = 30L,
                         seed = 301L, n_threads = 1L)
  pm2 <- null_pam(X, method = "sim9", n_rep = 25L, burnin_trades = 120L, thin_trades = 30L,
                         seed = 301L, n_threads = 2L)
  expect_s3_class(pm1, "null_pam")
  expect_identical(pm1$summary, pm2$summary)
  expect_identical(pm1$dispersion_field, pm2$dispersion_field)
  expect_identical(pm1$diversity_field, pm2$diversity_field)
  # Undefined global scalar phi MUST NOT exist!
  expect_false(any(grepl("phi", pm1$summary$metric, ignore.case = TRUE)))

  s_map <- stats::setNames(pm1$summary$observed, pm1$summary$metric)
  expect_equal(unname(s_map["var_sites"]),        var_sites_bf, tolerance = 1e-12)
  expect_equal(unname(s_map["var_species"]),      var_sp_bf,    tolerance = 1e-12)
  expect_equal(unname(s_map["schluter_V"]),       schluter_bf,  tolerance = 1e-12)
  expect_equal(unname(s_map["whittaker_beta_W"]), betaW_bf,     tolerance = 1e-12)
  expect_equal(pm1$dispersion_field$dispersion_cond, unname(disp_cond_bf), tolerance = 1e-12)
  expect_equal(pm1$dispersion_field$dispersion_sum,  unname(disp_sum_bf),  tolerance = 1e-12)
  expect_equal(pm1$diversity_field$diversity_cond,   unname(div_cond_bf),  tolerance = 1e-12)
  expect_equal(pm1$diversity_field$diversity_sum,    unname(div_sum_bf),   tolerance = 1e-12)

  # Under sim9, var_sites, var_species, schluter_V, whittaker_beta_W are strictly invariant_by_design!
  inv_rows <- pm1$summary[pm1$summary$metric %in% c("var_sites", "var_species", "schluter_V", "whittaker_beta_W"), ]
  expect_true(all(inv_rows$status == "invariant_by_design"))
  expect_true(all(inv_rows$null_sd == 0.0))
  expect_true(all(is.na(inv_rows$SES)))
  expect_true(all(inv_rows$p_value == 1.0))

  # 2. sim2: var_sites and schluter_V ARE genuinely variable -> status == "ok"!
  pm_s2 <- null_pam(X, method = "sim2", n_rep = 30L, seed = 302L)
  expect_identical(pm_s2$summary$status[pm_s2$summary$metric == "var_sites"], "ok")
  expect_true(is.finite(pm_s2$summary$SES[pm_s2$summary$metric == "var_sites"]))

  # 3. dispersal_constrained on SpatRaster builds species-specific anchored admissible buffer
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4000, ymin = 0, ymax = 4000, crs = "EPSG:32634")
  set.seed(303)
  stk <- terra::rast(lapply(1:4, function(k) terra::setValues(r, sample(c(0L, 1L), 16L, replace = TRUE, prob = c(0.6, 0.4)))))
  names(stk) <- paste0("sp", 1:4)
  pm_dc <- null_pam(stk, method = "dispersal_constrained", dispersal_radius_cells = 1L, n_rep = 15L, seed = 304L)
  expect_s3_class(pm_dc, "null_pam")
  expect_equal(pm_dc$metadata$method, "dispersal_constrained")
})

test_that("ct_ra2+bernoulli rejection, calibrated Bernoulli, PAM invariant_by_design vs constant_in_null", {
  M <- matrix(c(
    0L, 0L, 0L, 0L, 0L, 0L,
    1L, 0L, 0L, 0L, 0L, 0L,
    1L, 1L, 0L, 0L, 0L, 0L,
    1L, 1L, 1L, 0L, 0L, 0L,
    0L, 0L, 1L, 1L, 1L, 0L,
    0L, 0L, 0L, 1L, 1L, 1L,
    1L, 0L, 0L, 0L, 1L, 1L,
    0L, 1L, 1L, 1L, 0L, 1L
  ), nrow = 8L, ncol = 6L, byrow = TRUE)
  colnames(M) <- paste0("sp", 1:6)
  P_scale <- matrix(c(10, 50, 20, 80, 100, 40, 20, 10,
                      5,  40, 30, 60, 80,  20, 10, 5,
                      30, 10, 50, 70, 20,  60, 40, 10,
                      15, 25, 35, 45, 55,  65, 75, 85,
                      40, 20, 10, 30, 50,  70, 90, 10,
                      20, 60, 80, 40, 10,  30, 50, 70), nrow = 8L, ncol = 6L)
  expect_warning(expect_error(
    null_cooccurrence(M, method = "env_constrained", prob_mat = P_scale / 100,
                      weight_scheme = "ct_ra2", sampler = "bernoulli", n_rep = 5L),
    "incompatible"
  ), "aligning columns positionally")
  expect_warning(co_rel <- null_cooccurrence(M, method = "env_constrained", prob_mat = P_scale,
                              weight_scheme = "ct_ra2", sampler = "ecospat_rank", n_rep = 10L, seed = 407L), "aligning columns positionally")
  expect_s3_class(co_rel, "null_cooccurrence")
  p_cal <- fastnulls:::.fnull_calibrate_bernoulli_col(P_scale[, 1L] / 100, sum(M[, 1L]))
  expect_equal(sum(p_cal), sum(M[, 1L]), tolerance = 1e-8)
  pm_chk <- null_pam(M, method = "sim9", n_rep = 15L, burnin_trades = 80L, thin_trades = 20L, seed = 408L)
  expect_identical(pm_chk$summary$status[pm_chk$summary$metric == "mean_summed_dispersion"], "invariant_by_design")
  M_rig <- matrix(c(1L, 0L, 1L, 1L), nrow = 2L, ncol = 2L)
  co_rig <- null_cooccurrence(M_rig, method = "sim9", n_rep = 5L, burnin_trades = 20L, seed = 409L)
  expect_identical(co_rig$summary$status[co_rig$summary$metric == "C_score"], "constant_in_null")
})
