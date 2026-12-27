#include <Rcpp.h>
#include <Rmath.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <numeric>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "null_rng_util.h"
#include "fft2d_util.h"

using namespace Rcpp;
using namespace fesm_null;

namespace {

static int64_t next_pow2_i64(int64_t v) {
  if (v <= 1) return 1;
  constexpr int64_t kMaxPow2 = (1LL << 61);
  if (v > kMaxPow2) return -1;
  int64_t p = 1;
  while (p < v) p <<= 1;
  return p;
}

// Stationary isotropic covariance kernel C(d) in template distance units.
// Strictly called on master thread outside OpenMP (uses R::bessel_k / R::gammafn for arbitrary Matern nu > 0).
static double eval_cov_kernel(double d, int cov_code, double range, double sill, double nugget, double nu) {
  if (d <= 0.0) return sill + nugget;
  if (sill <= 0.0 || range <= 0.0) return 0.0;
  if (cov_code == 0) {
    // Exponential
    return sill * std::exp(-d / range);
  }
  if (cov_code == 1) {
    // Matern(nu > 0) with exact R::bessel_k
    if (std::fabs(nu - 0.5) < 1e-12) {
      return sill * std::exp(-d / range);
    }
    const double u = std::sqrt(2.0 * nu) * (d / range);
    if (u <= 1e-12) return sill;
    if (u > 700.0) return 0.0;
    const double bk = R::bessel_k(u, nu, 1.0);
    if (!std::isfinite(bk) || bk <= 0.0) return 0.0;
    const double coef = std::pow(2.0, 1.0 - nu) / R::gammafn(nu);
    const double val = sill * coef * std::pow(u, nu) * bk;
    return std::isfinite(val) ? std::max(0.0, val) : 0.0;
  }
  if (cov_code == 2) {
    // Spherical
    const double u = d / range;
    if (u >= 1.0) return 0.0;
    return sill * (1.0 - 1.5 * u + 0.5 * u * u * u);
  }
  // Gaussian (cov_code == 3)
  const double u = d / range;
  return sill * std::exp(-u * u);
}

}  // namespace

// =============================================================================
// 1. Adaptive Positive-Definite Circulant Embedding + Spectral Overlap Matrix
// Validate padding and spectral support before simulation.
// =============================================================================
// [[Rcpp::export(rng = false)]]
List nlmr_prepare_circulant_cpp(int H, int W,
                                double dx, double dy,
                                const IntegerVector& cov_codes,
                                const NumericVector& ranges,
                                const NumericVector& sills,
                                const NumericVector& nuggets,
                                const NumericVector& kappas,
                                int max_pad_factor,
                                double max_pad_cells_d,
                                bool allow_clip) {
  const int L = cov_codes.size();
  if (H < 2 || W < 2) stop("Template raster must be at least 2x2.");
  if (!std::isfinite(dx) || !std::isfinite(dy) || dx <= 0.0 || dy <= 0.0) {
    stop("Grid spacing `dx` and `dy` must be finite and strictly positive.");
  }
  if (L < 1) stop("At least 1 layer is required.");
  if (ranges.size() != L || sills.size() != L || nuggets.size() != L || kappas.size() != L) {
    stop("Covariance parameter vectors (`ranges`, `sills`, `nuggets`, `kappas`) must all have length %d.", L);
  }
  // reject any non-finite or out-of-domain covariance parameters BEFORE circulant FFT!
  for (int a = 0; a < L; ++a) {
    if (cov_codes[a] == NA_INTEGER || cov_codes[a] < 0 || cov_codes[a] > 3) {
      stop("Invalid covariance model code (%d) for layer %d.", cov_codes[a], a + 1);
    }
    if (!std::isfinite(ranges[a]) || ranges[a] <= 0.0 ||
        !std::isfinite(sills[a]) || sills[a] < 0.0 ||
        !std::isfinite(nuggets[a]) || nuggets[a] < 0.0 ||
        !std::isfinite(kappas[a]) || kappas[a] <= 0.0) {
      stop("All covariance parameters (`range` > 0, `kappa` > 0, `sill` >= 0, `nugget` >= 0) must be finite (layer %d).", a + 1);
    }
  }
  // validate max_pad_factor and max_pad_cells_d safely before narrowing or multiplying!
  if (max_pad_factor < 2) stop("`max_pad_factor` must be >= 2.");
  if (!std::isfinite(max_pad_cells_d) || max_pad_cells_d < 4.0 || max_pad_cells_d > 1.125e15) {
    stop("`max_pad_cells` must be a finite number in [4, 2^50].");
  }
  const int64_t max_cells = static_cast<int64_t>(std::floor(max_pad_cells_d));
  const int64_t kMaxAxis = static_cast<int64_t>(std::numeric_limits<int>::max());

  int chosen_pf = 2;
  int chosen_Ph = 0, chosen_Pw = 0;
  bool all_exact_psd = false;
  std::vector<std::vector<double>> spectra(static_cast<size_t>(L));
  std::vector<double> lam_min_v(static_cast<size_t>(L), 0.0);
  std::vector<double> lam_max_v(static_cast<size_t>(L), 0.0);
  std::vector<double> neg_mass_v(static_cast<size_t>(L), 0.0);
  std::vector<double> max_lag_err_v(static_cast<size_t>(L), 0.0);

  // Build overflow-safe candidate pad factors: 2, 4, 8, ... <= max_pad_factor
  std::vector<int64_t> pad_seq;
  const int64_t max_pf = static_cast<int64_t>(max_pad_factor);
  for (int64_t pf = 2; pf <= max_pf; ) {
    pad_seq.push_back(pf);
    if (pf > max_pf / 2) break;
    pf *= 2;
  }
  if (pad_seq.back() < max_pf) pad_seq.push_back(max_pf);

  for (size_t pi = 0; pi < pad_seq.size(); ++pi) {
    const int64_t pf = pad_seq[pi];
    if (pf > kMaxAxis / static_cast<int64_t>(H) || pf > kMaxAxis / static_cast<int64_t>(W)) {
      if (pi == 0) stop("Minimum 2x circulant padding exceeds 32-bit FFT axis limit.");
      break;
    }
    const int64_t raw_h = pf * static_cast<int64_t>(H);
    const int64_t raw_w = pf * static_cast<int64_t>(W);
    int64_t Ph = next_pow2_i64(raw_h);
    int64_t Pw = next_pow2_i64(raw_w);
    bool pow2_ok = (Ph > 0 && Pw > 0 && Ph <= kMaxAxis && Pw <= kMaxAxis && Ph <= max_cells / Pw);
    if (!pow2_ok) {
      // Fallback to exact even multiple via Bluestein FFT if power-of-2 exceeds cap or 32-bit axis limit
      Ph = raw_h + (raw_h % 2);
      Pw = raw_w + (raw_w % 2);
    }
    if (Ph > kMaxAxis || Pw > kMaxAxis || Ph > max_cells / Pw) {
      if (pi == 0) {
        stop("Minimum 2x circulant padding (%lld x %lld) exceeds `max_pad_cells` or FFT axis limit.",
             static_cast<long long>(Ph), static_cast<long long>(Pw));
      }
      break;
    }

    const int64_t Npad = Ph * Pw;
    bool ok_all = true;
    std::vector<std::vector<double>> cur_spec(static_cast<size_t>(L));
    std::vector<double> cur_min(static_cast<size_t>(L), 0.0);
    std::vector<double> cur_max(static_cast<size_t>(L), 0.0);
    std::vector<double> cur_neg(static_cast<size_t>(L), 0.0);

    // Precompute 1D FFT plans once per (Ph, Pw) across all L layers
    fesm_fft::Fft1DPlan plan_w_fwd(Pw, false);
    fesm_fft::Fft1DPlan plan_h_fwd_storage;
    const fesm_fft::Fft1DPlan* plan_h_fwd = &plan_w_fwd;
    if (Ph != Pw) {
      plan_h_fwd_storage = fesm_fft::Fft1DPlan(Ph, false);
      plan_h_fwd = &plan_h_fwd_storage;
    }
    std::vector<fesm_fft::cplx> g(static_cast<size_t>(Npad));
    std::vector<fesm_fft::cplx> g_T;
    std::vector<fesm_fft::cplx> fft_scratch;

    for (int a = 0; a < L; ++a) {
      const int cc = cov_codes[a];
      const double rg = ranges[a];
      const double sl = sills[a];
      const double ng = nuggets[a];
      const double nu = kappas[a];
      for (int64_t r = 0; r < Ph; ++r) {
        const int64_t rr = std::min(r, Ph - r);
        const double ylag = static_cast<double>(rr) * dy;
        for (int64_t c = 0; c < Pw; ++c) {
          const int64_t cc_lag = std::min(c, Pw - c);
          const double xlag = static_cast<double>(cc_lag) * dx;
          const double dist = std::hypot(xlag, ylag);
          const double cv = eval_cov_kernel(dist, cc, rg, sl, ng, nu);
          if (!std::isfinite(cv)) {
            stop("Covariance kernel evaluated to non-finite value for layer %d.", a + 1);
          }
          g[static_cast<size_t>(r * Pw + c)] = fesm_fft::cplx(cv, 0.0);
        }
      }
      fesm_fft::fft2d_execute_1t(g, Ph, Pw, plan_w_fwd, *plan_h_fwd, g_T, fft_scratch);

      double lmin = std::numeric_limits<double>::infinity();
      double lmax = -std::numeric_limits<double>::infinity();
      double pos_sum = 0.0, neg_sum = 0.0;
      std::vector<double> fvec(static_cast<size_t>(Npad));
      for (int64_t k = 0; k < Npad; ++k) {
        const double v = g[static_cast<size_t>(k)].real();
        if (!std::isfinite(v)) {
          stop("Circulant embedding produced non-finite FFT eigenvalue for layer %d.", a + 1);
        }
        fvec[static_cast<size_t>(k)] = v;
        if (v < lmin) lmin = v;
        if (v > lmax) lmax = v;
        if (v > 0.0) pos_sum += v;
        else if (v < 0.0) neg_sum += -v;
      }
      if (!std::isfinite(lmin) || !std::isfinite(lmax)) {
        stop("Circulant embedding produced non-finite spectral extrema for layer %d.", a + 1);
      }
      cur_min[static_cast<size_t>(a)] = lmin;
      cur_max[static_cast<size_t>(a)] = lmax;
      cur_neg[static_cast<size_t>(a)] = (pos_sum > 1e-30) ? (neg_sum / pos_sum) : 0.0;
      cur_spec[static_cast<size_t>(a)] = std::move(fvec);
      if (lmin < -1e-10 * std::max(1.0, lmax)) ok_all = false;
    }

    chosen_pf = static_cast<int>(pf);
    chosen_Ph = static_cast<int>(Ph);
    chosen_Pw = static_cast<int>(Pw);
    spectra = std::move(cur_spec);
    lam_min_v = std::move(cur_min);
    lam_max_v = std::move(cur_max);
    neg_mass_v = std::move(cur_neg);
    if (ok_all) {
      all_exact_psd = true;
      break;
    }
  }

  const int64_t Npad = static_cast<int64_t>(chosen_Ph) * static_cast<int64_t>(chosen_Pw);
  if (!all_exact_psd && !allow_clip) {
    return List::create(
      Named("feasible")      = false,
      Named("exact_psd")     = false,
      Named("pad_factor")    = chosen_pf,
      Named("P_h")           = chosen_Ph,
      Named("P_w")           = chosen_Pw,
      Named("lam_min")       = wrap(lam_min_v),
      Named("lam_max")       = wrap(lam_max_v),
      Named("neg_mass_frac") = wrap(neg_mass_v)
    );
  }

  // Clamp tiny round-off (or opt-in approximate negative eigenvalues with exact variance preservation)
  List sqrt_spectra_out(L);
  std::vector<double> spec_sums(static_cast<size_t>(L), 0.0);
  fesm_fft::Fft1DPlan plan_w_inv;
  fesm_fft::Fft1DPlan plan_h_inv_storage;
  const fesm_fft::Fft1DPlan* plan_h_inv = &plan_w_inv;
  std::vector<fesm_fft::cplx> inv_g;
  std::vector<fesm_fft::cplx> inv_g_T;
  std::vector<fesm_fft::cplx> inv_scratch;
  if (!all_exact_psd) {
    plan_w_inv = fesm_fft::Fft1DPlan(chosen_Pw, true);
    if (chosen_Ph != chosen_Pw) {
      plan_h_inv_storage = fesm_fft::Fft1DPlan(chosen_Ph, true);
      plan_h_inv = &plan_h_inv_storage;
    }
    inv_g.resize(static_cast<size_t>(Npad));
  }
  for (int a = 0; a < L; ++a) {
    auto& fvec = spectra[static_cast<size_t>(a)];
    const double target_var = sills[a] + nuggets[a];
    double pos_sum = 0.0;
    for (int64_t k = 0; k < Npad; ++k) {
      if (fvec[static_cast<size_t>(k)] < 0.0) fvec[static_cast<size_t>(k)] = 0.0;
      pos_sum += fvec[static_cast<size_t>(k)];
    }
    if (!all_exact_psd && pos_sum > 1e-30 && target_var > 0.0) {
      const double scale = (target_var * static_cast<double>(Npad)) / pos_sum;
      for (int64_t k = 0; k < Npad; ++k) fvec[static_cast<size_t>(k)] *= scale;
      // Measure exact achieved lag covariance error on the H x W observation block
      for (int64_t k = 0; k < Npad; ++k) inv_g[static_cast<size_t>(k)] = fesm_fft::cplx(fvec[static_cast<size_t>(k)], 0.0);
      fesm_fft::fft2d_execute_1t(inv_g, chosen_Ph, chosen_Pw, plan_w_inv, *plan_h_inv, inv_g_T, inv_scratch);
      double merr = 0.0;
      for (int r = 0; r < H; ++r) {
        const double ylag = static_cast<double>(r) * dy;
        for (int c = 0; c < W; ++c) {
          const double xlag = static_cast<double>(c) * dx;
          const double c_tgt = eval_cov_kernel(std::hypot(xlag, ylag), cov_codes[a], ranges[a], sills[a], nuggets[a], kappas[a]);
          const double c_ach = inv_g[static_cast<size_t>(static_cast<int64_t>(r) * chosen_Pw + c)].real();
          merr = std::max(merr, std::fabs(c_ach - c_tgt));
        }
      }
      max_lag_err_v[static_cast<size_t>(a)] = merr;
    }
    spec_sums[static_cast<size_t>(a)] = fixed_chunk_sum(fvec.data(), Npad, 1);
    NumericVector sq(static_cast<R_xlen_t>(Npad));
    double* sqp = REAL(sq);
    for (int64_t k = 0; k < Npad; ++k) sqp[k] = std::sqrt(fvec[static_cast<size_t>(k)]);
    sqrt_spectra_out[a] = sq;
  }

  // Exact normalized discrete spectral overlap matrix kappa_ab
  NumericMatrix kappa_mat(L, L);
  for (int a = 0; a < L; ++a) {
    kappa_mat(a, a) = 1.0;
    const double* sqa = REAL(as<NumericVector>(sqrt_spectra_out[a]));
    for (int b = a + 1; b < L; ++b) {
      const double* sqb = REAL(as<NumericVector>(sqrt_spectra_out[b]));
      const double num = fixed_chunk_dot(sqa, sqb, Npad, 1);
      const double den = std::sqrt(std::max(1e-30, spec_sums[static_cast<size_t>(a)] * spec_sums[static_cast<size_t>(b)]));
      const double kap = std::min(1.0, std::max(0.0, num / den));
      kappa_mat(a, b) = kap;
      kappa_mat(b, a) = kap;
    }
  }

  return List::create(
    Named("feasible")      = true,
    Named("exact_psd")     = all_exact_psd,
    Named("pad_factor")    = chosen_pf,
    Named("P_h")           = chosen_Ph,
    Named("P_w")           = chosen_Pw,
    Named("sqrt_spectra")  = sqrt_spectra_out,
    Named("kappa_mat")     = kappa_mat,
    Named("lam_min")       = wrap(lam_min_v),
    Named("lam_max")       = wrap(lam_max_v),
    Named("neg_mass_frac") = wrap(neg_mass_v),
    Named("max_lag_err")   = wrap(max_lag_err_v)
  );
}

// =============================================================================
// 2. Multivariate Spectral Synthesis (GRF / variogram_match / fBm) — 1T == NT
// =============================================================================
// [[Rcpp::export(rng = false)]]
List nlmr_simulate_spectral_cpp(int H, int W, int P_h, int P_w,
                                const List& sqrt_spectra,
                                const NumericMatrix& L_chol,
                                int n_rep,
                                int seed,
                                int n_threads) {
  if (H < 1 || W < 1 || P_h < H || P_w < W || n_rep < 1 || n_threads < 1) {
    stop("Invalid grid, padding, replicate, or thread arguments supplied to nlmr_simulate_spectral_cpp().");
  }
  const int L = sqrt_spectra.size();
  if (L < 1) stop("`sqrt_spectra` must contain at least 1 layer.");
  const int64_t h64 = static_cast<int64_t>(H);
  const int64_t w64 = static_cast<int64_t>(W);
  const int64_t ph64 = static_cast<int64_t>(P_h);
  const int64_t pw64 = static_cast<int64_t>(P_w);
  const int64_t max_int64 = std::numeric_limits<int64_t>::max();
  if (ph64 > max_int64 / pw64 || h64 > max_int64 / w64) {
    stop("Grid or padded dimensions exceed 64-bit integer limits.");
  }
  const int64_t Npad = ph64 * pw64;
  const int64_t Nobs = h64 * w64;
  if (Nobs > static_cast<int64_t>(std::numeric_limits<int>::max()) ||
      Nobs > static_cast<int64_t>(R_XLEN_T_MAX) / static_cast<int64_t>(L) ||
      Npad > max_int64 / static_cast<int64_t>(L)) {
    stop("Output matrix or spectral workspace exceeds supported memory limits.");
  }
  if (L_chol.nrow() != L || L_chol.ncol() != L) stop("L_chol must be L x L.");

  std::vector<const double*> sq_ptrs(static_cast<size_t>(L));
  for (int a = 0; a < L; ++a) {
    NumericVector sv = sqrt_spectra[a];
    if (static_cast<int64_t>(sv.size()) != Npad) stop("sqrt_spectra length mismatch with P_h * P_w.");
    const double* sp = REAL(sv);
    for (int64_t k = 0; k < Npad; ++k) {
      if (!std::isfinite(sp[k]) || sp[k] < 0.0) {
        stop("`sqrt_spectra[[%d]]` must contain finite non-negative spectral weights.", a + 1);
      }
    }
    sq_ptrs[static_cast<size_t>(a)] = sp;
  }
  const double* Lc = REAL(L_chol);
  for (int64_t k = 0; k < static_cast<int64_t>(L) * static_cast<int64_t>(L); ++k) {
    if (!std::isfinite(Lc[k])) stop("`L_chol` must contain finite values.");
  }

  // Precompute immutable 1D FFT plans once on master thread outside OpenMP
  const fesm_fft::Fft1DPlan plan_w_fwd(P_w, false);
  const fesm_fft::Fft1DPlan plan_w_inv(P_w, true);
  fesm_fft::Fft1DPlan plan_h_fwd_storage;
  fesm_fft::Fft1DPlan plan_h_inv_storage;
  const fesm_fft::Fft1DPlan* plan_h_fwd = &plan_w_fwd;
  const fesm_fft::Fft1DPlan* plan_h_inv = &plan_w_inv;
  if (P_h != P_w) {
    plan_h_fwd_storage = fesm_fft::Fft1DPlan(P_h, false);
    plan_h_inv_storage = fesm_fft::Fft1DPlan(P_h, true);
    plan_h_fwd = &plan_h_fwd_storage;
    plan_h_inv = &plan_h_inv_storage;
  }
  const size_t max_1d_scratch = std::max(
      std::max(plan_w_fwd.scratch_size(), plan_h_fwd->scratch_size()),
      std::max(plan_w_inv.scratch_size(), plan_h_inv->scratch_size()));

  // Pre-allocate R output matrices on master thread BEFORE OpenMP -> zero duplicate rep_out copy!
  List out(n_rep);
  std::vector<double*> out_ptrs(static_cast<size_t>(n_rep), nullptr);
  for (int rep = 0; rep < n_rep; ++rep) {
    NumericMatrix M(static_cast<int>(Nobs), L);
    out_ptrs[static_cast<size_t>(rep)] = REAL(M);
    out[rep] = M;
  }

  std::vector<int> worker_err(static_cast<size_t>(n_rep), 0);
#ifdef _OPENMP
  const int nt = n_rep == 1 ? 1 : std::max(1, n_threads);
#else
  (void)n_threads;
#endif

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1)
#endif
  {
    // Thread-local reusable workspaces (zero inner-loop heap allocations!)
    std::vector<std::vector<double>> W_grid;
    std::vector<fesm_fft::cplx> buf;
    std::vector<fesm_fft::cplx> buf_T;
    std::vector<fesm_fft::cplx> fft_scratch;
    int thread_init_err = 0;
    try {
      W_grid.assign(static_cast<size_t>(L), std::vector<double>(static_cast<size_t>(Npad)));
      buf.resize(static_cast<size_t>(Npad));
      if (P_h > 1 && P_w > 1) buf_T.resize(static_cast<size_t>(Npad));
      fft_scratch.resize(max_1d_scratch);
    } catch (const std::bad_alloc&) {
      thread_init_err = 1;
    } catch (...) {
      thread_init_err = 2;
    }

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int rep = 0; rep < n_rep; ++rep) {
      if (thread_init_err != 0) {
        worker_err[static_cast<size_t>(rep)] = thread_init_err;
        continue;
      }
      try {
        Xoshiro256 rng(mix_tuple_seed(static_cast<uint64_t>(seed), 0xA14BULL,
                                      static_cast<uint64_t>(rep + 1), static_cast<uint64_t>(L)));
        // Draw L independent real standard normal grids (automatic Hermitian symmetry!)
        for (int a = 0; a < L; ++a) {
          double* wa = W_grid[static_cast<size_t>(a)].data();
          for (int64_t k = 0; k < Npad; ++k) wa[k] = rng.next_normal();
        }

        double* mat_out = out_ptrs[static_cast<size_t>(rep)];
        for (int a = 0; a < L; ++a) {
          // Correlate pointwise via lower-triangular Cholesky factor L_chol
          for (int64_t k = 0; k < Npad; ++k) {
            double z = 0.0;
            for (int b = 0; b <= a; ++b) {
              z += Lc[static_cast<size_t>(b) * static_cast<size_t>(L) + static_cast<size_t>(a)] *
                   W_grid[static_cast<size_t>(b)][static_cast<size_t>(k)];
            }
            buf[static_cast<size_t>(k)] = fesm_fft::cplx(z, 0.0);
          }
          fesm_fft::fft2d_execute_1t(buf, P_h, P_w, plan_w_fwd, *plan_h_fwd, buf_T, fft_scratch);
          const double* sqa = sq_ptrs[static_cast<size_t>(a)];
          for (int64_t k = 0; k < Npad; ++k) buf[static_cast<size_t>(k)] *= sqa[k];
          fesm_fft::fft2d_execute_1t(buf, P_h, P_w, plan_w_inv, *plan_h_inv, buf_T, fft_scratch);

          double* dst = mat_out + static_cast<int64_t>(a) * Nobs;
          for (int r = 0; r < H; ++r) {
            for (int c = 0; c < W; ++c) {
              dst[static_cast<int64_t>(r) * W + c] =
                  buf[static_cast<size_t>(static_cast<int64_t>(r) * P_w + c)].real();
            }
          }
        }
      } catch (const std::bad_alloc&) {
        worker_err[static_cast<size_t>(rep)] = 1;
      } catch (...) {
        worker_err[static_cast<size_t>(rep)] = 2;
      }
    }
  }
  for (int rep = 0; rep < n_rep; ++rep) {
    if (worker_err[static_cast<size_t>(rep)] == 1) stop("nlmr_simulate_spectral_cpp(): memory allocation failed in replicate %d.", rep + 1);
    if (worker_err[static_cast<size_t>(rep)] != 0) stop("nlmr_simulate_spectral_cpp(): unexpected worker failure in replicate %d.", rep + 1);
  }

  return out;
}

// =============================================================================
// 3. Deterministic Empirical Semivariogram (Stratified Subsample for Large Grids)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List nlmr_empirical_variogram_cpp(const NumericVector& x,
                                  const NumericVector& y,
                                  const NumericVector& z,
                                  double max_lag,
                                  int n_lags,
                                  int max_sample,
                                  bool is_lonlat) {
  const int n = x.size();
  if (y.size() != n || z.size() != n) stop("`x`, `y`, and `z` must have equal length.");
  if (n < 4) stop("At least 4 valid cells are required for empirical variogram.");
  if (!std::isfinite(max_lag) || max_lag <= 0.0) stop("`max_lag` must be finite and positive.");
  if (n_lags < 1) stop("`n_lags` must be >= 1.");
  if (max_sample < 2) stop("`max_sample` must be >= 2.");
  const double* xp_chk = REAL(x);
  const double* yp_chk = REAL(y);
  const double* zp_chk = REAL(z);
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(xp_chk[i]) || !std::isfinite(yp_chk[i]) || !std::isfinite(zp_chk[i])) {
      stop("`x`, `y`, and `z` must contain finite numeric values.");
    }
    if (is_lonlat && (yp_chk[i] < -90.0 || yp_chk[i] > 90.0)) {
      stop("Geographic latitudes in `y` must lie within [-90, 90] degrees.");
    }
  }
  const int nbins = std::max(3, n_lags);
  const double bw = max_lag / static_cast<double>(nbins);

  // Deterministic evenly spaced index subsample when n > max_sample
  std::vector<int> idx;
  if (n <= max_sample) {
    idx.resize(static_cast<size_t>(n));
    std::iota(idx.begin(), idx.end(), 0);
  } else {
    idx.reserve(static_cast<size_t>(max_sample));
    const double step = static_cast<double>(n - 1) / static_cast<double>(max_sample - 1);
    for (int i = 0; i < max_sample; ++i) {
      idx.push_back(std::min(n - 1, static_cast<int>(std::llround(i * step))));
    }
  }

  const int m = static_cast<int>(idx.size());
  const double* xp = REAL(x);
  const double* yp = REAL(y);
  const double* zp = REAL(z);

  std::vector<double> sum_d(static_cast<size_t>(nbins), 0.0);
  std::vector<double> sum_g(static_cast<size_t>(nbins), 0.0);
  std::vector<double> cnt(static_cast<size_t>(nbins), 0.0);

  for (int a = 0; a < m; ++a) {
    const int ia = idx[static_cast<size_t>(a)];
    const double xa = xp[ia], ya = yp[ia], za = zp[ia];
    for (int b = a + 1; b < m; ++b) {
      const int ib = idx[static_cast<size_t>(b)];
      const double d = pair_dist_m(xa, ya, xp[ib], yp[ib], is_lonlat);
      if (d <= 0.0 || d > max_lag) continue;
      int bin = static_cast<int>(d / bw);
      if (bin >= nbins) bin = nbins - 1;
      const double diff = za - zp[ib];
      sum_d[static_cast<size_t>(bin)] += d;
      sum_g[static_cast<size_t>(bin)] += 0.5 * diff * diff;
      cnt[static_cast<size_t>(bin)] += 1.0;
    }
  }

  NumericVector lag_v(nbins), gamma_v(nbins), n_pairs_v(nbins);
  for (int b = 0; b < nbins; ++b) {
    n_pairs_v[b] = cnt[static_cast<size_t>(b)];
    if (cnt[static_cast<size_t>(b)] > 0.0) {
      lag_v[b] = sum_d[static_cast<size_t>(b)] / cnt[static_cast<size_t>(b)];
      gamma_v[b] = sum_g[static_cast<size_t>(b)] / cnt[static_cast<size_t>(b)];
    } else {
      lag_v[b] = (b + 0.5) * bw;
      gamma_v[b] = NA_REAL;
    }
  }
  return List::create(Named("lag") = lag_v, Named("gamma") = gamma_v, Named("n_pairs") = n_pairs_v);
}

// =============================================================================
// 4. Fast C++17 OpenMP Voronoi Patch Mosaic Neutral Landscapes (1T == NT)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List nlmr_voronoi_mosaic_cpp(int H, int W, double dx, double dy,
                             int n_patches, int n_layers, int n_rep,
                             int seed, int n_threads) {
  if (H < 1 || W < 1 || n_layers < 1 || n_rep < 1 || n_threads < 1 || n_patches < 1 ||
      !std::isfinite(dx) || !std::isfinite(dy) || dx <= 0.0 || dy <= 0.0) {
    stop("Invalid grid, spacing, patch, layer, replicate, or thread arguments in nlmr_voronoi_mosaic_cpp().");
  }
  const int64_t h64 = static_cast<int64_t>(H);
  const int64_t w64 = static_cast<int64_t>(W);
  if (h64 > std::numeric_limits<int64_t>::max() / w64) {
    stop("Grid dimensions `H * W` exceed 64-bit integer limits.");
  }
  const int64_t Nobs = h64 * w64;
  if (Nobs > static_cast<int64_t>(std::numeric_limits<int>::max()) ||
      Nobs > static_cast<int64_t>(R_XLEN_T_MAX) / static_cast<int64_t>(n_layers)) {
    stop("Voronoi mosaic output matrix `H * W * n_layers` exceeds supported size.");
  }
  const int np = std::max(2, n_patches);
  const double xmax = static_cast<double>(W) * dx;
  const double ymax = static_cast<double>(H) * dy;

  std::vector<std::vector<double>> rep_out(static_cast<size_t>(n_rep));
#ifdef _OPENMP
  const int nt = n_rep == 1 ? 1 : std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
  for (int rep = 0; rep < n_rep; ++rep) {
    if (failed.load(std::memory_order_relaxed)) continue;
    try {
      Xoshiro256 rng(mix_tuple_seed(static_cast<uint64_t>(seed), 0xB05AULL,
                                    static_cast<uint64_t>(rep + 1), static_cast<uint64_t>(np)));
      std::vector<double> mat_out(static_cast<size_t>(Nobs) * static_cast<size_t>(n_layers), 0.0);
      std::vector<double> sx(static_cast<size_t>(np)), sy(static_cast<size_t>(np)), sval(static_cast<size_t>(np));
      for (int lyr = 0; lyr < n_layers; ++lyr) {
        for (int p = 0; p < np; ++p) {
          sx[static_cast<size_t>(p)] = rng.next_u01() * xmax;
          sy[static_cast<size_t>(p)] = rng.next_u01() * ymax;
          sval[static_cast<size_t>(p)] = rng.next_normal();
        }
        double* dst = mat_out.data() + static_cast<int64_t>(lyr) * Nobs;
        for (int r = 0; r < H; ++r) {
          const double py = (static_cast<double>(r) + 0.5) * dy;
          for (int c = 0; c < W; ++c) {
            const double px = (static_cast<double>(c) + 0.5) * dx;
            double best_d2 = std::numeric_limits<double>::infinity();
            int best_p = 0;
            for (int p = 0; p < np; ++p) {
              const double ddx = px - sx[static_cast<size_t>(p)];
              const double ddy = py - sy[static_cast<size_t>(p)];
              const double d2 = ddx * ddx + ddy * ddy;
              if (d2 < best_d2) { best_d2 = d2; best_p = p; }
            }
            dst[static_cast<int64_t>(r) * W + c] = sval[static_cast<size_t>(best_p)];
          }
        }
      }
      rep_out[static_cast<size_t>(rep)] = std::move(mat_out);
    } catch (...) {
      failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(nlmr_voronoi_exc)
#endif
      {
        if (!eptr) eptr = std::current_exception();
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  List out(n_rep);
  for (int rep = 0; rep < n_rep; ++rep) {
    NumericMatrix M(static_cast<int>(Nobs), n_layers);
    std::copy(rep_out[static_cast<size_t>(rep)].begin(), rep_out[static_cast<size_t>(rep)].end(), REAL(M));
    out[rep] = M;
  }
  return out;
}
