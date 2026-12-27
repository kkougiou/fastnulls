#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstddef>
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

// Master-thread-only wrapper around base-R LAPACK dsyevd (ascending eigenvalues).
// MUST NEVER be called inside an OpenMP parallel region.
static void lapack_dsyevd_sym(std::vector<double>& A, int n, std::vector<double>& evals) {
  evals.assign(static_cast<size_t>(n), 0.0);
  if (n <= 0) return;
  if (n == 1) {
    evals[0] = A[0];
    A[0] = 1.0;
    return;
  }
  int lda = n;
  int lwork = -1;
  int liwork = -1;
  int info = 0;
  double wkopt = 0.0;
  int iwkopt = 0;
  const char jobz = 'V';
  const char uplo = 'U';
  F77_CALL(dsyevd)(&jobz, &uplo, &n, A.data(), &lda, evals.data(),
                   &wkopt, &lwork, &iwkopt, &liwork, &info FCONE FCONE);
  if (info != 0) stop("LAPACK dsyevd workspace query failed with info = %d.", info);
  const double max_int_d = static_cast<double>(std::numeric_limits<int>::max() - 1);
  if (!std::isfinite(wkopt) || wkopt < 0.0 || wkopt > max_int_d) {
    stop("LAPACK dsyevd required workspace exceeds 32-bit integer interface limit for n = %d.", n);
  }
  if (iwkopt < 0) {
    stop("LAPACK dsyevd returned invalid integer workspace size (%d) for n = %d.", iwkopt, n);
  }
  lwork = std::max(1, static_cast<int>(wkopt) + 1);
  liwork = std::max(1, iwkopt);
  std::vector<double> work(static_cast<size_t>(lwork), 0.0);
  std::vector<int> iwork(static_cast<size_t>(liwork), 0);
  F77_CALL(dsyevd)(&jobz, &uplo, &n, A.data(), &lda, evals.data(),
                   work.data(), &lwork, iwork.data(), &liwork, &info FCONE FCONE);
  if (info != 0) stop("LAPACK dsyevd eigendecomposition failed with info = %d.", info);
}

// Validate CSR spatial graph contract before indexing pointers
static void validate_csr_graph(const IntegerVector& row_ptr,
                               const IntegerVector& col_idx,
                               const NumericVector& w_val,
                               int n,
                               double s0) {
  if (n < 2) stop("Spatial graph requires at least 2 valid sites.");
  if (!std::isfinite(s0) || s0 <= 0.0) stop("Spatial weights sum S0 must be finite and strictly positive.");
  if (row_ptr.size() != static_cast<R_xlen_t>(n) + 1) {
    stop("Invalid CSR graph: `row_ptr` length (%lld) must equal n + 1 (%d).",
         static_cast<long long>(row_ptr.size()), n + 1);
  }
  if (col_idx.size() != w_val.size()) {
    stop("Invalid CSR graph: `col_idx` and `w_val` lengths must match.");
  }
  const int* rp = INTEGER(row_ptr);
  const int* ci = INTEGER(col_idx);
  const double* wv = REAL(w_val);
  const R_xlen_t nnz = col_idx.size();
  if (rp[0] != 0) stop("Invalid CSR graph: `row_ptr[1]` must be 0.");
  for (int i = 0; i < n; ++i) {
    if (rp[i] == NA_INTEGER || rp[i + 1] == NA_INTEGER || rp[i + 1] < rp[i]) {
      stop("Invalid CSR graph: `row_ptr` must be non-decreasing finite integers.");
    }
  }
  if (static_cast<R_xlen_t>(rp[n]) != nnz) {
    stop("Invalid CSR graph: `row_ptr[n + 1]` (%d) must equal `length(col_idx)` (%lld).",
         rp[n], static_cast<long long>(nnz));
  }
  for (R_xlen_t e = 0; e < nnz; ++e) {
    if (ci[e] == NA_INTEGER || ci[e] < 0 || ci[e] >= n) {
      stop("Invalid CSR graph: `col_idx` contains out-of-range vertex index.");
    }
    if (!std::isfinite(wv[e])) {
      stop("Invalid CSR graph: `w_val` contains non-finite edge weights.");
    }
  }
}

// Canonicalise eigenvector signs so largest-|entry| is strictly positive
static void canonicalize_col_signs(std::vector<double>& V, int64_t nrow, int ncol) {
  for (int j = 0; j < ncol; ++j) {
    const int64_t off = static_cast<int64_t>(j) * nrow;
    int64_t best_i = 0;
    double best_a = -1.0;
    for (int64_t i = 0; i < nrow; ++i) {
      double a = std::fabs(V[static_cast<size_t>(off + i)]);
      if (a > best_a + 1e-15) {
        best_a = a;
        best_i = i;
      }
    }
    if (best_a > 0.0 && V[static_cast<size_t>(off + best_i)] < 0.0) {
      for (int64_t i = 0; i < nrow; ++i) V[static_cast<size_t>(off + i)] = -V[static_cast<size_t>(off + i)];
    }
  }
}

// Zero-allocation single-threaded fixed-chunk sum & dot bit-identical to fixed_chunk_sum/dot(..., 1024).
// Safe and noexcept inside outer OpenMP parallel regions (zero nested OMP, zero heap allocation).
static inline double fixed_chunk_sum_1t(const double* a, int64_t n,
                                        int64_t chunk = 1024) noexcept {
  if (n <= 0) return 0.0;
  double total = 0.0;
  for (int64_t i0 = 0; i0 < n; i0 += chunk) {
    const int64_t i1 = std::min(n, i0 + chunk);
    double s = 0.0;
    for (int64_t i = i0; i < i1; ++i) s += a[i];
    total += s;
  }
  return total;
}

static inline double fixed_chunk_dot_1t(const double* a, const double* b, int64_t n,
                                        int64_t chunk = 1024) noexcept {
  if (n <= 0) return 0.0;
  double total = 0.0;
  for (int64_t i0 = 0; i0 < n; i0 += chunk) {
    const int64_t i1 = std::min(n, i0 + chunk);
    double s = 0.0;
    for (int64_t i = i0; i < i1; ++i) s += a[i] * b[i];
    total += s;
  }
  return total;
}

// Apply CSR Moran operator y = (N / S0) * H * W_s * H * x (zero double normalization!)
static void csr_moran_matvec(const int* row_ptr, const int* col_idx, const double* w_val,
                             int64_t n, double scale_n_over_s0,
                             const double* x, double* y, std::vector<double>& tmp,
                             int n_threads) {
  const int nt = (n >= 32768 && n_threads > 1) ? n_threads : 1;
  const double mean_x = ((nt > 1) ? fixed_chunk_sum(x, n, nt) : fixed_chunk_sum_1t(x, n)) / static_cast<double>(n);
  if (static_cast<int64_t>(tmp.size()) < n) tmp.resize(static_cast<size_t>(n));
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
  for (int64_t i = 0; i < n; ++i) tmp[static_cast<size_t>(i)] = x[i] - mean_x;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
  for (int64_t i = 0; i < n; ++i) {
    const int p0 = row_ptr[i];
    const int p1 = row_ptr[i + 1];
    double s = 0.0;
    for (int k = p0; k < p1; ++k) {
      s += w_val[k] * tmp[static_cast<size_t>(col_idx[k])];
    }
    y[i] = s * scale_n_over_s0;
  }

  const double mean_y = ((nt > 1) ? fixed_chunk_sum(y, n, nt) : fixed_chunk_sum_1t(y, n)) / static_cast<double>(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
  for (int64_t i = 0; i < n; ++i) y[i] -= mean_y;
}

// Compute exact Moran's I for a matrix X (n x p column-major) under CSR W_s
static std::vector<double> csr_morans_i(const int* row_ptr, const int* col_idx, const double* w_val,
                                        int64_t n, double s0, const double* X, int p, int n_threads) {
  std::vector<double> out(static_cast<size_t>(p), NA_REAL);
  if (n < 2 || s0 <= 0.0) return out;
  const double scale = static_cast<double>(n) / s0;
  std::vector<double> xc(static_cast<size_t>(n));
  std::vector<double> wx(static_cast<size_t>(n));
  std::vector<double> tmp(static_cast<size_t>(n));
  for (int j = 0; j < p; ++j) {
    const double* col = X + static_cast<int64_t>(j) * n;
    const double mu = fixed_chunk_sum(col, n, n_threads) / static_cast<double>(n);
    for (int64_t i = 0; i < n; ++i) xc[static_cast<size_t>(i)] = col[i] - mu;
    const double denom = fixed_chunk_dot(xc.data(), xc.data(), n, n_threads);
    if (!std::isfinite(denom) || denom <= 0.0) {
      out[static_cast<size_t>(j)] = NA_REAL;
      continue;
    }
    csr_moran_matvec(row_ptr, col_idx, w_val, n, scale, xc.data(), wx.data(), tmp, n_threads);
    const double num = fixed_chunk_dot(xc.data(), wx.data(), n, n_threads);
    out[static_cast<size_t>(j)] = num / denom;
  }
  return out;
}

// Exact Householder reflection mapping e_0 <-> 1/sqrt(N) for exact 1^perp deflation
struct OnePerpDeflator {
  int64_t n;
  std::vector<double> h; // unit Householder vector (length n)

  explicit OnePerpDeflator(int64_t n_in) : n(n_in), h(static_cast<size_t>(n_in), 0.0) {
    if (n_in <= 1) return;
    const double inv_sq = 1.0 / std::sqrt(static_cast<double>(n_in));
    h[0] = inv_sq - 1.0;
    for (int64_t i = 1; i < n_in; ++i) h[static_cast<size_t>(i)] = inv_sq;
    double nrm = std::sqrt(fixed_chunk_dot(h.data(), h.data(), n_in, 1));
    if (nrm > 0.0) {
      for (int64_t i = 0; i < n_in; ++i) h[static_cast<size_t>(i)] /= nrm;
    }
  }

  // Apply Q = I - 2 h h^T in-place to vector v of length n (Q is symmetric orthogonal!)
  void apply(double* v) const noexcept {
    if (n <= 1) return;
    double dot = 0.0;
    for (int64_t i = 0; i < n; ++i) dot += h[static_cast<size_t>(i)] * v[i];
    const double s = 2.0 * dot;
    for (int64_t i = 0; i < n; ++i) v[i] -= s * h[static_cast<size_t>(i)];
  }
};

// Apply MSR modal randomization to coefficient matrix C (K x p column-major)
// msr_type: 0 = singleton (exact I), 1 = pair (consecutive pairs + random odd singleton), 2 = triplet (univariate only!)
static double apply_msr_modal_transform(std::vector<double>& C,
                                        const std::vector<double>& evals,
                                        int K, int p, int msr_type,
                                        Xoshiro256& rng) {
  double max_pair_gap_bound = 0.0;
  if (K <= 0 || p <= 0) return 0.0;

  if (msr_type == 0) {
    // Singleton: shared random sign flip per mode across all p columns
    for (int k = 0; k < K; ++k) {
      if (rng.next_u64() & 1ULL) {
        for (int j = 0; j < p; ++j) {
          C[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(k)] =
              -C[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(k)];
        }
      }
    }
    return 0.0;
  }

  if (msr_type == 1) {
    // Pair: match adespatial::cutbypair (random odd leftover gets singleton sign)
    int odd_idx = -1;
    std::vector<int> idx;
    idx.reserve(static_cast<size_t>(K));
    if (K % 2 == 1) {
      odd_idx = static_cast<int>(rng.next_below(static_cast<uint64_t>(K)));
    }
    for (int k = 0; k < K; ++k) {
      if (k != odd_idx) idx.push_back(k);
    }
    if (odd_idx >= 0 && (rng.next_u64() & 1ULL)) {
      for (int j = 0; j < p; ++j) {
        C[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(odd_idx)] =
            -C[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(odd_idx)];
      }
    }
    // Track per-column total energy for exact gap bound
    std::vector<double> col_en(static_cast<size_t>(p), 0.0);
    std::vector<double> col_bnd(static_cast<size_t>(p), 0.0);
    for (int j = 0; j < p; ++j) {
      double e = 0.0;
      for (int k = 0; k < K; ++k) {
        double v = C[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(k)];
        e += v * v;
      }
      col_en[static_cast<size_t>(j)] = std::max(1e-24, e);
    }
    const size_t n_pairs = idx.size() / 2;
    for (size_t b = 0; b < n_pairs; ++b) {
      const int a = idx[2 * b];
      const int c = idx[2 * b + 1];
      const double theta = 2.0 * kPi * rng.next_u01();
      const double ct = std::cos(theta);
      const double st = std::sin(theta);
      const double refl = (rng.next_u64() & 1ULL) ? -1.0 : 1.0;
      const double gap = std::fabs(evals[static_cast<size_t>(a)] - evals[static_cast<size_t>(c)]);
      for (int j = 0; j < p; ++j) {
        const size_t off = static_cast<size_t>(j) * static_cast<size_t>(K);
        const double ca = C[off + static_cast<size_t>(a)];
        const double cc = C[off + static_cast<size_t>(c)];
        const double pair_e = ca * ca + cc * cc;
        col_bnd[static_cast<size_t>(j)] += gap * pair_e * std::fabs(st) / col_en[static_cast<size_t>(j)];
        C[off + static_cast<size_t>(a)] = ct * ca - st * cc;
        C[off + static_cast<size_t>(c)] = refl * (st * ca + ct * cc);
      }
    }
    for (int j = 0; j < p; ++j) max_pair_gap_bound = std::max(max_pair_gap_bound, col_bnd[static_cast<size_t>(j)]);
    return max_pair_gap_bound;
  }

  // msr_type == 2: exact univariate triplet conservation of both E = sum c^2 and M = sum lambda*c^2
  // (Wagner & Dray 2015, p == 1 strictly validated in R wrapper)
  int k = 0;
  while (k + 2 < K) {
    const int i0 = k;
    const int i1 = k + 1;
    const int i2 = k + 2;
    // evals are sorted descending: l0 >= l1 >= l2
    const double l0 = evals[static_cast<size_t>(i0)];
    const double l1 = evals[static_cast<size_t>(i1)];
    const double l2 = evals[static_cast<size_t>(i2)];
    const double c0 = C[static_cast<size_t>(i0)];
    const double c1 = C[static_cast<size_t>(i1)];
    const double c2 = C[static_cast<size_t>(i2)];
    const double E = c0 * c0 + c1 * c1 + c2 * c2;
    const double M = l0 * c0 * c0 + l1 * c1 * c1 + l2 * c2 * c2;
    if (E > 1e-24) {
      const double span = l0 - l2;
      if (span <= 1e-12) {
        // Degenerate triplet: uniform random 3D point on sphere of radius sqrt(E)
        double g0 = rng.next_normal(), g1 = rng.next_normal(), g2 = rng.next_normal();
        double gn = std::sqrt(g0 * g0 + g1 * g1 + g2 * g2);
        if (gn > 1e-15) {
          double r = std::sqrt(E) / gn;
          C[static_cast<size_t>(i0)] = g0 * r;
          C[static_cast<size_t>(i1)] = g1 * r;
          C[static_cast<size_t>(i2)] = g2 * r;
        }
      } else {
        double t_max = E;
        if (l1 - l2 > 1e-15) t_max = std::min(t_max, std::max(0.0, (M - l2 * E) / (l1 - l2)));
        if (l0 - l1 > 1e-15) t_max = std::min(t_max, std::max(0.0, (l0 * E - M) / (l0 - l1)));
        const double t_new = t_max * rng.next_u01();
        double x0_sq = std::max(0.0, ((M - l2 * E) - (l1 - l2) * t_new) / span);
        double x2_sq = std::max(0.0, ((l0 * E - M) - (l0 - l1) * t_new) / span);
        double s0 = (rng.next_u64() & 1ULL) ? -1.0 : 1.0;
        double s1 = (rng.next_u64() & 1ULL) ? -1.0 : 1.0;
        double s2 = (rng.next_u64() & 1ULL) ? -1.0 : 1.0;
        C[static_cast<size_t>(i0)] = s0 * std::sqrt(x0_sq);
        C[static_cast<size_t>(i1)] = s1 * std::sqrt(std::max(0.0, t_new));
        C[static_cast<size_t>(i2)] = s2 * std::sqrt(x2_sq);
      }
    }
    k += 3;
  }
  // Handle remaining 1 or 2 modes with exact singleton signs
  for (; k < K; ++k) {
    if (rng.next_u64() & 1ULL) C[static_cast<size_t>(k)] = -C[static_cast<size_t>(k)];
  }
  return 0.0;
}

// Generate exact Haar-uniform orthogonal residual frame U* (n x r_eff) inside {1, V_K}^perp.
// Cache-blocked in 2048-row tiles carrying running scalar accumulators in strict i = 0..n-1 order
// and strictly respecting sequential column/retry/DGKS dependencies.
static void generate_haar_orthogonal_frame(std::vector<double>& U_star,
                                           std::vector<double>& u,
                                           std::vector<double>& coeff_k,
                                           std::vector<double>& coeff_u,
                                           const double* V_K,
                                           int64_t n, int K, int r_eff,
                                           Xoshiro256& rng) {
  if (r_eff <= 0 || n <= 0) return;
  const size_t need_u_star = static_cast<size_t>(n) * static_cast<size_t>(r_eff);
  if (U_star.size() < need_u_star) U_star.resize(need_u_star);
  if (u.size() < static_cast<size_t>(n)) u.resize(static_cast<size_t>(n));
  if (coeff_k.size() < static_cast<size_t>(std::max(1, K))) coeff_k.resize(static_cast<size_t>(std::max(1, K)));
  if (coeff_u.size() < static_cast<size_t>(r_eff)) coeff_u.resize(static_cast<size_t>(r_eff));

  constexpr int64_t kTileRow = 2048;

  for (int a = 0; a < r_eff; ++a) {
    bool ok = false;
    for (int att = 0; att < 6 && !ok; ++att) {
      double mu = 0.0;
      for (int64_t i = 0; i < n; ++i) {
        const double g = rng.next_normal();
        u[static_cast<size_t>(i)] = g;
        mu += g;
      }
      mu /= static_cast<double>(n);

      double nrm2 = 0.0;
      // Two-pass DGKS projection onto {1, V_K, u_0..u_{a-1}}^perp (strict i = 0..n-1 order!)
      for (int pass = 0; pass < 2; ++pass) {
        if (K > 0) std::fill(coeff_k.begin(), coeff_k.begin() + K, 0.0);
        for (int64_t i0 = 0; i0 < n; i0 += kTileRow) {
          const int64_t i1 = std::min(n, i0 + kTileRow);
          for (int64_t i = i0; i < i1; ++i) u[static_cast<size_t>(i)] -= mu;
          for (int k = 0; k < K; ++k) {
            const double* vk = V_K + static_cast<int64_t>(k) * n;
            double d = coeff_k[static_cast<size_t>(k)];
            for (int64_t i = i0; i < i1; ++i) d += vk[i] * u[static_cast<size_t>(i)];
            coeff_k[static_cast<size_t>(k)] = d;
          }
        }

        if (a > 0) std::fill(coeff_u.begin(), coeff_u.begin() + a, 0.0);
        for (int64_t i0 = 0; i0 < n; i0 += kTileRow) {
          const int64_t i1 = std::min(n, i0 + kTileRow);
          for (int k = 0; k < K; ++k) {
            const double* vk = V_K + static_cast<int64_t>(k) * n;
            const double d = coeff_k[static_cast<size_t>(k)];
            for (int64_t i = i0; i < i1; ++i) u[static_cast<size_t>(i)] -= d * vk[i];
          }
          for (int b = 0; b < a; ++b) {
            const double* ub = U_star.data() + static_cast<int64_t>(b) * n;
            double d = coeff_u[static_cast<size_t>(b)];
            for (int64_t i = i0; i < i1; ++i) d += ub[i] * u[static_cast<size_t>(i)];
            coeff_u[static_cast<size_t>(b)] = d;
          }
        }

        double acc = 0.0;
        for (int64_t i0 = 0; i0 < n; i0 += kTileRow) {
          const int64_t i1 = std::min(n, i0 + kTileRow);
          for (int b = 0; b < a; ++b) {
            const double* ub = U_star.data() + static_cast<int64_t>(b) * n;
            const double d = coeff_u[static_cast<size_t>(b)];
            for (int64_t i = i0; i < i1; ++i) u[static_cast<size_t>(i)] -= d * ub[i];
          }
          if (pass == 0) {
            for (int64_t i = i0; i < i1; ++i) acc += u[static_cast<size_t>(i)];
          } else {
            for (int64_t i = i0; i < i1; ++i) acc += u[static_cast<size_t>(i)] * u[static_cast<size_t>(i)];
          }
        }
        if (pass == 0) {
          mu = acc / static_cast<double>(n);
        } else {
          nrm2 = acc;
        }
      }

      if (nrm2 > 1e-20) {
        const double inv_nrm = 1.0 / std::sqrt(nrm2);
        double* dst = U_star.data() + static_cast<int64_t>(a) * n;
        for (int64_t i = 0; i < n; ++i) dst[i] = u[static_cast<size_t>(i)] * inv_nrm;
        ok = true;
      }
    }
    if (!ok) {
      double* dst = U_star.data() + static_cast<int64_t>(a) * n;
      std::fill(dst, dst + n, 0.0);
    }
  }
}

// Rank-remap column x_sim to exact sorted quantiles of x_obs (breaking ties deterministically by index),
// reusing caller-supplied index scratch buffer.
static void rank_remap_column(double* x_sim, const std::vector<double>& obs_sorted,
                              int64_t n, std::vector<int64_t>& ord) {
  if (static_cast<int64_t>(ord.size()) < n) ord.resize(static_cast<size_t>(n));
  std::iota(ord.begin(), ord.begin() + static_cast<ptrdiff_t>(n), 0);
  std::stable_sort(ord.begin(), ord.begin() + static_cast<ptrdiff_t>(n), [&](int64_t a, int64_t b) {
    return x_sim[a] < x_sim[b];
  });
  for (int64_t r = 0; r < n; ++r) {
    x_sim[ord[static_cast<size_t>(r)]] = obs_sorted[static_cast<size_t>(r)];
  }
}

}  // namespace

// =============================================================================
// 1. Exact 1^perp-Deflated Dense MEM Basis via Master-Thread LAPACK
// =============================================================================
// [[Rcpp::export(rng = false)]]
List msr_exact_basis_cpp(const IntegerVector& row_ptr,
                         const IntegerVector& col_idx,
                         const NumericVector& w_val,
                         int n,
                         double s0) {
  if (n < 2) stop("Exact MEM requires at least 2 valid sites.");
  validate_csr_graph(row_ptr, col_idx, w_val, n, s0);
  const int64_t n64 = static_cast<int64_t>(n);
  if (n64 > std::numeric_limits<int64_t>::max() / n64 ||
      static_cast<uint64_t>(n64) * static_cast<uint64_t>(n64) > static_cast<uint64_t>(R_XLEN_T_MAX)) {
    stop("Dense exact MEM matrix `n * n` exceeds addressable memory limits.");
  }
  const int m = n - 1;
  const double scale = static_cast<double>(n) / s0;
  const int* rp = INTEGER(row_ptr);
  const int* ci = INTEGER(col_idx);
  const double* wv = REAL(w_val);

  // Build dense A = (N / S0) * H * W_s * H (column-major n x n)
  std::vector<double> A_full(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0);
  std::vector<double> row_sums(static_cast<size_t>(n), 0.0);
  double grand = 0.0;
  for (int i = 0; i < n; ++i) {
    double rs = 0.0;
    for (int k = rp[i]; k < rp[i + 1]; ++k) {
      rs += wv[k];
    }
    row_sums[static_cast<size_t>(i)] = rs / static_cast<double>(n);
    grand += rs;
  }
  const double gmean = grand / (static_cast<double>(n) * static_cast<double>(n));

  for (int j = 0; j < n; ++j) {
    const double rj = row_sums[static_cast<size_t>(j)];
    const size_t col_off = static_cast<size_t>(j) * static_cast<size_t>(n);
    for (int i = 0; i < n; ++i) {
      A_full[col_off + static_cast<size_t>(i)] = (-row_sums[static_cast<size_t>(i)] - rj + gmean) * scale;
    }
  }
  for (int i = 0; i < n; ++i) {
    for (int k = rp[i]; k < rp[i + 1]; ++k) {
      int j = ci[k];
      A_full[static_cast<size_t>(j) * static_cast<size_t>(n) + static_cast<size_t>(i)] += wv[k] * scale;
    }
  }

  // Exact Householder deflation Q * A_full * Q -> drop row 0 / col 0 (exact 1^perp!)
  OnePerpDeflator defl(n);
  // Left multiply Q * A_full (column by column)
  for (int j = 0; j < n; ++j) {
    defl.apply(A_full.data() + static_cast<size_t>(j) * static_cast<size_t>(n));
  }
  // Right multiply (Q * A_full) * Q (row by row)
  std::vector<double> row_buf(static_cast<size_t>(n), 0.0);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) row_buf[static_cast<size_t>(j)] = A_full[static_cast<size_t>(j) * static_cast<size_t>(n) + static_cast<size_t>(i)];
    defl.apply(row_buf.data());
    for (int j = 0; j < n; ++j) A_full[static_cast<size_t>(j) * static_cast<size_t>(n) + static_cast<size_t>(i)] = row_buf[static_cast<size_t>(j)];
  }

  // Extract m x m deflated symmetric matrix (indices 1..n-1)
  std::vector<double> A_red(static_cast<size_t>(m) * static_cast<size_t>(m), 0.0);
  for (int j = 0; j < m; ++j) {
    for (int i = 0; i < m; ++i) {
      double a_ij = A_full[static_cast<size_t>(j + 1) * static_cast<size_t>(n) + static_cast<size_t>(i + 1)];
      double a_ji = A_full[static_cast<size_t>(i + 1) * static_cast<size_t>(n) + static_cast<size_t>(j + 1)];
      A_red[static_cast<size_t>(j) * static_cast<size_t>(m) + static_cast<size_t>(i)] = 0.5 * (a_ij + a_ji);
    }
  }

  std::vector<double> evals_asc;
  lapack_dsyevd_sym(A_red, m, evals_asc);

  // Lift eigenvectors back to R^n via Q_perp and reverse to DESCENDING eigenvalue order
  NumericVector evals_out(m);
  std::vector<double> V_desc(static_cast<size_t>(n) * static_cast<size_t>(m), 0.0);
  std::vector<double> vtmp(static_cast<size_t>(n), 0.0);
  for (int k = 0; k < m; ++k) {
    const int src = m - 1 - k;
    evals_out[k] = evals_asc[static_cast<size_t>(src)];
    vtmp[0] = 0.0;
    for (int i = 0; i < m; ++i) {
      vtmp[static_cast<size_t>(i + 1)] = A_red[static_cast<size_t>(src) * static_cast<size_t>(m) + static_cast<size_t>(i)];
    }
    defl.apply(vtmp.data());
    std::copy(vtmp.begin(), vtmp.end(), V_desc.begin() + static_cast<size_t>(k) * static_cast<size_t>(n));
  }
  canonicalize_col_signs(V_desc, n, m);

  NumericMatrix V_out(n, m);
  std::copy(V_desc.begin(), V_desc.end(), REAL(V_out));
  return List::create(Named("vectors") = V_out, Named("values") = evals_out);
}

// =============================================================================
// 2. Matrix-Free CSR Thick-Restart Block Lanczos Top-K MEM Basis
// =============================================================================
// [[Rcpp::export(rng = false)]]
List msr_lanczos_basis_cpp(const IntegerVector& row_ptr,
                           const IntegerVector& col_idx,
                           const NumericVector& w_val,
                           int n,
                           double s0,
                           int k_req,
                           int block_size = 4,
                           int max_restarts = 25,
                           double tol = 1e-8,
                           int seed = 1,
                           int n_threads = 1) {
  if (n < 3) stop("Block Lanczos requires at least 3 valid sites.");
  validate_csr_graph(row_ptr, col_idx, w_val, n, s0);
  if (k_req < 1) stop("Block Lanczos `k_req` must be >= 1.");
  if (block_size < 1) stop("Block Lanczos `block_size` must be >= 1.");
  if (n_threads < 1) stop("Block Lanczos `n_threads` must be >= 1.");
  if (!std::isfinite(tol) || tol <= 0.0) stop("Block Lanczos `tol` must be finite and strictly positive.");
  if (max_restarts < 0) stop("Block Lanczos `max_restarts` must be non-negative.");
  const int max_k = n - 1;
  const int K = std::max(1, std::min(k_req, max_k));

  // If n is small enough that full basis is cheaper & exact, route directly to exact deflated LAPACK
  if (n <= 400 || K >= max_k - 4) {
    List ex = msr_exact_basis_cpp(row_ptr, col_idx, w_val, n, s0);
    NumericMatrix V_all = ex["vectors"];
    NumericVector ev_all = ex["values"];
    NumericMatrix V_k(n, K);
    NumericVector ev_k(K);
    for (int j = 0; j < K; ++j) {
      ev_k[j] = ev_all[j];
      const double* src = REAL(V_all) + static_cast<int64_t>(j) * n;
      double* dst = REAL(V_k) + static_cast<int64_t>(j) * n;
      std::copy(src, src + n, dst);
    }
    return List::create(
      Named("vectors")      = V_k,
      Named("values")       = ev_k,
      Named("max_residual") = 0.0,
      Named("converged")    = true,
      Named("tol")          = tol,
      Named("n_restarts")   = 0,
      Named("k_requested")  = K,
      Named("k_attained")   = K
    );
  }

  const int b = std::max(1, std::min(block_size, std::min(8, max_k - K)));
  // Krylov subspace cap m_max (always >= K + 2*b and <= max_k)
  const int m_max = std::min(max_k, std::max(K + 4 * b, std::min(max_k, 2 * K + 24)));
  const double scale = static_cast<double>(n) / s0;
  const int* rp = INTEGER(row_ptr);
  const int* ci = INTEGER(col_idx);
  const double* wv = REAL(w_val);

  Xoshiro256 rng(mix_tuple_seed(static_cast<uint64_t>(seed), 0x1A4CULL, static_cast<uint64_t>(n), static_cast<uint64_t>(K)));

  std::vector<double> Q(static_cast<size_t>(n) * static_cast<size_t>(m_max), 0.0);
  std::vector<double> AQ(static_cast<size_t>(n) * static_cast<size_t>(m_max), 0.0);
  std::vector<double> tmp_mv(static_cast<size_t>(n), 0.0);

  // Orthonormalize vector w against 1 and Q[:, 0..cur_m-1] (twice: DGKS; parallel AXPY above L2 threshold, 0.0 ULP!)
  auto ortho_against = [&](double* w, int cur_m) -> double {
    const int nt_vec = (n >= 65536 && n_threads > 1) ? n_threads : 1;
    for (int pass = 0; pass < 2; ++pass) {
      const double mu = ((nt_vec > 1) ? fixed_chunk_sum(w, n, nt_vec) : fixed_chunk_sum_1t(w, n)) / static_cast<double>(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt_vec) if(nt_vec > 1)
#endif
      for (int i = 0; i < n; ++i) w[i] -= mu;
      for (int j = 0; j < cur_m; ++j) {
        const double* qj = Q.data() + static_cast<size_t>(j) * static_cast<size_t>(n);
        const double d = (nt_vec > 1) ? fixed_chunk_dot(qj, w, n, nt_vec) : fixed_chunk_dot_1t(qj, w, n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt_vec) if(nt_vec > 1)
#endif
        for (int i = 0; i < n; ++i) w[i] -= d * qj[i];
      }
    }
    const double nrm = std::sqrt((nt_vec > 1) ? fixed_chunk_dot(w, w, n, nt_vec) : fixed_chunk_dot_1t(w, w, n));
    if (nrm > 1e-13) {
      const double inv = 1.0 / nrm;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt_vec) if(nt_vec > 1)
#endif
      for (int i = 0; i < n; ++i) w[i] *= inv;
    }
    return nrm;
  };

  // Seed initial block of b random vectors in 1^perp
  int cur_m = 0;
  for (int j = 0; j < b; ++j) {
    double* qj = Q.data() + static_cast<size_t>(cur_m) * static_cast<size_t>(n);
    for (int attempt = 0; attempt < 10; ++attempt) {
      for (int i = 0; i < n; ++i) qj[i] = rng.next_normal();
      if (ortho_against(qj, cur_m) > 1e-10) { ++cur_m; break; }
    }
  }

  // Compute initial AQ for first cur_m columns
  for (int j = 0; j < cur_m; ++j) {
    csr_moran_matvec(rp, ci, wv, n, scale,
                     Q.data() + static_cast<size_t>(j) * static_cast<size_t>(n),
                     AQ.data() + static_cast<size_t>(j) * static_cast<size_t>(n),
                     tmp_mv, n_threads);
  }

  std::vector<double> ritz_V(static_cast<size_t>(n) * static_cast<size_t>(K), 0.0);
  std::vector<double> ritz_evals(static_cast<size_t>(K), 0.0);
  double max_res = std::numeric_limits<double>::infinity();
  bool converged = false;
  int restarts_done = 0;
  int attained_k = 0;

  // Thick-Restart Block Arnoldi/Lanczos loop (master-thread small T eigen-solve!)
  int prev_appended = b;
  for (int rst = 0; rst <= max_restarts; ++rst) {
    restarts_done = rst;
    int expand_from = (rst == 0) ? 0 : std::max(0, cur_m - std::max(1, prev_appended));

    // Expand Krylov basis in blocks up to m_max
    while (cur_m < m_max) {
      const int blk_start = expand_from;
      const int blk_end = cur_m;
      expand_from = cur_m;
      int added = 0;
      for (int src = blk_start; src < blk_end && cur_m < m_max; ++src) {
        double* q_new = Q.data() + static_cast<size_t>(cur_m) * static_cast<size_t>(n);
        const double* aq_src = AQ.data() + static_cast<size_t>(src) * static_cast<size_t>(n);
        std::copy(aq_src, aq_src + n, q_new);
        double nrm = ortho_against(q_new, cur_m);
        if (nrm <= 1e-10) {
          // Deflated direction -> inject deterministic fresh random orthogonal direction to capture degenerate clusters!
          for (int i = 0; i < n; ++i) q_new[i] = rng.next_normal();
          nrm = ortho_against(q_new, cur_m);
        }
        if (nrm > 1e-10) {
          csr_moran_matvec(rp, ci, wv, n, scale, q_new,
                           AQ.data() + static_cast<size_t>(cur_m) * static_cast<size_t>(n),
                           tmp_mv, n_threads);
          ++cur_m;
          ++added;
        }
      }
      if (added == 0) break;
    }

    // replenish with orthogonal random directions if Krylov expansion stalled below K
    for (int refill = 0; cur_m < K && refill < 3 * K; ++refill) {
      double* q_new = Q.data() + static_cast<size_t>(cur_m) * static_cast<size_t>(n);
      for (int i = 0; i < n; ++i) q_new[i] = rng.next_normal();
      if (ortho_against(q_new, cur_m) > 1e-10) {
        csr_moran_matvec(rp, ci, wv, n, scale, q_new,
                         AQ.data() + static_cast<size_t>(cur_m) * static_cast<size_t>(n),
                         tmp_mv, n_threads);
        ++cur_m;
      }
    }
    if (cur_m < 1) {
      stop("Block Lanczos failed to build a non-empty orthogonal Krylov basis.");
    }

    // Form exact Rayleigh quotient H_m = Q^T (A Q) (cur_m x cur_m symmetric)
    // Parallel over upper-triangular (i, j) pairs with 1T zero-alloc fixed_chunk_dot_1t (0.0 ULP, 1T == NT!)
    std::vector<double> H_m(static_cast<size_t>(cur_m) * static_cast<size_t>(cur_m), 0.0);
    std::vector<std::pair<int, int>> tri_pairs;
    tri_pairs.reserve(static_cast<size_t>(cur_m) * static_cast<size_t>(cur_m + 1) / 2);
    for (int j = 0; j < cur_m; ++j) {
      for (int i = 0; i <= j; ++i) tri_pairs.emplace_back(i, j);
    }
    const int64_t n_tri = static_cast<int64_t>(tri_pairs.size());
#ifdef _OPENMP
    const int nt_tri = (n_threads > 1 && n_tri >= 8 && n_tri * static_cast<int64_t>(n) >= 262144) ? n_threads : 1;
#pragma omp parallel for schedule(static) num_threads(nt_tri) if(nt_tri > 1)
#endif
    for (int64_t tidx = 0; tidx < n_tri; ++tidx) {
      const int i = tri_pairs[static_cast<size_t>(tidx)].first;
      const int j = tri_pairs[static_cast<size_t>(tidx)].second;
      const double* qi = Q.data() + static_cast<size_t>(i) * static_cast<size_t>(n);
      const double* aqj = AQ.data() + static_cast<size_t>(j) * static_cast<size_t>(n);
      const double val = fixed_chunk_dot_1t(qi, aqj, static_cast<int64_t>(n));
      H_m[static_cast<size_t>(j) * static_cast<size_t>(cur_m) + static_cast<size_t>(i)] = val;
      H_m[static_cast<size_t>(i) * static_cast<size_t>(cur_m) + static_cast<size_t>(j)] = val;
    }

    std::vector<double> ev_asc;
    lapack_dsyevd_sym(H_m, cur_m, ev_asc);

    // Guarantee k_avail <= keep_m <= cur_m BEFORE indexing Ritz pairs
    const int k_avail = std::min(K, cur_m);
    const int keep_m = std::max(k_avail, std::min(cur_m, std::min(m_max - b, K + std::max(b, 8))));
    std::vector<double> Q_next(static_cast<size_t>(n) * static_cast<size_t>(keep_m), 0.0);
    std::vector<double> AQ_next(static_cast<size_t>(n) * static_cast<size_t>(keep_m), 0.0);

    // Parallel cache-tiled Ritz basis rotation preserving strict j = 0..cur_m-1 accumulation order (0.0 ULP!)
    {
      const int64_t ritz_work = static_cast<int64_t>(n) * static_cast<int64_t>(cur_m) * static_cast<int64_t>(keep_m);
      const int nt_ritz = (n_threads > 1 && n >= 256 && ritz_work >= 262144) ? n_threads : 1;
      const int64_t n64_l = static_cast<int64_t>(n);
      const int64_t blk_sz = (nt_ritz > 1)
          ? std::min<int64_t>(2048, std::max<int64_t>(128, (n64_l + nt_ritz - 1) / nt_ritz))
          : 2048;
      const int64_t n_blks = (n64_l + blk_sz - 1) / blk_sz;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt_ritz) if(nt_ritz > 1 && n_blks >= 2)
#endif
      for (int64_t blk = 0; blk < n_blks; ++blk) {
        const int64_t i0 = blk * blk_sz;
        const int64_t i1 = std::min(n64_l, i0 + blk_sz);
        for (int j = 0; j < cur_m; ++j) {
          const double* qj = Q.data() + static_cast<size_t>(j) * static_cast<size_t>(n);
          const double* aqj = AQ.data() + static_cast<size_t>(j) * static_cast<size_t>(n);
          for (int r = 0; r < keep_m; ++r) {
            const int src_col = cur_m - 1 - r;
            const double yj = H_m[static_cast<size_t>(src_col) * static_cast<size_t>(cur_m) + static_cast<size_t>(j)];
            double* q_dst = Q_next.data() + static_cast<size_t>(r) * static_cast<size_t>(n);
            double* aq_dst = AQ_next.data() + static_cast<size_t>(r) * static_cast<size_t>(n);
            for (int64_t i = i0; i < i1; ++i) {
              q_dst[i] += yj * qj[i];
              aq_dst[i] += yj * aqj[i];
            }
          }
        }
      }
    }

    // Check exact Ritz residuals ||A v_k - lambda_k v_k||_2 for top k_avail modes
    const double scale_eig = std::max(1.0, std::fabs(ev_asc[static_cast<size_t>(cur_m - 1)]));
    max_res = 0.0;
    attained_k = k_avail;
    for (int k = 0; k < k_avail; ++k) {
      const double lam = ev_asc[static_cast<size_t>(cur_m - 1 - k)];
      ritz_evals[static_cast<size_t>(k)] = lam;
      const double* vk = Q_next.data() + static_cast<size_t>(k) * static_cast<size_t>(n);
      const double* avk = AQ_next.data() + static_cast<size_t>(k) * static_cast<size_t>(n);
      std::copy(vk, vk + n, ritz_V.data() + static_cast<size_t>(k) * static_cast<size_t>(n));
      double r2 = 0.0;
      for (int i = 0; i < n; ++i) {
        double d = avk[i] - lam * vk[i];
        r2 += d * d;
      }
      max_res = std::max(max_res, std::sqrt(r2) / scale_eig);
    }

    if ((k_avail == K && max_res <= tol) || cur_m >= max_k || k_avail < K) {
      converged = (k_avail == K && max_res <= tol);
      break;
    }

    // Prepare thick restart: copy top keep_m Ritz vectors back into Q, append residuals of worst unconverged modes
    for (int r = 0; r < keep_m; ++r) {
      std::copy(Q_next.data() + static_cast<size_t>(r) * static_cast<size_t>(n),
                Q_next.data() + static_cast<size_t>(r + 1) * static_cast<size_t>(n),
                Q.data() + static_cast<size_t>(r) * static_cast<size_t>(n));
      std::copy(AQ_next.data() + static_cast<size_t>(r) * static_cast<size_t>(n),
                AQ_next.data() + static_cast<size_t>(r + 1) * static_cast<size_t>(n),
                AQ.data() + static_cast<size_t>(r) * static_cast<size_t>(n));
    }
    cur_m = keep_m;
    // Append up to b residual vectors (from unconverged top k_avail modes) to drive rapid convergence!
    std::vector<std::pair<double, int>> res_order;
    for (int k = 0; k < k_avail; ++k) {
      const double lam = ritz_evals[static_cast<size_t>(k)];
      const double* vk = Q.data() + static_cast<size_t>(k) * static_cast<size_t>(n);
      const double* avk = AQ.data() + static_cast<size_t>(k) * static_cast<size_t>(n);
      double r2 = 0.0;
      for (int i = 0; i < n; ++i) { double d = avk[i] - lam * vk[i]; r2 += d * d; }
      res_order.emplace_back(std::sqrt(r2), k);
    }
    std::sort(res_order.begin(), res_order.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    int appended = 0;
    for (size_t idx = 0; idx < res_order.size() && appended < b && cur_m < m_max; ++idx) {
      const int k = res_order[idx].second;
      const double lam = ritz_evals[static_cast<size_t>(k)];
      const double* vk = Q.data() + static_cast<size_t>(k) * static_cast<size_t>(n);
      const double* avk = AQ.data() + static_cast<size_t>(k) * static_cast<size_t>(n);
      double* q_new = Q.data() + static_cast<size_t>(cur_m) * static_cast<size_t>(n);
      for (int i = 0; i < n; ++i) q_new[i] = avk[i] - lam * vk[i];
      if (ortho_against(q_new, cur_m) > 1e-10) {
        csr_moran_matvec(rp, ci, wv, n, scale, q_new,
                         AQ.data() + static_cast<size_t>(cur_m) * static_cast<size_t>(n),
                         tmp_mv, n_threads);
        ++cur_m;
        ++appended;
      }
    }
    prev_appended = appended;
  }

  // Final re-orthonormalize top attained_k Ritz vectors cleanly & canonicalize signs
  {
    const int nt_vec = (n >= 65536 && n_threads > 1) ? n_threads : 1;
    for (int k = 0; k < attained_k; ++k) {
      double* vk = ritz_V.data() + static_cast<size_t>(k) * static_cast<size_t>(n);
      for (int pass = 0; pass < 2; ++pass) {
        const double mu = ((nt_vec > 1) ? fixed_chunk_sum(vk, n, nt_vec) : fixed_chunk_sum_1t(vk, n)) / static_cast<double>(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt_vec) if(nt_vec > 1)
#endif
        for (int i = 0; i < n; ++i) vk[i] -= mu;
        for (int j = 0; j < k; ++j) {
          const double* vj = ritz_V.data() + static_cast<size_t>(j) * static_cast<size_t>(n);
          const double d = (nt_vec > 1) ? fixed_chunk_dot(vj, vk, n, nt_vec) : fixed_chunk_dot_1t(vj, vk, n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt_vec) if(nt_vec > 1)
#endif
          for (int i = 0; i < n; ++i) vk[i] -= d * vj[i];
        }
      }
      const double nrm = std::sqrt((nt_vec > 1) ? fixed_chunk_dot(vk, vk, n, nt_vec) : fixed_chunk_dot_1t(vk, vk, n));
      if (nrm > 1e-15) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt_vec) if(nt_vec > 1)
#endif
        for (int i = 0; i < n; ++i) vk[i] /= nrm;
      }
    }
  }
  canonicalize_col_signs(ritz_V, n, attained_k);

  NumericMatrix V_out(n, attained_k);
  NumericVector ev_out(attained_k);
  std::copy(ritz_V.begin(), ritz_V.begin() + static_cast<ptrdiff_t>(static_cast<size_t>(n) * static_cast<size_t>(attained_k)), REAL(V_out));
  for (int k = 0; k < attained_k; ++k) ev_out[k] = ritz_evals[static_cast<size_t>(k)];

  return List::create(
    Named("vectors")      = V_out,
    Named("values")       = ev_out,
    Named("max_residual") = max_res,
    Named("converged")    = converged,
    Named("tol")          = tol,
    Named("n_restarts")   = restarts_done,
    Named("k_requested")  = K,
    Named("k_attained")   = attained_k
  );
}

// =============================================================================
// 3. Draw MSR Replicates from Precomputed Basis V_K (Exact or Truncated Lanczos)
//    residual_mode: 0 = orthogonal_householder (EXACT R^T R!), 1 = fixed_conditional, 2 = none
//    query_rows: optional 0-based row subset (empty/NULL = full n rows)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List msr_draw_from_basis_cpp(const NumericMatrix& X,
                             const NumericMatrix& V_K,
                             const NumericVector& evals,
                             int n_rep,
                             int msr_type,
                             int residual_mode,
                             bool rank_remap,
                             int seed,
                             int n_threads,
                             Nullable<IntegerVector> query_rows = R_NilValue,
                             int rep_start = 0) {
  const int64_t n = static_cast<int64_t>(X.nrow());
  const int p = X.ncol();
  const int K = V_K.ncol();
  if (n < 2 || p < 1) stop("`X` must have at least 2 rows and 1 column.");
  if (V_K.nrow() != X.nrow()) stop("Basis V_K nrow must match X nrow.");
  if (evals.size() != K) stop("`evals` length (%lld) must match `ncol(V_K)` (%d).", static_cast<long long>(evals.size()), K);
  if (n_rep < 1) stop("`n_rep` must be >= 1.");
  if (rep_start < 0) stop("`rep_start` must be >= 0.");
  if (n_threads < 1) stop("`n_threads` must be >= 1.");
  if (msr_type < 0 || msr_type > 2) stop("Invalid `msr_type` code (%d); expected 0, 1, or 2.", msr_type);
  if (residual_mode < 0 || residual_mode > 2) stop("Invalid `residual_mode` code (%d); expected 0, 1, or 2.", residual_mode);
  if (msr_type == 2 && p != 1) stop("`msr_type = 'triplet'` is strictly univariate (p = 1).");
  if (n > std::numeric_limits<int64_t>::max() / static_cast<int64_t>(p) ||
      (K > 0 && n > std::numeric_limits<int64_t>::max() / static_cast<int64_t>(K))) {
    stop("Matrix dimensions in msr_draw_from_basis_cpp() exceed 64-bit budget.");
  }

  std::vector<int64_t> qrows;
  if (query_rows.isNotNull()) {
    IntegerVector qr(query_rows);
    if (qr.size() > 0) {
      qrows.resize(static_cast<size_t>(qr.size()));
      const int* qrp = INTEGER(qr);
      for (R_xlen_t i = 0; i < qr.size(); ++i) {
        if (qrp[i] == NA_INTEGER || qrp[i] < 0 || static_cast<int64_t>(qrp[i]) >= n) {
          stop("`query_rows` contains out-of-range 0-based row index (expected 0..%lld).",
               static_cast<long long>(n - 1));
        }
        qrows[static_cast<size_t>(i)] = static_cast<int64_t>(qrp[i]);
      }
    }
  }
  const bool has_query = !qrows.empty();
  const int64_t n_out = has_query ? static_cast<int64_t>(qrows.size()) : n;
  if (n_out > static_cast<int64_t>(std::numeric_limits<int>::max())) {
    stop("Requested output row count exceeds R matrix row limit.");
  }

  const double* X_ptr = REAL(X);
  const double* V_ptr = REAL(V_K);
  for (int64_t i = 0; i < n * static_cast<int64_t>(p); ++i) {
    if (!std::isfinite(X_ptr[i])) stop("`X` in msr_draw_from_basis_cpp() must contain finite values.");
  }
  for (int64_t i = 0; i < n * static_cast<int64_t>(K); ++i) {
    if (!std::isfinite(V_ptr[i])) stop("`V_K` in msr_draw_from_basis_cpp() must contain finite values.");
  }
  std::vector<double> ev(static_cast<size_t>(K));
  for (int k = 0; k < K; ++k) {
    if (!std::isfinite(evals[k])) stop("`evals` in msr_draw_from_basis_cpp() must contain finite values.");
    ev[static_cast<size_t>(k)] = evals[k];
  }

  // Center X (keep means for restoration) and project C0 = V_K^T Z, R0 = Z - V_K C0
  std::vector<double> col_means(static_cast<size_t>(p), 0.0);
  std::vector<double> Z(static_cast<size_t>(n) * static_cast<size_t>(p), 0.0);
  std::vector<std::vector<double>> obs_sorted(static_cast<size_t>(p));

  for (int j = 0; j < p; ++j) {
    const double* xj = X_ptr + static_cast<int64_t>(j) * n;
    const double mu = fixed_chunk_sum(xj, n, 1) / static_cast<double>(n);
    col_means[static_cast<size_t>(j)] = mu;
    double* zj = Z.data() + static_cast<int64_t>(j) * n;
    for (int64_t i = 0; i < n; ++i) zj[i] = xj[i] - mu;
    if (rank_remap) {
      obs_sorted[static_cast<size_t>(j)].assign(xj, xj + n);
      std::sort(obs_sorted[static_cast<size_t>(j)].begin(), obs_sorted[static_cast<size_t>(j)].end());
    }
  }

  // Blocked 1024-chunk C0 = V_K^T Z (exact fixed_chunk_dot 1024-chunk partials, 1 DRAM sweep of V_K!)
  std::vector<double> C0(static_cast<size_t>(K) * static_cast<size_t>(p), 0.0);
  {
    constexpr int64_t kDotChunk = 1024;
    const int64_t n_chunks = (n + kDotChunk - 1) / kDotChunk;
#ifdef _OPENMP
    const int nt_proj = (n_threads > 1 && K >= 8 && n >= 2048) ? n_threads : 1;
#pragma omp parallel for schedule(static) num_threads(nt_proj) if(nt_proj > 1)
#endif
    for (int k = 0; k < K; ++k) {
      const double* vk = V_ptr + static_cast<int64_t>(k) * n;
      for (int64_t c = 0; c < n_chunks; ++c) {
        const int64_t i0 = c * kDotChunk;
        const int64_t i1 = std::min(n, i0 + kDotChunk);
        for (int j = 0; j < p; ++j) {
          const double* zj = Z.data() + static_cast<int64_t>(j) * n;
          double s = 0.0;
          for (int64_t i = i0; i < i1; ++i) s += vk[i] * zj[i];
          C0[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(k)] += s;
        }
      }
    }
  }

  // Cache-tiled R0 = Z - V_K C0 (exact k = 0..K-1 order per element, 1 DRAM sweep of V_K!)
  std::vector<double> R0 = Z;
  {
    constexpr int64_t kTileRow = 2048;
    const int64_t n_tiles = (n + kTileRow - 1) / kTileRow;
#ifdef _OPENMP
    const int nt_res = (n_threads > 1 && n_tiles >= 2 && K >= 4) ? n_threads : 1;
#pragma omp parallel for schedule(static) num_threads(nt_res) if(nt_res > 1)
#endif
    for (int64_t ti = 0; ti < n_tiles; ++ti) {
      const int64_t i0 = ti * kTileRow;
      const int64_t i1 = std::min(n, i0 + kTileRow);
      for (int k = 0; k < K; ++k) {
        const double* vk = V_ptr + static_cast<int64_t>(k) * n;
        for (int j = 0; j < p; ++j) {
          const double ckj = C0[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(k)];
          double* rj = R0.data() + static_cast<int64_t>(j) * n;
          for (int64_t i = i0; i < i1; ++i) rj[i] -= ckj * vk[i];
        }
      }
    }
  }

  NumericVector residual_share(p, 0.0);
  for (int j = 0; j < p; ++j) {
    const double z2 = fixed_chunk_dot_1t(Z.data() + static_cast<int64_t>(j) * n,
                                         Z.data() + static_cast<int64_t>(j) * n, n);
    const double r2 = fixed_chunk_dot_1t(R0.data() + static_cast<int64_t>(j) * n,
                                         R0.data() + static_cast<int64_t>(j) * n, n);
    residual_share[j] = (z2 > 0.0 && std::isfinite(z2)) ? (r2 / z2) : 0.0;
  }

  // Precompute master-thread rank-r factor S_Wt of residual Gram G_R = R0^T R0 ONCE outside OpenMP
  int r_res_rank = 0;
  std::vector<double> S_Wt_res;
  if (residual_mode == 0 && (n - 1 - static_cast<int64_t>(K)) > 0 && p > 0) {
    std::vector<double> G_R(static_cast<size_t>(p) * static_cast<size_t>(p), 0.0);
    for (int j = 0; j < p; ++j) {
      const double* rj = R0.data() + static_cast<int64_t>(j) * n;
      for (int i = 0; i <= j; ++i) {
        const double* ri = R0.data() + static_cast<int64_t>(i) * n;
        const double val = fixed_chunk_dot_1t(ri, rj, n);
        G_R[static_cast<size_t>(j) * static_cast<size_t>(p) + static_cast<size_t>(i)] = val;
        G_R[static_cast<size_t>(i) * static_cast<size_t>(p) + static_cast<size_t>(j)] = val;
      }
    }
    std::vector<double> ev_r;
    if (p == 1) {
      ev_r.assign(1, G_R[0]);
      G_R[0] = 1.0;
    } else {
      lapack_dsyevd_sym(G_R, p, ev_r);
    }
    const double lmax = (ev_r.empty() || !std::isfinite(ev_r.back())) ? 0.0 : std::max(0.0, ev_r.back());
    // purely scale-relative eigencut with explicit zero-scale guard (invariant under x * s!)
    if (lmax > 0.0) {
      const double ltol = 1e-12 * lmax;
      const int64_t dim_perp = n - 1 - static_cast<int64_t>(K);
      for (int m = p - 1; m >= 0; --m) {
        if (ev_r[static_cast<size_t>(m)] > ltol && static_cast<int64_t>(r_res_rank) < dim_perp) {
          const double sv = std::sqrt(ev_r[static_cast<size_t>(m)]);
          const double* wm = G_R.data() + static_cast<size_t>(m) * static_cast<size_t>(p);
          for (int j = 0; j < p; ++j) S_Wt_res.push_back(sv * wm[j]);
          ++r_res_rank;
        }
      }
    }
  }
  const int64_t dim_perp = n - 1 - static_cast<int64_t>(K);
  const int r_eff = (residual_mode == 0 && dim_perp > 0 && r_res_rank > 0)
      ? static_cast<int>(std::min<int64_t>(r_res_rank, dim_perp))
      : 0;

  // Release Z early (no longer needed!) and release R0 unless fixed_conditional uses it
  std::vector<double>().swap(Z);
  if (residual_mode != 1) std::vector<double>().swap(R0);

  // Pre-allocate R output matrices on master thread BEFORE OpenMP -> eliminates double rep_mats + reps_out RAM!
  List reps_out(n_rep);
  std::vector<double*> rep_ptrs(static_cast<size_t>(n_rep), nullptr);
  for (int rep = 0; rep < n_rep; ++rep) {
    NumericMatrix M(static_cast<int>(n_out), p);
    rep_ptrs[static_cast<size_t>(rep)] = REAL(M);
    reps_out[rep] = M;
  }
  std::vector<double> pair_bounds(static_cast<size_t>(n_rep), 0.0);

#ifdef _OPENMP
  const int nt = n_rep == 1 ? 1 : std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1)
#endif
  {
    constexpr int64_t kTileRow = 2048;
    // Reusable thread-local scratch (zero per-replicate heap churn, O(1) full-column RAM for subset+rank_remap)
    std::vector<double> C;
    std::vector<double> U_star;
    std::vector<double> u_vec;
    std::vector<double> coeff_k;
    std::vector<double> coeff_u;
    std::vector<double> r_tile;
    std::vector<double> col_full;
    std::vector<int64_t> ord_buf;
    bool thread_ok = true;
    try {
      C.resize(C0.size());
      if (r_eff > 0) {
        U_star.resize(static_cast<size_t>(n) * static_cast<size_t>(r_eff));
        u_vec.resize(static_cast<size_t>(n));
        coeff_k.resize(static_cast<size_t>(std::max(1, K)));
        coeff_u.resize(static_cast<size_t>(r_eff));
        r_tile.resize(static_cast<size_t>(kTileRow));
      }
      if (has_query && rank_remap) {
        col_full.resize(static_cast<size_t>(n));
      }
      if (rank_remap) {
        ord_buf.resize(static_cast<size_t>(n));
      }
    } catch (...) {
      thread_ok = false;
      failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(msr_draw_exc)
#endif
      {
        if (!eptr) eptr = std::current_exception();
      }
    }

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int rep = 0; rep < n_rep; ++rep) {
      if (!thread_ok || failed.load(std::memory_order_relaxed)) continue;
      try {
        Xoshiro256 rng(mix_tuple_seed(static_cast<uint64_t>(seed), 0x45B2ULL,
                                      static_cast<uint64_t>(rep_start + rep + 1),
                                      static_cast<uint64_t>(msr_type)));
        std::copy(C0.begin(), C0.end(), C.begin());
        pair_bounds[static_cast<size_t>(rep)] = apply_msr_modal_transform(C, ev, K, p, msr_type, rng);

        double* dst_mat = rep_ptrs[static_cast<size_t>(rep)];
        const size_t n_elems_out = static_cast<size_t>(n_out) * static_cast<size_t>(p);
        std::fill(dst_mat, dst_mat + n_elems_out, 0.0);

        if (r_eff > 0) {
          generate_haar_orthogonal_frame(U_star, u_vec, coeff_k, coeff_u, V_ptr, n, K, r_eff, rng);
        }

        if (!has_query) {
          // Full domain synthesis: cache-tiled V_K * C fused across p columns (0.0 ULP, 1 sweep of V_K!)
          for (int64_t i0 = 0; i0 < n; i0 += kTileRow) {
            const int64_t i1 = std::min(n, i0 + kTileRow);
            for (int k = 0; k < K; ++k) {
              const double* vk = V_ptr + static_cast<int64_t>(k) * n;
              for (int j = 0; j < p; ++j) {
                const double ckj = C[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(k)];
                double* xj = dst_mat + static_cast<int64_t>(j) * n;
                for (int64_t i = i0; i < i1; ++i) xj[i] += ckj * vk[i];
              }
            }
          }

          // Residual part (exact separate R_null tile sum before += X_out -> 0.0 ULP, zero R_null heap alloc!)
          if (r_eff > 0) {
            for (int j = 0; j < p; ++j) {
              double* xj = dst_mat + static_cast<int64_t>(j) * n;
              for (int64_t i0 = 0; i0 < n; i0 += kTileRow) {
                const int64_t i1 = std::min(n, i0 + kTileRow);
                const int64_t len = i1 - i0;
                std::fill(r_tile.begin(), r_tile.begin() + static_cast<ptrdiff_t>(len), 0.0);
                for (int a = 0; a < r_eff; ++a) {
                  const double sw = S_Wt_res[static_cast<size_t>(a) * static_cast<size_t>(p) + static_cast<size_t>(j)];
                  if (sw == 0.0) continue;
                  const double* ua = U_star.data() + static_cast<int64_t>(a) * n + i0;
                  for (int64_t t = 0; t < len; ++t) r_tile[static_cast<size_t>(t)] += ua[t] * sw;
                }
                for (int64_t t = 0; t < len; ++t) xj[i0 + t] += r_tile[static_cast<size_t>(t)];
              }
            }
          } else if (residual_mode == 1) {
            for (size_t idx = 0; idx < n_elems_out; ++idx) dst_mat[idx] += R0[idx];
          }

          // Restore column means & optional rank_remap
          for (int j = 0; j < p; ++j) {
            double* xj = dst_mat + static_cast<int64_t>(j) * n;
            const double mu = col_means[static_cast<size_t>(j)];
            for (int64_t i = 0; i < n; ++i) xj[i] += mu;
            if (rank_remap) rank_remap_column(xj, obs_sorted[static_cast<size_t>(j)], n, ord_buf);
          }
        } else if (!rank_remap) {
          // Direct subset synthesis (ONLY when rank_remap == FALSE; 0.0-ULP identical to full[rows, ]!)
          for (int k = 0; k < K; ++k) {
            const double* vk = V_ptr + static_cast<int64_t>(k) * n;
            for (int j = 0; j < p; ++j) {
              const double ckj = C[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(k)];
              double* xj = dst_mat + static_cast<int64_t>(j) * n_out;
              for (int64_t q = 0; q < n_out; ++q) {
                xj[q] += ckj * vk[qrows[static_cast<size_t>(q)]];
              }
            }
          }
          if (r_eff > 0) {
            for (int j = 0; j < p; ++j) {
              double* xj = dst_mat + static_cast<int64_t>(j) * n_out;
              for (int64_t q = 0; q < n_out; ++q) {
                const int64_t qi = qrows[static_cast<size_t>(q)];
                double rv = 0.0;
                for (int a = 0; a < r_eff; ++a) {
                  const double sw = S_Wt_res[static_cast<size_t>(a) * static_cast<size_t>(p) + static_cast<size_t>(j)];
                  if (sw == 0.0) continue;
                  rv += U_star[static_cast<size_t>(a) * static_cast<size_t>(n) + static_cast<size_t>(qi)] * sw;
                }
                xj[q] += rv;
              }
            }
          } else if (residual_mode == 1) {
            for (int j = 0; j < p; ++j) {
              double* xj = dst_mat + static_cast<int64_t>(j) * n_out;
              const double* r0j = R0.data() + static_cast<int64_t>(j) * n;
              for (int64_t q = 0; q < n_out; ++q) xj[q] += r0j[qrows[static_cast<size_t>(q)]];
            }
          }
          for (int j = 0; j < p; ++j) {
            double* xj = dst_mat + static_cast<int64_t>(j) * n_out;
            const double mu = col_means[static_cast<size_t>(j)];
            for (int64_t q = 0; q < n_out; ++q) xj[q] += mu;
          }
        } else {
          // Subset + rank_remap == TRUE: synthesize 1 full column at a time, remap, subset, reuse!
          for (int j = 0; j < p; ++j) {
            std::fill(col_full.begin(), col_full.end(), 0.0);
            for (int64_t i0 = 0; i0 < n; i0 += kTileRow) {
              const int64_t i1 = std::min(n, i0 + kTileRow);
              for (int k = 0; k < K; ++k) {
                const double ckj = C[static_cast<size_t>(j) * static_cast<size_t>(K) + static_cast<size_t>(k)];
                const double* vk = V_ptr + static_cast<int64_t>(k) * n;
                for (int64_t i = i0; i < i1; ++i) col_full[static_cast<size_t>(i)] += ckj * vk[i];
              }
            }
            if (r_eff > 0) {
              for (int64_t i0 = 0; i0 < n; i0 += kTileRow) {
                const int64_t i1 = std::min(n, i0 + kTileRow);
                const int64_t len = i1 - i0;
                std::fill(r_tile.begin(), r_tile.begin() + static_cast<ptrdiff_t>(len), 0.0);
                for (int a = 0; a < r_eff; ++a) {
                  const double sw = S_Wt_res[static_cast<size_t>(a) * static_cast<size_t>(p) + static_cast<size_t>(j)];
                  if (sw == 0.0) continue;
                  const double* ua = U_star.data() + static_cast<int64_t>(a) * n + i0;
                  for (int64_t t = 0; t < len; ++t) r_tile[static_cast<size_t>(t)] += ua[t] * sw;
                }
                for (int64_t t = 0; t < len; ++t) col_full[static_cast<size_t>(i0 + t)] += r_tile[static_cast<size_t>(t)];
              }
            } else if (residual_mode == 1) {
              const double* r0j = R0.data() + static_cast<int64_t>(j) * n;
              for (int64_t i = 0; i < n; ++i) col_full[static_cast<size_t>(i)] += r0j[i];
            }
            const double mu = col_means[static_cast<size_t>(j)];
            for (int64_t i = 0; i < n; ++i) col_full[static_cast<size_t>(i)] += mu;
            rank_remap_column(col_full.data(), obs_sorted[static_cast<size_t>(j)], n, ord_buf);
            double* xj = dst_mat + static_cast<int64_t>(j) * n_out;
            for (int64_t q = 0; q < n_out; ++q) {
              xj[q] = col_full[static_cast<size_t>(qrows[static_cast<size_t>(q)])];
            }
          }
        }
      } catch (...) {
        failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(msr_draw_exc)
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  return List::create(
    Named("replicates")     = reps_out,
    Named("residual_share") = residual_share,
    Named("pair_gap_bound") = wrap(pair_bounds)
  );
}

// =============================================================================
// 4. 2D DCT-II / 2D FFT Spectral Common-Sign / Common-Phase Randomization
//    spec_mode: 0 = dct_spectral (Neumann reflecting), 1 = fft_spectral (periodic torus)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List msr_spectral_grid_cpp(const NumericMatrix& X_valid,
                           const IntegerVector& valid_cells_1b,
                           int H, int W,
                           int n_rep,
                           int spec_mode,
                           bool rank_remap,
                           int seed,
                           int n_threads,
                           Nullable<IntegerVector> query_rows = R_NilValue) {
  if (H < 1 || W < 1) stop("Grid dimensions H and W must be >= 1.");
  if (n_rep < 1) stop("`n_rep` must be >= 1.");
  if (n_threads < 1) stop("`n_threads` must be >= 1.");
  if (spec_mode != 0 && spec_mode != 1) stop("Invalid `spec_mode` (%d); expected 0 or 1.", spec_mode);
  const int64_t n_valid = static_cast<int64_t>(X_valid.nrow());
  const int p = X_valid.ncol();
  if (n_valid < 1 || p < 1) stop("`X_valid` must have at least 1 row and 1 column.");
  const int64_t h64 = static_cast<int64_t>(H);
  const int64_t w64 = static_cast<int64_t>(W);
  if (h64 > std::numeric_limits<int64_t>::max() / w64 ||
      n_valid > std::numeric_limits<int64_t>::max() / static_cast<int64_t>(p)) {
    stop("Grid or predictor matrix dimensions exceed 64-bit budget.");
  }
  const int64_t N_grid = h64 * w64;
  if (valid_cells_1b.size() != n_valid) stop("valid_cells_1b length mismatch.");

  std::vector<int64_t> qrows;
  if (query_rows.isNotNull()) {
    IntegerVector qr(query_rows);
    if (qr.size() > 0) {
      qrows.resize(static_cast<size_t>(qr.size()));
      const int* qrp = INTEGER(qr);
      for (R_xlen_t i = 0; i < qr.size(); ++i) {
        if (qrp[i] == NA_INTEGER || qrp[i] < 0 || static_cast<int64_t>(qrp[i]) >= n_valid) {
          stop("`query_rows` contains out-of-range 0-based row index (expected 0..%lld).",
               static_cast<long long>(n_valid - 1));
        }
        qrows[static_cast<size_t>(i)] = static_cast<int64_t>(qrp[i]);
      }
    }
  }
  const bool has_query = !qrows.empty();
  const int64_t n_out = has_query ? static_cast<int64_t>(qrows.size()) : n_valid;
  if (n_out > static_cast<int64_t>(std::numeric_limits<int>::max())) {
    stop("Requested output row count exceeds R matrix row limit.");
  }

  const double* X_ptr = REAL(X_valid);
  for (int64_t i = 0; i < n_valid * static_cast<int64_t>(p); ++i) {
    if (!std::isfinite(X_ptr[i])) stop("`X_valid` in msr_spectral_grid_cpp() must contain finite values.");
  }
  const int* vc = INTEGER(valid_cells_1b);
  for (int64_t i = 0; i < n_valid; ++i) {
    if (vc[i] == NA_INTEGER || vc[i] < 1 || static_cast<int64_t>(vc[i]) > N_grid) {
      stop("`valid_cells_1b` contains out-of-range cell index (expected 1..%lld).", static_cast<long long>(N_grid));
    }
  }

  // Precompute reusable 1D spectral plans ONCE on master thread outside OpenMP
  fesm_fft::Dct1DPlan dct_w_fwd, dct_h_fwd_storage, dct_w_inv, dct_h_inv_storage;
  const fesm_fft::Dct1DPlan* dct_h_fwd = &dct_w_fwd;
  const fesm_fft::Dct1DPlan* dct_h_inv = &dct_w_inv;
  fesm_fft::Fft1DPlan fft_w_fwd, fft_h_fwd_storage, fft_w_inv, fft_h_inv_storage;
  const fesm_fft::Fft1DPlan* fft_h_fwd = &fft_w_fwd;
  const fesm_fft::Fft1DPlan* fft_h_inv = &fft_w_inv;

  if (spec_mode == 0) {
    dct_w_fwd = fesm_fft::Dct1DPlan(W, false);
    dct_w_inv = fesm_fft::Dct1DPlan(W, true);
    if (H != W) {
      dct_h_fwd_storage = fesm_fft::Dct1DPlan(H, false);
      dct_h_inv_storage = fesm_fft::Dct1DPlan(H, true);
      dct_h_fwd = &dct_h_fwd_storage;
      dct_h_inv = &dct_h_inv_storage;
    }
  } else {
    fft_w_fwd = fesm_fft::Fft1DPlan(W, false);
    fft_w_inv = fesm_fft::Fft1DPlan(W, true);
    if (H != W) {
      fft_h_fwd_storage = fesm_fft::Fft1DPlan(H, false);
      fft_h_inv_storage = fesm_fft::Fft1DPlan(H, true);
      fft_h_fwd = &fft_h_fwd_storage;
      fft_h_inv = &fft_h_inv_storage;
    }
  }

  // Fill full H x W grid (mean-fill NA sea cells) and precompute transforms ONCE across replicates!
  // Forward n_threads to master-thread spectral setup (zero nesting below replicate loop!).
  std::vector<double> col_means(static_cast<size_t>(p), 0.0);
  std::vector<std::vector<double>> obs_sorted(static_cast<size_t>(p));
  std::vector<std::vector<double>> dct_spec;
  std::vector<std::vector<fesm_fft::cplx>> fft_spec;

  if (spec_mode == 0) {
    dct_spec.resize(static_cast<size_t>(p));
  } else {
    fft_spec.resize(static_cast<size_t>(p));
  }

  for (int j = 0; j < p; ++j) {
    const double* xj = X_ptr + static_cast<int64_t>(j) * n_valid;
    const double mu = fixed_chunk_sum(xj, n_valid, 1) / static_cast<double>(n_valid);
    col_means[static_cast<size_t>(j)] = mu;
    if (rank_remap) {
      obs_sorted[static_cast<size_t>(j)].assign(xj, xj + n_valid);
      std::sort(obs_sorted[static_cast<size_t>(j)].begin(), obs_sorted[static_cast<size_t>(j)].end());
    }
    if (spec_mode == 0) {
      std::vector<double> g(static_cast<size_t>(N_grid), 0.0);
      for (int64_t i = 0; i < n_valid; ++i) g[static_cast<size_t>(vc[i] - 1)] = xj[i] - mu;
      fesm_fft::dct2_2d_with_plans(g, H, W, dct_w_fwd, *dct_h_fwd, n_threads);
      dct_spec[static_cast<size_t>(j)] = std::move(g);
    } else {
      std::vector<fesm_fft::cplx> g(static_cast<size_t>(N_grid), fesm_fft::cplx(0.0, 0.0));
      for (int64_t i = 0; i < n_valid; ++i) g[static_cast<size_t>(vc[i] - 1)] = fesm_fft::cplx(xj[i] - mu, 0.0);
      fesm_fft::fft2d_with_plans(g, H, W, fft_w_fwd, *fft_h_fwd, n_threads);
      fft_spec[static_cast<size_t>(j)] = std::move(g);
    }
  }

  // Pre-allocate R output matrices on master thread BEFORE OpenMP -> eliminates double rep_mats RAM!
  List reps_out(n_rep);
  std::vector<double*> rep_ptrs(static_cast<size_t>(n_rep), nullptr);
  for (int rep = 0; rep < n_rep; ++rep) {
    NumericMatrix M(static_cast<int>(n_out), p);
    rep_ptrs[static_cast<size_t>(rep)] = REAL(M);
    reps_out[rep] = M;
  }

#ifdef _OPENMP
  const int nt = n_rep == 1 ? 1 : std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1)
#endif
  {
    // Reusable thread-local buffers (zero inner-loop heap allocations!)
    std::vector<double> signs;
    std::vector<double> dct_buf, dct_buf_T;
    std::vector<fesm_fft::cplx> ph;
    std::vector<fesm_fft::cplx> fft_buf, fft_buf_T;
    std::vector<fesm_fft::cplx> y_buf, fft_scratch;
    std::vector<double> col_full;
    std::vector<int64_t> ord_buf;
    bool thread_ok = true;
    try {
      if (spec_mode == 0) {
        signs.resize(static_cast<size_t>(N_grid));
        dct_buf.resize(static_cast<size_t>(N_grid));
        if (H > 1 && W > 1) dct_buf_T.resize(static_cast<size_t>(N_grid));
        y_buf.resize(static_cast<size_t>(std::max(H, W)));
        fft_scratch.resize(std::max(dct_w_inv.fft_scratch_size(), dct_h_inv->fft_scratch_size()));
      } else {
        ph.resize(static_cast<size_t>(N_grid));
        fft_buf.resize(static_cast<size_t>(N_grid));
        if (H > 1 && W > 1) fft_buf_T.resize(static_cast<size_t>(N_grid));
        fft_scratch.resize(std::max(fft_w_inv.scratch_size(), fft_h_inv->scratch_size()));
      }
      if (has_query && rank_remap) col_full.resize(static_cast<size_t>(n_valid));
      if (rank_remap) ord_buf.resize(static_cast<size_t>(n_valid));
    } catch (...) {
      thread_ok = false;
      failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(msr_spec_exc)
#endif
      {
        if (!eptr) eptr = std::current_exception();
      }
    }

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int rep = 0; rep < n_rep; ++rep) {
      if (!thread_ok || failed.load(std::memory_order_relaxed)) continue;
      try {
        Xoshiro256 rng(mix_tuple_seed(static_cast<uint64_t>(seed), 0x5EC7ULL,
                                      static_cast<uint64_t>(rep + 1), static_cast<uint64_t>(spec_mode)));
        double* dst_mat = rep_ptrs[static_cast<size_t>(rep)];

        if (spec_mode == 0) {
          // Shared random signs on 2D DCT-II coefficients (DC index 0 preserved!)
          signs[0] = 1.0;
          for (int64_t k = 1; k < N_grid; ++k) signs[static_cast<size_t>(k)] = (rng.next_u64() & 1ULL) ? -1.0 : 1.0;

          for (int j = 0; j < p; ++j) {
            const auto& sp = dct_spec[static_cast<size_t>(j)];
            for (int64_t k = 0; k < N_grid; ++k) dct_buf[static_cast<size_t>(k)] = sp[static_cast<size_t>(k)] * signs[static_cast<size_t>(k)];
            fesm_fft::dct2_2d_execute_1t(dct_buf, H, W, dct_w_inv, *dct_h_inv, dct_buf_T, y_buf, fft_scratch);
            double* dst = dst_mat + static_cast<int64_t>(j) * n_out;
            const double mu = col_means[static_cast<size_t>(j)];
            if (!has_query) {
              for (int64_t i = 0; i < n_valid; ++i) dst[i] = dct_buf[static_cast<size_t>(vc[i] - 1)] + mu;
              if (rank_remap) rank_remap_column(dst, obs_sorted[static_cast<size_t>(j)], n_valid, ord_buf);
            } else if (!rank_remap) {
              for (int64_t q = 0; q < n_out; ++q) {
                dst[q] = dct_buf[static_cast<size_t>(vc[qrows[static_cast<size_t>(q)]] - 1)] + mu;
              }
            } else {
              for (int64_t i = 0; i < n_valid; ++i) col_full[static_cast<size_t>(i)] = dct_buf[static_cast<size_t>(vc[i] - 1)] + mu;
              rank_remap_column(col_full.data(), obs_sorted[static_cast<size_t>(j)], n_valid, ord_buf);
              for (int64_t q = 0; q < n_out; ++q) dst[q] = col_full[static_cast<size_t>(qrows[static_cast<size_t>(q)])];
            }
          }
        } else {
          // Shared Hermitian-symmetric random phases on 2D FFT (exact DC, real Nyquist signs!)
          for (int64_t r = 0; r < H; ++r) {
            const int64_t rc = (H - r) % H;
            for (int64_t c = 0; c < W; ++c) {
              const int64_t cc = (W - c) % W;
              const int64_t idx1 = r * W + c;
              const int64_t idx2 = rc * W + cc;
              if (idx1 == 0) {
                ph[0] = fesm_fft::cplx(1.0, 0.0);
              } else if (idx1 == idx2) {
                // Self-conjugate Nyquist bin: must be real +-1
                ph[static_cast<size_t>(idx1)] = fesm_fft::cplx((rng.next_u64() & 1ULL) ? -1.0 : 1.0, 0.0);
              } else if (idx1 < idx2) {
                const double ang = 2.0 * kPi * rng.next_u01();
                const fesm_fft::cplx z(std::cos(ang), std::sin(ang));
                ph[static_cast<size_t>(idx1)] = z;
                ph[static_cast<size_t>(idx2)] = std::conj(z);
              }
            }
          }
          for (int j = 0; j < p; ++j) {
            const auto& sp = fft_spec[static_cast<size_t>(j)];
            for (int64_t k = 0; k < N_grid; ++k) fft_buf[static_cast<size_t>(k)] = sp[static_cast<size_t>(k)] * ph[static_cast<size_t>(k)];
            fesm_fft::fft2d_execute_1t(fft_buf, H, W, fft_w_inv, *fft_h_inv, fft_buf_T, fft_scratch);
            double* dst = dst_mat + static_cast<int64_t>(j) * n_out;
            const double mu = col_means[static_cast<size_t>(j)];
            if (!has_query) {
              for (int64_t i = 0; i < n_valid; ++i) dst[i] = fft_buf[static_cast<size_t>(vc[i] - 1)].real() + mu;
              if (rank_remap) rank_remap_column(dst, obs_sorted[static_cast<size_t>(j)], n_valid, ord_buf);
            } else if (!rank_remap) {
              for (int64_t q = 0; q < n_out; ++q) {
                dst[q] = fft_buf[static_cast<size_t>(vc[qrows[static_cast<size_t>(q)]] - 1)].real() + mu;
              }
            } else {
              for (int64_t i = 0; i < n_valid; ++i) col_full[static_cast<size_t>(i)] = fft_buf[static_cast<size_t>(vc[i] - 1)].real() + mu;
              rank_remap_column(col_full.data(), obs_sorted[static_cast<size_t>(j)], n_valid, ord_buf);
              for (int64_t q = 0; q < n_out; ++q) dst[q] = col_full[static_cast<size_t>(qrows[static_cast<size_t>(q)])];
            }
          }
        }
      } catch (...) {
        failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(msr_spec_exc)
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  return List::create(Named("replicates") = reps_out);
}

// =============================================================================
// 5. Fast CSR Moran's I Calculator (exact, zero double normalisation)
// =============================================================================
// [[Rcpp::export(rng = false)]]
NumericVector csr_morans_i_cpp(const IntegerVector& row_ptr,
                               const IntegerVector& col_idx,
                               const NumericVector& w_val,
                               double s0,
                               const NumericMatrix& X,
                               int n_threads = 1) {
  if (X.ncol() < 1) stop("`X` must have at least 1 column.");
  if (n_threads < 1) stop("`n_threads` must be >= 1.");
  validate_csr_graph(row_ptr, col_idx, w_val, X.nrow(), s0);
  const double* xp_m = REAL(X);
  const int64_t nx_tot = static_cast<int64_t>(X.nrow()) * static_cast<int64_t>(X.ncol());
  for (int64_t i = 0; i < nx_tot; ++i) {
    if (!std::isfinite(xp_m[i])) stop("`X` in csr_morans_i_cpp() must contain finite values.");
  }
  std::vector<double> res = csr_morans_i(INTEGER(row_ptr), INTEGER(col_idx), REAL(w_val),
                                         static_cast<int64_t>(X.nrow()), s0,
                                         xp_m, X.ncol(), std::max(1, n_threads));
  NumericVector out(res.size());
  for (size_t j = 0; j < res.size(); ++j) out[static_cast<R_xlen_t>(j)] = res[j];
  return out;
}

// =============================================================================
// 6. Fast C++17 CSR Spatial Graph Builder + Union-Find Components + MST Bridges
//    graph_code: 0=queen, 1=rook, 2=knn, 3=gabriel, 4=inv_dist
//    style_code: 0=binary, 1=inv_dist
//    disc_code : 0=within_component, 1=bridge_mst, 2=knn_fallback, 3=error
// =============================================================================
// [[Rcpp::export(rng = false)]]
List msr_build_graph_cpp(const NumericVector& x,
                         const NumericVector& y,
                         const IntegerVector& valid_cells_1b,
                         int H, int W,
                         int graph_code,
                         int style_code,
                         int knn_k,
                         double max_dist,
                         int disc_code,
                         bool is_lonlat) {
  const int n = x.size();
  if (y.size() != n) stop("`x` and `y` coordinate vectors must have equal length.");
  if (n < 2) stop("At least 2 valid sites are required to construct a spatial graph.");
  if (graph_code < 0 || graph_code > 4) stop("Invalid `graph_code` (%d).", graph_code);
  if (style_code < 0 || style_code > 1) stop("Invalid `style_code` (%d).", style_code);
  if (disc_code < 0 || disc_code > 3) stop("Invalid `disc_code` (%d).", disc_code);
  if (H < 0 || W < 0) stop("Grid dimensions `H` and `W` must be non-negative.");
  if (H > 0 && W > 0 && static_cast<int64_t>(H) > std::numeric_limits<int64_t>::max() / static_cast<int64_t>(W)) {
    stop("Grid dimensions `H * W` exceed 64-bit integer limits.");
  }
  if ((graph_code == 2 || disc_code == 2) && knn_k < 1) stop("`knn_k` must be >= 1.");
  const double* xp = REAL(x);
  const double* yp = REAL(y);
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(xp[i]) || !std::isfinite(yp[i])) {
      stop("Spatial graph coordinates must be finite.");
    }
    if (is_lonlat && (yp[i] < -90.0 || yp[i] > 90.0)) {
      stop("Geographic latitudes must lie within [-90, 90] degrees.");
    }
  }

  std::vector<std::vector<std::pair<int, double>>> adj(static_cast<size_t>(n));
  auto add_sym_edge = [&](int u, int v, double w) {
    if (u == v || !std::isfinite(w) || w <= 0.0) return;
    adj[static_cast<size_t>(u)].emplace_back(v, w);
    adj[static_cast<size_t>(v)].emplace_back(u, w);
  };

  auto build_knn = [&](int k_use) {
    const int keff = std::max(1, std::min(k_use, n - 1));
    auto build_knn_exhaustive = [&]() {
      std::vector<std::pair<double, int>> dists;
      dists.reserve(static_cast<size_t>(n));
      for (int i = 0; i < n; ++i) {
        dists.clear();
        for (int j = 0; j < n; ++j) {
          if (i == j) continue;
          double d = pair_dist_m(xp[i], yp[i], xp[j], yp[j], is_lonlat);
          if (std::isfinite(d)) dists.emplace_back(d, j);
        }
        const int take = std::min(keff, static_cast<int>(dists.size()));
        if (take <= 0) continue;
        std::partial_sort(dists.begin(), dists.begin() + take, dists.end());
        for (int t = 0; t < take; ++t) {
          double d = dists[static_cast<size_t>(t)].first;
          int j = dists[static_cast<size_t>(t)].second;
          double w = (style_code == 1 && d > 0.0) ? (1.0 / d) : 1.0;
          add_sym_edge(i, j, w);
        }
      }
    };

    if (n <= 512) {
      build_knn_exhaustive();
      return;
    }

    if (is_lonlat) {
      // exact spherical kNN on 3D unit-sphere chord coordinates (zero antimeridian or polar distortion!).
      // Geodesic Haversine distance d = 2*R*asin(chord/2) is strictly monotone in 3D Euclidean chord distance,
      // and cubic 3D buckets have the proven exact Euclidean lower bound (rad - 1) * h!
      if (n <= 2048) {
        build_knn_exhaustive();
        return;
      }
      std::vector<double> ux(static_cast<size_t>(n)), uy(static_cast<size_t>(n)), uz(static_cast<size_t>(n));
      double uxmin = 1.0, uxmax = -1.0, uymin = 1.0, uymax = -1.0, uzmin = 1.0, uzmax = -1.0;
      for (int i = 0; i < n; ++i) {
        const double rlat = yp[i] * kDegToRad;
        const double rlon = xp[i] * kDegToRad;
        const double clat = std::cos(rlat);
        ux[static_cast<size_t>(i)] = clat * std::cos(rlon);
        uy[static_cast<size_t>(i)] = clat * std::sin(rlon);
        uz[static_cast<size_t>(i)] = std::sin(rlat);
        uxmin = std::min(uxmin, ux[static_cast<size_t>(i)]); uxmax = std::max(uxmax, ux[static_cast<size_t>(i)]);
        uymin = std::min(uymin, uy[static_cast<size_t>(i)]); uymax = std::max(uymax, uy[static_cast<size_t>(i)]);
        uzmin = std::min(uzmin, uz[static_cast<size_t>(i)]); uzmax = std::max(uzmax, uz[static_cast<size_t>(i)]);
      }
      const double span3 = std::max({1e-12, uxmax - uxmin, uymax - uymin, uzmax - uzmin});
      const int g3 = std::max(4, std::min(32, static_cast<int>(std::floor(std::cbrt(static_cast<double>(n) / 4.0)))));
      const double h3 = span3 / static_cast<double>(g3);
      std::vector<std::vector<int>> b3(static_cast<size_t>(g3) * static_cast<size_t>(g3) * static_cast<size_t>(g3));
      std::vector<int> bx(static_cast<size_t>(n)), by(static_cast<size_t>(n)), bz(static_cast<size_t>(n));
      for (int i = 0; i < n; ++i) {
        int ix = std::max(0, std::min(g3 - 1, static_cast<int>(std::floor((ux[static_cast<size_t>(i)] - uxmin) / h3))));
        int iy = std::max(0, std::min(g3 - 1, static_cast<int>(std::floor((uy[static_cast<size_t>(i)] - uymin) / h3))));
        int iz = std::max(0, std::min(g3 - 1, static_cast<int>(std::floor((uz[static_cast<size_t>(i)] - uzmin) / h3))));
        bx[static_cast<size_t>(i)] = ix; by[static_cast<size_t>(i)] = iy; bz[static_cast<size_t>(i)] = iz;
        b3[static_cast<size_t>((iz * g3 + iy) * g3 + ix)].push_back(i);
      }
      std::vector<std::pair<double, int>> cands;
      for (int i = 0; i < n; ++i) {
        cands.clear();
        const int cx0 = bx[static_cast<size_t>(i)], cy0 = by[static_cast<size_t>(i)], cz0 = bz[static_cast<size_t>(i)];
        const double uxi = ux[static_cast<size_t>(i)], uyi = uy[static_cast<size_t>(i)], uzi = uz[static_cast<size_t>(i)];
        double kth_c2 = std::numeric_limits<double>::infinity();
        for (int rad = 0; rad < g3; ++rad) {
          if (rad > 1 && static_cast<int>(cands.size()) >= keff) {
            const double lb = static_cast<double>(rad - 1) * h3;
            if (lb * lb > kth_c2) break;
          }
          const int x_lo = std::max(0, cx0 - rad), x_hi = std::min(g3 - 1, cx0 + rad);
          const int y_lo = std::max(0, cy0 - rad), y_hi = std::min(g3 - 1, cy0 + rad);
          const int z_lo = std::max(0, cz0 - rad), z_hi = std::min(g3 - 1, cz0 + rad);
          for (int zz = z_lo; zz <= z_hi; ++zz) {
            for (int yy = y_lo; yy <= y_hi; ++yy) {
              for (int xx = x_lo; xx <= x_hi; ++xx) {
                if (std::max({std::abs(xx - cx0), std::abs(yy - cy0), std::abs(zz - cz0)}) != rad) continue;
                for (int j : b3[static_cast<size_t>((zz * g3 + yy) * g3 + xx)]) {
                  if (j == i) continue;
                  const double dux = ux[static_cast<size_t>(j)] - uxi;
                  const double duy = uy[static_cast<size_t>(j)] - uyi;
                  const double duz = uz[static_cast<size_t>(j)] - uzi;
                  const double c2 = dux * dux + duy * duy + duz * duz;
                  if (std::isfinite(c2)) cands.emplace_back(c2, j);
                }
              }
            }
          }
          if (static_cast<int>(cands.size()) >= keff) {
            std::nth_element(cands.begin(), cands.begin() + (keff - 1), cands.end());
            kth_c2 = cands[static_cast<size_t>(keff - 1)].first;
          }
        }
        const int take = std::min(keff, static_cast<int>(cands.size()));
        if (take <= 0) continue;
        std::partial_sort(cands.begin(), cands.begin() + take, cands.end());
        for (int t = 0; t < take; ++t) {
          int j = cands[static_cast<size_t>(t)].second;
          double d = haversine_m(xp[i], yp[i], xp[j], yp[j]);
          if (!std::isfinite(d)) continue;
          double w = (style_code == 1 && d > 0.0) ? (1.0 / d) : 1.0;
          add_sym_edge(i, j, w);
        }
      }
      return;
    }

    // O(N log k) planar 2D grid-bucketed exact kNN for projected clouds N > 512
    double xmin = xp[0], xmax = xp[0], ymin = yp[0], ymax = yp[0];
    for (int i = 1; i < n; ++i) {
      if (xp[i] < xmin) xmin = xp[i];
      if (xp[i] > xmax) xmax = xp[i];
      if (yp[i] < ymin) ymin = yp[i];
      if (yp[i] > ymax) ymax = yp[i];
    }
    const double span_x = xmax - xmin;
    const double span_y = ymax - ymin;
    if (!std::isfinite(span_x) || !std::isfinite(span_y)) {
      build_knn_exhaustive();
      return;
    }
    const int gside = std::max(8, static_cast<int>(std::floor(std::sqrt(static_cast<double>(n) / 8.0))));
    const double dx_b = std::max(1e-12, span_x / static_cast<double>(gside));
    const double dy_b = std::max(1e-12, span_y / static_cast<double>(gside));
    const double min_cell_m = std::min(dx_b, dy_b);

    std::vector<std::vector<int>> buckets(static_cast<size_t>(gside) * static_cast<size_t>(gside));
    std::vector<int> b_ix(static_cast<size_t>(n)), b_iy(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      int ix = std::max(0, std::min(gside - 1, static_cast<int>(std::floor((xp[i] - xmin) / dx_b))));
      int iy = std::max(0, std::min(gside - 1, static_cast<int>(std::floor((yp[i] - ymin) / dy_b))));
      b_ix[static_cast<size_t>(i)] = ix;
      b_iy[static_cast<size_t>(i)] = iy;
      buckets[static_cast<size_t>(iy * gside + ix)].push_back(i);
    }

    std::vector<std::pair<double, int>> cands;
    for (int i = 0; i < n; ++i) {
      cands.clear();
      const int cx0 = b_ix[static_cast<size_t>(i)];
      const int cy0 = b_iy[static_cast<size_t>(i)];
      double kth_d = std::numeric_limits<double>::infinity();
      for (int rad = 0; rad < gside; ++rad) {
        if (rad > 1 && static_cast<int>(cands.size()) >= keff) {
          const double lb = static_cast<double>(rad - 1) * min_cell_m;
          if (lb > kth_d) break;
        }
        const int y_lo = std::max(0, cy0 - rad), y_hi = std::min(gside - 1, cy0 + rad);
        const int x_lo = std::max(0, cx0 - rad), x_hi = std::min(gside - 1, cx0 + rad);
        for (int yy = y_lo; yy <= y_hi; ++yy) {
          for (int xx = x_lo; xx <= x_hi; ++xx) {
            if (std::max(std::abs(yy - cy0), std::abs(xx - cx0)) != rad) continue;
            for (int j : buckets[static_cast<size_t>(yy * gside + xx)]) {
              if (j == i) continue;
              double d = pair_dist_m(xp[i], yp[i], xp[j], yp[j], false);
              if (std::isfinite(d)) cands.emplace_back(d, j);
            }
          }
        }
        if (static_cast<int>(cands.size()) >= keff) {
          std::nth_element(cands.begin(), cands.begin() + (keff - 1), cands.end());
          kth_d = cands[static_cast<size_t>(keff - 1)].first;
        }
      }
      const int take = std::min(keff, static_cast<int>(cands.size()));
      if (take <= 0) continue;
      std::partial_sort(cands.begin(), cands.begin() + take, cands.end());
      for (int t = 0; t < take; ++t) {
        double d = cands[static_cast<size_t>(t)].first;
        int j = cands[static_cast<size_t>(t)].second;
        double w = (style_code == 1 && d > 0.0) ? (1.0 / d) : 1.0;
        add_sym_edge(i, j, w);
      }
    }
  };

  if ((graph_code == 0 || graph_code == 1) && H > 0 && W > 0 && valid_cells_1b.size() == n) {
    // O(N) raster grid Queen / Rook adjacency
    const int64_t ngrid = static_cast<int64_t>(H) * static_cast<int64_t>(W);
    std::vector<int> cell_to_idx(static_cast<size_t>(ngrid), -1);
    const int* vc = INTEGER(valid_cells_1b);
    for (int i = 0; i < n; ++i) {
      if (vc[i] == NA_INTEGER || vc[i] < 1 || static_cast<int64_t>(vc[i]) > ngrid) {
        stop("`valid_cells_1b` contains out-of-range cell index for %d x %d grid.", H, W);
      }
      int64_t c0 = static_cast<int64_t>(vc[i]) - 1;
      cell_to_idx[static_cast<size_t>(c0)] = i;
    }
    const int dr[4] = {0, 1, 1, 1};
    const int dc[4] = {1, 0, 1, -1};
    const int ndir = (graph_code == 0) ? 4 : 2;
    for (int i = 0; i < n; ++i) {
      int64_t c0 = static_cast<int64_t>(vc[i]) - 1;
      int r = static_cast<int>(c0 / W);
      int c = static_cast<int>(c0 % W);
      for (int d = 0; d < ndir; ++d) {
        int nr = r + dr[d];
        int nc = c + dc[d];
        if (nr < 0 || nr >= H || nc < 0 || nc >= W) continue;
        int j = cell_to_idx[static_cast<size_t>(static_cast<int64_t>(nr) * W + nc)];
        if (j < 0) continue;
        double w = 1.0;
        if (style_code == 1) {
          w = (d < 2) ? 1.0 : (1.0 / std::sqrt(2.0));
        }
        add_sym_edge(i, j, w);
      }
    }
  } else if (graph_code == 2) {
    build_knn(knn_k);
  } else if (graph_code == 3) {
    // Gabriel graph: edge (i, j) iff no k lies strictly inside diametral disk of (i, j)
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        double mx = 0.5 * (xp[i] + xp[j]);
        double my = 0.5 * (yp[i] + yp[j]);
        double d_ij = pair_dist_m(xp[i], yp[i], xp[j], yp[j], is_lonlat);
        double half_d = 0.5 * d_ij;
        bool ok = true;
        for (int k = 0; k < n; ++k) {
          if (k == i || k == j) continue;
          double dk = pair_dist_m(xp[k], yp[k], mx, my, is_lonlat);
          if (dk < half_d - 1e-9 * std::max(1.0, half_d)) { ok = false; break; }
        }
        if (ok) {
          double w = (style_code == 1 && d_ij > 0.0) ? (1.0 / d_ij) : 1.0;
          add_sym_edge(i, j, w);
        }
      }
    }
  } else {
    // inv_dist with finite max_dist or knn_k cap so CSR stays genuinely sparse
    if (std::isfinite(max_dist) && max_dist > 0.0) {
      for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
          double d = pair_dist_m(xp[i], yp[i], xp[j], yp[j], is_lonlat);
          if (d <= max_dist && d > 0.0) add_sym_edge(i, j, 1.0 / d);
        }
      }
    } else {
      style_code = 1;
      build_knn(knn_k);
    }
  }

  // Deduplicate & symmetrize adjacency lists
  auto finalize_csr = [&](std::vector<int>& rp, std::vector<int>& ci,
                          std::vector<double>& wv, double& s0_out) {
    rp.assign(static_cast<size_t>(n + 1), 0);
    ci.clear();
    wv.clear();
    s0_out = 0.0;
    for (int i = 0; i < n; ++i) {
      auto& v = adj[static_cast<size_t>(i)];
      std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
      size_t write = 0;
      for (size_t k = 0; k < v.size(); ) {
        int col = v[k].first;
        double wmax = v[k].second;
        size_t k2 = k + 1;
        while (k2 < v.size() && v[k2].first == col) {
          wmax = std::max(wmax, v[k2].second);
          ++k2;
        }
        v[write++] = {col, wmax};
        k = k2;
      }
      v.resize(write);
      rp[static_cast<size_t>(i)] = static_cast<int>(ci.size());
      for (const auto& kv : v) {
        ci.push_back(kv.first);
        wv.push_back(kv.second);
        s0_out += kv.second;
      }
    }
    rp[static_cast<size_t>(n)] = static_cast<int>(ci.size());
  };

  // Connected components via BFS (deterministic order by lowest vertex index)
  auto find_components = [&](std::vector<int>& comp_id, std::vector<std::vector<int>>& comps) {
    comp_id.assign(static_cast<size_t>(n), -1);
    comps.clear();
    std::vector<int> q;
    q.reserve(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
      if (comp_id[static_cast<size_t>(i)] >= 0) continue;
      int cid = static_cast<int>(comps.size());
      std::vector<int> members;
      q.clear();
      q.push_back(i);
      comp_id[static_cast<size_t>(i)] = cid;
      size_t head = 0;
      while (head < q.size()) {
        int u = q[head++];
        members.push_back(u);
        for (const auto& kv : adj[static_cast<size_t>(u)]) {
          int v = kv.first;
          if (comp_id[static_cast<size_t>(v)] < 0) {
            comp_id[static_cast<size_t>(v)] = cid;
            q.push_back(v);
          }
        }
      }
      std::sort(members.begin(), members.end());
      comps.push_back(std::move(members));
    }
  };

  std::vector<int> comp_id;
  std::vector<std::vector<int>> comps;
  find_components(comp_id, comps);
  const int n_comp_raw = static_cast<int>(comps.size());

  if (n_comp_raw > 1) {
    if (disc_code == 3) {
      stop("Spatial graph has %d disconnected components and `disconnected = 'error'`.", n_comp_raw);
    } else if (disc_code == 2) {
      // knn_fallback
      build_knn(std::max(2, knn_k));
      find_components(comp_id, comps);
    } else if (disc_code == 1) {
      // bridge_mst: connect components via Prim's MST on nearest inter-component vertex pairs
      // Compute characteristic grid spacing from existing edges
      double min_w = std::numeric_limits<double>::infinity();
      double med_d = 0.0;
      int edge_cnt = 0;
      for (int i = 0; i < n && edge_cnt < 500; ++i) {
        for (const auto& kv : adj[static_cast<size_t>(i)]) {
          if (kv.second < min_w) min_w = kv.second;
          med_d += pair_dist_m(xp[i], yp[i], xp[kv.first], yp[kv.first], is_lonlat);
          ++edge_cnt;
          if (edge_cnt >= 500) break;
        }
      }
      if (!std::isfinite(min_w)) min_w = 1.0;
      double d_ref = (edge_cnt > 0) ? (med_d / static_cast<double>(edge_cnt)) : 1.0;

      // Exact component-level MST using centroid/sample nearest pairs (deterministic tie-break by index)
      const int C = n_comp_raw;
      std::vector<bool> in_tree(static_cast<size_t>(C), false);
      in_tree[0] = true;
      for (int step = 1; step < C; ++step) {
        double best_d = std::numeric_limits<double>::infinity();
        int best_u = -1, best_v = -1, best_c = -1;
        for (int c1 = 0; c1 < C; ++c1) {
          if (!in_tree[static_cast<size_t>(c1)]) continue;
          const auto& m1 = comps[static_cast<size_t>(c1)];
          const size_t step1 = std::max<size_t>(1, m1.size() / 64);
          for (int c2 = 0; c2 < C; ++c2) {
            if (in_tree[static_cast<size_t>(c2)]) continue;
            const auto& m2 = comps[static_cast<size_t>(c2)];
            const size_t step2 = std::max<size_t>(1, m2.size() / 64);
            for (size_t a = 0; a < m1.size(); a += step1) {
              int u = m1[a];
              for (size_t b = 0; b < m2.size(); b += step2) {
                int v = m2[b];
                double d = pair_dist_m(xp[u], yp[u], xp[v], yp[v], is_lonlat);
                if (d < best_d - 1e-12 || (std::fabs(d - best_d) <= 1e-12 && (u < best_u || (u == best_u && v < best_v)))) {
                  best_d = d; best_u = u; best_v = v; best_c = c2;
                }
              }
            }
          }
        }
        if (best_c >= 0 && best_u >= 0 && best_v >= 0) {
          in_tree[static_cast<size_t>(best_c)] = true;
          double w_br = (style_code == 0) ? 1.0 : (min_w * std::min(1.0, d_ref / std::max(1e-9, best_d)));
          add_sym_edge(best_u, best_v, std::max(1e-6, w_br));
        }
      }
      find_components(comp_id, comps);
    }
  }

  std::vector<int> rp, ci;
  std::vector<double> wv;
  double s0 = 0.0;
  finalize_csr(rp, ci, wv, s0);

  IntegerVector comp_out(n);
  for (int i = 0; i < n; ++i) comp_out[i] = comp_id[static_cast<size_t>(i)] + 1;

  return List::create(
    Named("row_ptr")      = wrap(rp),
    Named("col_idx")      = wrap(ci),
    Named("w_val")        = wrap(wv),
    Named("s0")           = s0,
    Named("comp_id")      = comp_out,
    Named("n_components") = static_cast<int>(comps.size()),
    Named("n_comp_raw")   = n_comp_raw
  );
}
