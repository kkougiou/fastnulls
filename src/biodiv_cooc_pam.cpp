#include <Rcpp.h>
#include "bitmat.h"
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

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define FBC_HAS_X86_SIMD_DISPATCH 1
#include <immintrin.h>
#if defined(__MINGW32__)
#define FBC_TARGET_AVX2_POPCNT __attribute__((target("avx2,popcnt"), force_align_arg_pointer, noinline))
#else
#define FBC_TARGET_AVX2_POPCNT __attribute__((target("avx2,popcnt"), noinline))
#endif
#else
#define FBC_HAS_X86_SIMD_DISPATCH 0
#endif

using namespace Rcpp;

namespace fbc {

static inline int popcnt64_scalar(uint64_t x) noexcept {
  x = x - ((x >> 1) & 0x5555555555555555ULL);
  x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
  return static_cast<int>((((x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL) * 0x0101010101010101ULL) >> 56);
}

static inline bool cpu_supports_avx2_popcnt() noexcept {
#if FBC_HAS_X86_SIMD_DISPATCH
  static const bool supported = []() noexcept -> bool {
#if !defined(__clang__)
    __builtin_cpu_init();
#endif
    return (__builtin_cpu_supports("avx2") != 0) &&
           (__builtin_cpu_supports("popcnt") != 0);
  }();
  return supported;
#else
  return false;
#endif
}

static inline uint64_t sm64(uint64_t& x) noexcept {
  uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static inline uint64_t mix_seed(uint64_t a, uint64_t b, uint64_t c, uint64_t d = 0ULL) noexcept {
  uint64_t x = a ^ 0x94D049BB133111EBULL;
  sm64(x); x ^= b;
  sm64(x); x ^= c;
  sm64(x); x ^= d;
  return sm64(x);
}

struct Xoshiro256 {
  uint64_t s[4];
  explicit Xoshiro256(uint64_t seed) noexcept {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) s[i] = sm64(x);
  }
  static inline uint64_t rotl(uint64_t x, int k) noexcept { return (x << k) | (x >> (64 - k)); }
  inline uint64_t next_u64() noexcept {
    const uint64_t r = rotl(s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
  }
  inline double next_u01_open() noexcept {
    return (static_cast<double>(next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  }
};

struct CoocStats {
  double c_score_mean;
  double perfect_cb_count;
  double togetherness_mean;
  int n_empty_species;
};

// Portable scalar co-occurrence kernel (0-ULP reference path)
static CoocStats compute_cooc_bitset_scalar(const std::vector<uint64_t>& sp_bits,
                                            const std::vector<int>& r_col,
                                            int N, int S, size_t W_N,
                                            std::vector<double>* pair_c_out = nullptr) {
  int n_empty = 0;
  for (int s = 0; s < S; ++s) if (r_col[static_cast<size_t>(s)] == 0) ++n_empty;
  const int64_t n_pairs = static_cast<int64_t>(S) * static_cast<int64_t>(S - 1) / 2;
  if (n_pairs <= 0) return {NA_REAL, 0.0, NA_REAL, n_empty};

  long double sum_c = 0.0L;
  int64_t sum_perf = 0;
  long double sum_tog = 0.0L;
  if (pair_c_out) pair_c_out->assign(static_cast<size_t>(n_pairs), 0.0);

  int64_t pid = 0;
  for (int i = 0; i < S - 1; ++i) {
    const uint64_t* bi = sp_bits.data() + static_cast<size_t>(i) * W_N;
    const int64_t ri = r_col[static_cast<size_t>(i)];
    for (int j = i + 1; j < S; ++j) {
      const uint64_t* bj = sp_bits.data() + static_cast<size_t>(j) * W_N;
      const int64_t rj = r_col[static_cast<size_t>(j)];
      int64_t a = 0;
      for (size_t w = 0; w < W_N; ++w) a += popcnt64_scalar(bi[w] & bj[w]);
      const int64_t b = ri - a;
      const int64_t c = rj - a;
      const int64_t d = static_cast<int64_t>(N) - ri - rj + a;
      const long double cij = static_cast<long double>(b) * static_cast<long double>(c);
      sum_c += cij;
      if (a == 0 && ri > 0 && rj > 0) ++sum_perf;
      sum_tog += static_cast<long double>(a) * static_cast<long double>(d);
      if (pair_c_out) (*pair_c_out)[static_cast<size_t>(pid)] = static_cast<double>(cij);
      ++pid;
    }
  }
  const long double denom = static_cast<long double>(n_pairs);
  return {
    static_cast<double>(sum_c / denom),
    static_cast<double>(sum_perf),
    static_cast<double>(sum_tog / denom),
    n_empty
  };
}

#if FBC_HAS_X86_SIMD_DISPATCH
// Whole-kernel AVX2 + hardware POPCNT co-occurrence evaluator (NO fma, unaligned loads!)
FBC_TARGET_AVX2_POPCNT
static CoocStats compute_cooc_bitset_avx2_popcnt(const std::vector<uint64_t>& sp_bits,
                                                 const std::vector<int>& r_col,
                                                 int N, int S, size_t W_N,
                                                 std::vector<double>* pair_c_out = nullptr) {
  int n_empty = 0;
  for (int s = 0; s < S; ++s) if (r_col[static_cast<size_t>(s)] == 0) ++n_empty;
  const int64_t n_pairs = static_cast<int64_t>(S) * static_cast<int64_t>(S - 1) / 2;
  if (n_pairs <= 0) return {NA_REAL, 0.0, NA_REAL, n_empty};

  long double sum_c = 0.0L;
  int64_t sum_perf = 0;
  long double sum_tog = 0.0L;
  if (pair_c_out) pair_c_out->assign(static_cast<size_t>(n_pairs), 0.0);

  int64_t pid = 0;
  for (int i = 0; i < S - 1; ++i) {
    const uint64_t* bi = sp_bits.data() + static_cast<size_t>(i) * W_N;
    const int64_t ri = r_col[static_cast<size_t>(i)];
    for (int j = i + 1; j < S; ++j) {
      const uint64_t* bj = sp_bits.data() + static_cast<size_t>(j) * W_N;
      const int64_t rj = r_col[static_cast<size_t>(j)];
      int64_t a = 0;
      size_t w = 0;
#if defined(__OPTIMIZE__)
      for (; w + 4 <= W_N; w += 4) {
        const __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(bi + w));
        const __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(bj + w));
        const __m256i vand = _mm256_and_si256(va, vb);
        uint64_t lanes[4];
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(lanes), vand);
        a += static_cast<int64_t>(__builtin_popcountll(lanes[0])) +
             static_cast<int64_t>(__builtin_popcountll(lanes[1])) +
             static_cast<int64_t>(__builtin_popcountll(lanes[2])) +
             static_cast<int64_t>(__builtin_popcountll(lanes[3]));
      }
#endif
      for (; w < W_N; ++w) {
        a += static_cast<int64_t>(__builtin_popcountll(bi[w] & bj[w]));
      }
      const int64_t b = ri - a;
      const int64_t c = rj - a;
      const int64_t d = static_cast<int64_t>(N) - ri - rj + a;
      const long double cij = static_cast<long double>(b) * static_cast<long double>(c);
      sum_c += cij;
      if (a == 0 && ri > 0 && rj > 0) ++sum_perf;
      sum_tog += static_cast<long double>(a) * static_cast<long double>(d);
      if (pair_c_out) (*pair_c_out)[static_cast<size_t>(pid)] = static_cast<double>(cij);
      ++pid;
    }
  }
  const long double denom = static_cast<long double>(n_pairs);
  return {
    static_cast<double>(sum_c / denom),
    static_cast<double>(sum_perf),
    static_cast<double>(sum_tog / denom),
    n_empty
  };
}
#endif

// Bitwise hardware-popcount co-occurrence dispatcher (whole-kernel dispatch once per call!)
// non-noexcept because pair_c_out->assign() allocates when compute_pairwise = TRUE.
static CoocStats compute_cooc_bitset(const std::vector<uint64_t>& sp_bits,
                                     const std::vector<int>& r_col,
                                     int N, int S, size_t W_N,
                                     std::vector<double>* pair_c_out = nullptr) {
#if FBC_HAS_X86_SIMD_DISPATCH
  if (cpu_supports_avx2_popcnt()) {
    return compute_cooc_bitset_avx2_popcnt(sp_bits, r_col, N, S, W_N, pair_c_out);
  }
#endif
  return compute_cooc_bitset_scalar(sp_bits, r_col, N, S, W_N, pair_c_out);
}

static void pack_to_spbits(const fnull_bitmat::BinaryView& data, int N, int S, size_t W_N,
                                    std::vector<uint64_t>& sp_bits,
                                    std::vector<int>& r_col) {
  sp_bits.assign(static_cast<size_t>(S) * W_N, 0ULL);
  r_col.assign(static_cast<size_t>(S), 0);
  for (int s = 0; s < S; ++s) {
    uint64_t* bs = sp_bits.data() + static_cast<size_t>(s) * W_N;
    int cnt = 0;
    for (int i = 0; i < N; ++i) {
      if (data.has(i, s)) {
        bs[static_cast<size_t>(i >> 6)] |= (1ULL << (i & 63));
        ++cnt;
      }
    }
    r_col[static_cast<size_t>(s)] = cnt;
  }
}

}  // namespace fbc

// =============================================================================
// 1. Env-Constrained Sampler: ecospat_rank (U*p) / pps_successive (log(U)/p) /
//    calibrated bernoulli + Bitwise Co-Occurrence Evaluator
//    sampler_code: 0 = ecospat_rank, 1 = pps_successive, 2 = bernoulli
// =============================================================================
// [[Rcpp::export(rng = false)]]
List cooc_env_constrained_cpp(SEXP X_obs,
                              const NumericMatrix& P_mat,
                              int sampler_code,
                              int n_rep,
                              bool compute_pairwise,
                              int seed,
                              int n_threads) {
  const Rcpp::RObject observed_storage = fnull_bitmat::observed_input(X_obs);
  const auto observed = fnull_bitmat::make_view(observed_storage);
  const int N = observed.sites;
  const int S = observed.species;
  if (N < 1 || S < 1) stop("`X_obs` must have at least 1 site and 1 species.");
  if (n_rep < 1) stop("`n_rep` must be >= 1.");
  if (n_threads < 1) stop("`n_threads` must be >= 1.");
  if (sampler_code < 0 || sampler_code > 2) stop("Invalid `sampler_code` (%d); expected 0, 1, or 2.", sampler_code);
  if (P_mat.nrow() != N || P_mat.ncol() != S) stop("`prob_mat` dimensions must match Sites x Species matrix.");
  const int64_t n64 = static_cast<int64_t>(N);
  const int64_t s64 = static_cast<int64_t>(S);
  const int64_t W_N64 = (n64 + 63LL) / 64LL;
  if (s64 > std::numeric_limits<int64_t>::max() / W_N64) {
    stop("Bitset workspace `S * ceil(N / 64)` exceeds 64-bit budget.");
  }
  const size_t W_N = static_cast<size_t>(W_N64);
  if (compute_pairwise && s64 > 1 &&
      (s64 * (s64 - 1LL) / 2LL) > static_cast<int64_t>(R_XLEN_T_MAX)) {
    stop("Pairwise co-occurrence output exceeds supported vector length.");
  }

  std::vector<uint64_t> obs_bits;
  std::vector<int> r_obs;
  fbc::pack_to_spbits(observed, N, S, W_N, obs_bits, r_obs);

  // Pre-validate positive support feasibility for fixed-incidence samplers
  const double* P_ptr = REAL(P_mat);
  if (sampler_code == 0 || sampler_code == 1) {
    for (int s = 0; s < S; ++s) {
      int pos_cnt = 0;
      const double* ps = P_ptr + static_cast<size_t>(s) * static_cast<size_t>(N);
      for (int i = 0; i < N; ++i) if (std::isfinite(ps[i]) && ps[i] > 0.0) ++pos_cnt;
      if (pos_cnt < r_obs[static_cast<size_t>(s)]) {
        stop("env_constrained: species %d has observed incidence r = %d but only %d site(s) with positive suitability/weight.",
             s + 1, r_obs[static_cast<size_t>(s)], pos_cnt);
      }
    }
  }

  std::vector<double> obs_pair_c;
  fbc::CoocStats obs_st = fbc::compute_cooc_bitset(obs_bits, r_obs, N, S, W_N,
                                                   compute_pairwise ? &obs_pair_c : nullptr);

  const int64_t n_pairs = static_cast<int64_t>(S) * static_cast<int64_t>(S - 1) / 2;
  std::vector<double> null_c(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> null_perf(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> null_tog(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<int> null_empty_sp(static_cast<size_t>(n_rep), 0);
  // Store per-replicate pair C vectors when pairwise = TRUE (exact deterministic reduction -> 1T == NT)
  std::vector<std::vector<double>> pair_c_reps(compute_pairwise ? static_cast<size_t>(n_rep) : 0ULL);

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
      fbc::Xoshiro256 rng(fbc::mix_seed(static_cast<uint64_t>(seed), 0xE2C0ULL,
                                        static_cast<uint64_t>(rep + 1), static_cast<uint64_t>(sampler_code)));
      std::vector<uint64_t> sb(static_cast<size_t>(S) * W_N, 0ULL);
      std::vector<int> rc(static_cast<size_t>(S), 0);
      std::vector<std::pair<double, int>> keys;
      keys.reserve(static_cast<size_t>(N));

      for (int s = 0; s < S; ++s) {
        const double* ps = P_ptr + static_cast<size_t>(s) * static_cast<size_t>(N);
        uint64_t* bs = sb.data() + static_cast<size_t>(s) * W_N;
        if (sampler_code == 2) {
          // Calibrated (or raw) independent Bernoulli draws
          int cnt = 0;
          for (int i = 0; i < N; ++i) {
            const double p = ps[i];
            if (p >= 1.0 || (p > 0.0 && rng.next_u01_open() < p)) {
              bs[static_cast<size_t>(i >> 6)] |= (1ULL << (i & 63));
              ++cnt;
            }
          }
          rc[static_cast<size_t>(s)] = cnt;
        } else {
          const int rs = r_obs[static_cast<size_t>(s)];
          if (rs <= 0) { rc[static_cast<size_t>(s)] = 0; continue; }
          keys.clear();
          for (int i = 0; i < N; ++i) {
            const double p = ps[i];
            if (std::isfinite(p) && p > 0.0) {
              const double u = rng.next_u01_open();
              double sc = (sampler_code == 0) ? (u * p) : (std::log(u) / p);
              if (!std::isfinite(sc)) sc = -std::numeric_limits<double>::max();
              keys.emplace_back(sc, i);
            }
          }
          auto mid = keys.begin() + static_cast<std::ptrdiff_t>(rs);
          std::nth_element(keys.begin(), mid, keys.end(),
                           [](const auto& a, const auto& b) {
                             if (a.first != b.first) return a.first > b.first;
                             return a.second < b.second;
                           });
          for (int k = 0; k < rs; ++k) {
            const int i = keys[static_cast<size_t>(k)].second;
            bs[static_cast<size_t>(i >> 6)] |= (1ULL << (i & 63));
          }
          rc[static_cast<size_t>(s)] = rs;
        }
      }

      std::vector<double> pc_rep;
      fbc::CoocStats st = fbc::compute_cooc_bitset(sb, rc, N, S, W_N, compute_pairwise ? &pc_rep : nullptr);
      null_c[static_cast<size_t>(rep)]        = st.c_score_mean;
      null_perf[static_cast<size_t>(rep)]     = st.perfect_cb_count;
      null_tog[static_cast<size_t>(rep)]      = st.togetherness_mean;
      null_empty_sp[static_cast<size_t>(rep)] = st.n_empty_species;
      if (compute_pairwise) pair_c_reps[static_cast<size_t>(rep)] = std::move(pc_rep);
    } catch (...) {
      failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fbc_env_cooc_exc)
#endif
      {
        if (!eptr) eptr = std::current_exception();
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  List pw_out = List::create();
  if (compute_pairwise && n_pairs > 0) {
    NumericVector p_obs(static_cast<R_xlen_t>(n_pairs));
    NumericVector p_mean(static_cast<R_xlen_t>(n_pairs));
    NumericVector p_sd(static_cast<R_xlen_t>(n_pairs));
    NumericVector p_hi(static_cast<R_xlen_t>(n_pairs));
    NumericVector p_lo(static_cast<R_xlen_t>(n_pairs));
    for (int64_t pid = 0; pid < n_pairs; ++pid) {
      const double ov = obs_pair_c[static_cast<size_t>(pid)];
      const double tol = 1e-12 * std::max(1.0, std::fabs(ov));
      p_obs[static_cast<R_xlen_t>(pid)] = ov;
      double s1 = 0.0, s2 = 0.0;
      int n_hi = 0, n_lo = 0;
      for (int rep = 0; rep < n_rep; ++rep) {
        const double v = pair_c_reps[static_cast<size_t>(rep)][static_cast<size_t>(pid)];
        s1 += v;
        if (v >= ov - tol) ++n_hi;
        if (v <= ov + tol) ++n_lo;
      }
      const double mu = s1 / static_cast<double>(n_rep);
      for (int rep = 0; rep < n_rep; ++rep) {
        const double d = pair_c_reps[static_cast<size_t>(rep)][static_cast<size_t>(pid)] - mu;
        s2 += d * d;
      }
      p_mean[static_cast<R_xlen_t>(pid)] = mu;
      p_sd[static_cast<R_xlen_t>(pid)]   = (n_rep > 1) ? std::sqrt(s2 / static_cast<double>(n_rep - 1)) : NA_REAL;
      p_hi[static_cast<R_xlen_t>(pid)]   = static_cast<double>(n_hi + 1) / static_cast<double>(n_rep + 1);
      p_lo[static_cast<R_xlen_t>(pid)]   = static_cast<double>(n_lo + 1) / static_cast<double>(n_rep + 1);
    }
    pw_out = List::create(Named("obs") = p_obs, Named("null_mean") = p_mean,
                          Named("null_sd") = p_sd, Named("p_upper") = p_hi, Named("p_lower") = p_lo);
  }

  return List::create(
    Named("obs_c_score")   = obs_st.c_score_mean,
    Named("obs_perfect")   = obs_st.perfect_cb_count,
    Named("obs_tog")       = obs_st.togetherness_mean,
    Named("null_c_score")  = wrap(null_c),
    Named("null_perfect")  = wrap(null_perf),
    Named("null_tog")      = wrap(null_tog),
    Named("null_empty_sp") = wrap(null_empty_sp),
    Named("pairwise")      = pw_out
  );
}

// =============================================================================
// 2. Bitwise Co-Occurrence Evaluator over Pre-Generated Binary Matrix List
// =============================================================================
// [[Rcpp::export(rng = false)]]
List cooc_from_matrices_cpp(SEXP X_obs,
                            const List& null_mats,
                            bool compute_pairwise,
                            int n_threads) {
  const Rcpp::RObject observed_storage = fnull_bitmat::observed_input(X_obs);
  const auto observed = fnull_bitmat::make_view(observed_storage);
  const int N = observed.sites;
  const int S = observed.species;
  const int n_rep = null_mats.size();
  if (N < 1 || S < 1) stop("`X_obs` must have at least 1 site and 1 species.");
  if (n_rep < 1) stop("`null_mats` must contain at least 1 null matrix.");
  if (n_threads < 1) stop("`n_threads` must be >= 1.");
  const int64_t n64 = static_cast<int64_t>(N);
  const int64_t s64 = static_cast<int64_t>(S);
  const int64_t W_N64 = (n64 + 63LL) / 64LL;
  if (s64 > std::numeric_limits<int64_t>::max() / W_N64) {
    stop("Bitset workspace `S * ceil(N / 64)` exceeds 64-bit budget.");
  }
  const size_t W_N = static_cast<size_t>(W_N64);
  if (compute_pairwise && s64 > 1 &&
      (s64 * (s64 - 1LL) / 2LL) > static_cast<int64_t>(R_XLEN_T_MAX)) {
    stop("Pairwise co-occurrence output exceeds supported vector length.");
  }

  std::vector<uint64_t> obs_bits;
  std::vector<int> r_obs;
  fbc::pack_to_spbits(observed, N, S, W_N, obs_bits, r_obs);

  std::vector<double> obs_pair_c;
  fbc::CoocStats obs_st = fbc::compute_cooc_bitset(obs_bits, r_obs, N, S, W_N,
                                                   compute_pairwise ? &obs_pair_c : nullptr);

  // validate strict INTSXP matrix & exact dimensions on master thread BEFORE OpenMP!
  std::vector<fnull_bitmat::BinaryView> mat_ptrs;
  mat_ptrs.reserve(static_cast<size_t>(n_rep));
  for (int rep = 0; rep < n_rep; ++rep) {
    auto draw = fnull_bitmat::make_view(null_mats[rep]);
    if (draw.sites != N || draw.species != S) {
      stop("Null draw %d must match the observed matrix dimensions.", rep + 1);
    }
    mat_ptrs.push_back(draw);
  }

  const int64_t n_pairs = static_cast<int64_t>(S) * static_cast<int64_t>(S - 1) / 2;
  std::vector<double> null_c(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> null_perf(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> null_tog(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<int> null_empty_sp(static_cast<size_t>(n_rep), 0);
  std::vector<std::vector<double>> pair_c_reps(compute_pairwise ? static_cast<size_t>(n_rep) : 0ULL);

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
      std::vector<uint64_t> sb;
      std::vector<int> rc;
      fbc::pack_to_spbits(mat_ptrs[static_cast<size_t>(rep)], N, S, W_N, sb, rc);
      std::vector<double> pc_rep;
      fbc::CoocStats st = fbc::compute_cooc_bitset(sb, rc, N, S, W_N, compute_pairwise ? &pc_rep : nullptr);
      null_c[static_cast<size_t>(rep)]        = st.c_score_mean;
      null_perf[static_cast<size_t>(rep)]     = st.perfect_cb_count;
      null_tog[static_cast<size_t>(rep)]      = st.togetherness_mean;
      null_empty_sp[static_cast<size_t>(rep)] = st.n_empty_species;
      if (compute_pairwise) pair_c_reps[static_cast<size_t>(rep)] = std::move(pc_rep);
    } catch (...) {
      failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fbc_from_mats_exc)
#endif
      {
        if (!eptr) eptr = std::current_exception();
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  List pw_out = List::create();
  if (compute_pairwise && n_pairs > 0) {
    NumericVector p_obs(static_cast<R_xlen_t>(n_pairs)), p_mean(static_cast<R_xlen_t>(n_pairs));
    NumericVector p_sd(static_cast<R_xlen_t>(n_pairs)), p_hi(static_cast<R_xlen_t>(n_pairs)), p_lo(static_cast<R_xlen_t>(n_pairs));
    for (int64_t pid = 0; pid < n_pairs; ++pid) {
      const double ov = obs_pair_c[static_cast<size_t>(pid)];
      const double tol = 1e-12 * std::max(1.0, std::fabs(ov));
      p_obs[static_cast<R_xlen_t>(pid)] = ov;
      double s1 = 0.0, s2 = 0.0;
      int n_hi = 0, n_lo = 0;
      for (int rep = 0; rep < n_rep; ++rep) {
        const double v = pair_c_reps[static_cast<size_t>(rep)][static_cast<size_t>(pid)];
        s1 += v;
        if (v >= ov - tol) ++n_hi;
        if (v <= ov + tol) ++n_lo;
      }
      const double mu = s1 / static_cast<double>(n_rep);
      for (int rep = 0; rep < n_rep; ++rep) {
        const double d = pair_c_reps[static_cast<size_t>(rep)][static_cast<size_t>(pid)] - mu;
        s2 += d * d;
      }
      p_mean[static_cast<R_xlen_t>(pid)] = mu;
      p_sd[static_cast<R_xlen_t>(pid)]   = (n_rep > 1) ? std::sqrt(s2 / static_cast<double>(n_rep - 1)) : NA_REAL;
      p_hi[static_cast<R_xlen_t>(pid)]   = static_cast<double>(n_hi + 1) / static_cast<double>(n_rep + 1);
      p_lo[static_cast<R_xlen_t>(pid)]   = static_cast<double>(n_lo + 1) / static_cast<double>(n_rep + 1);
    }
    pw_out = List::create(Named("obs") = p_obs, Named("null_mean") = p_mean,
                          Named("null_sd") = p_sd, Named("p_upper") = p_hi, Named("p_lower") = p_lo);
  }

  return List::create(
    Named("obs_c_score")   = obs_st.c_score_mean,
    Named("obs_perfect")   = obs_st.perfect_cb_count,
    Named("obs_tog")       = obs_st.togetherness_mean,
    Named("null_c_score")  = wrap(null_c),
    Named("null_perfect")  = wrap(null_perf),
    Named("null_tog")      = wrap(null_tog),
    Named("null_empty_sp") = wrap(null_empty_sp),
    Named("pairwise")      = pw_out
  );
}

// =============================================================================
// 3. PAM Dispersion & Diversity Fields + Finite-Pop Variances, Schluter V,
//    Whittaker beta_W (NO undefined scalar phi!)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List pam_metrics_from_matrices_cpp(SEXP X_obs,
                                   const List& null_mats,
                                   int n_threads) {
  const Rcpp::RObject observed_storage = fnull_bitmat::observed_input(X_obs);
  const auto observed = fnull_bitmat::make_view(observed_storage);
  const int N = observed.sites;
  const int S = observed.species;
  const int n_rep = null_mats.size();
  if (N < 1 || S < 1) stop("`X_obs` must have at least 1 site and 1 species.");
  if (n_rep < 1) stop("`null_mats` must contain at least 1 null matrix.");
  if (n_threads < 1) stop("`n_threads` must be >= 1.");
  if (static_cast<int64_t>(N) > std::numeric_limits<int64_t>::max() / static_cast<int64_t>(S)) {
    stop("Matrix dimensions `N * S` exceed 64-bit budget.");
  }

  auto eval_pam = [&](const fnull_bitmat::BinaryView& data,
                      std::vector<double>& disp_cond,
                      std::vector<double>& disp_sum,
                      std::vector<double>& div_cond,
                      std::vector<double>& div_sum,
                      double glob[8]) {
    std::vector<double> q(static_cast<size_t>(N), 0.0);
    std::vector<double> r(static_cast<size_t>(S), 0.0);
    double F = 0.0;
    for (int j = 0; j < S; ++j) {
      double rj = 0.0;
      for (int i = 0; i < N; ++i) {
        if (data.has(i, j)) { q[static_cast<size_t>(i)] += 1.0; rj += 1.0; }
      }
      r[static_cast<size_t>(j)] = rj;
      F += rj;
    }

    disp_cond.assign(static_cast<size_t>(N), NA_REAL);
    disp_sum.assign(static_cast<size_t>(N), 0.0);
    div_cond.assign(static_cast<size_t>(S), NA_REAL);
    div_sum.assign(static_cast<size_t>(S), 0.0);

    std::vector<double> xr(static_cast<size_t>(N), 0.0);
    for (int j = 0; j < S; ++j) {
      const double rj = r[static_cast<size_t>(j)];
      double xtq = 0.0;
      for (int i = 0; i < N; ++i) {
        if (data.has(i, j)) {
          xr[static_cast<size_t>(i)] += rj;
          xtq += q[static_cast<size_t>(i)];
        }
      }
      div_sum[static_cast<size_t>(j)] = xtq;
      if (rj > 0.0) div_cond[static_cast<size_t>(j)] = xtq / rj;
    }

    const double inv_N = 1.0 / static_cast<double>(N);
    const double inv_S = 1.0 / static_cast<double>(S);
    double sum_dc = 0.0; int cnt_dc = 0;
    double sum_ds = 0.0;
    for (int i = 0; i < N; ++i) {
      disp_sum[static_cast<size_t>(i)] = xr[static_cast<size_t>(i)] * inv_N;
      sum_ds += disp_sum[static_cast<size_t>(i)];
      if (q[static_cast<size_t>(i)] > 0.0) {
        disp_cond[static_cast<size_t>(i)] = xr[static_cast<size_t>(i)] / q[static_cast<size_t>(i)];
        sum_dc += disp_cond[static_cast<size_t>(i)];
        ++cnt_dc;
      }
    }
    double sum_vc = 0.0; int cnt_vc = 0;
    for (int j = 0; j < S; ++j) {
      if (std::isfinite(div_cond[static_cast<size_t>(j)])) {
        sum_vc += div_cond[static_cast<size_t>(j)];
        ++cnt_vc;
      }
    }

    // Finite-population variances (/ N and / S), Schluter V, Whittaker beta_W
    const double q_bar = F * inv_N;
    const double r_bar = F * inv_S;
    double var_q = 0.0, var_r = 0.0, sum_p1p = 0.0;
    for (int i = 0; i < N; ++i) { double d = q[static_cast<size_t>(i)] - q_bar; var_q += d * d; }
    var_q *= inv_N;
    for (int j = 0; j < S; ++j) {
      double d = r[static_cast<size_t>(j)] - r_bar;
      var_r += d * d;
      double pj = r[static_cast<size_t>(j)] * inv_N;
      sum_p1p += pj * (1.0 - pj);
    }
    var_r *= inv_S;

    const double mean_dc = (cnt_dc > 0) ? (sum_dc / static_cast<double>(cnt_dc)) : NA_REAL;
    double var_dc = NA_REAL;
    if (cnt_dc > 0) {
      double s2 = 0.0;
      for (int i = 0; i < N; ++i) {
        if (std::isfinite(disp_cond[static_cast<size_t>(i)])) {
          double d = disp_cond[static_cast<size_t>(i)] - mean_dc;
          s2 += d * d;
        }
      }
      var_dc = s2 / static_cast<double>(cnt_dc);
    }

    glob[0] = var_q;
    glob[1] = var_r;
    glob[2] = (sum_p1p > 1e-15) ? (var_q / sum_p1p) : NA_REAL;
    glob[3] = (F > 0.0) ? (static_cast<double>(S) / q_bar) : NA_REAL;
    glob[4] = mean_dc;
    glob[5] = var_dc;
    glob[6] = sum_ds * inv_N;
    glob[7] = (cnt_vc > 0) ? (sum_vc / static_cast<double>(cnt_vc)) : NA_REAL;
  };

  std::vector<double> obs_dc, obs_ds, obs_vc, obs_vs;
  double obs_glob[8];
  eval_pam(observed, obs_dc, obs_ds, obs_vc, obs_vs, obs_glob);

  // validate strict INTSXP matrix & exact dimensions on master thread BEFORE OpenMP!
  std::vector<fnull_bitmat::BinaryView> ptrs;
  ptrs.reserve(static_cast<size_t>(n_rep));
  for (int rep = 0; rep < n_rep; ++rep) {
    auto draw = fnull_bitmat::make_view(null_mats[rep]);
    if (draw.sites != N || draw.species != S) {
      stop("Null draw %d must match the observed matrix dimensions.", rep + 1);
    }
    ptrs.push_back(draw);
  }

  std::vector<std::vector<double>> null_glob(static_cast<size_t>(n_rep), std::vector<double>(8, NA_REAL));
  std::vector<std::vector<double>> null_dc(static_cast<size_t>(n_rep));
  std::vector<std::vector<double>> null_vc(static_cast<size_t>(n_rep));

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
      std::vector<double> dc, ds, vc, vs;
      double g[8];
      eval_pam(ptrs[static_cast<size_t>(rep)], dc, ds, vc, vs, g);
      for (int k = 0; k < 8; ++k) null_glob[static_cast<size_t>(rep)][static_cast<size_t>(k)] = g[k];
      null_dc[static_cast<size_t>(rep)] = std::move(dc);
      null_vc[static_cast<size_t>(rep)] = std::move(vc);
    } catch (...) {
      failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fbc_pam_exc)
#endif
      {
        if (!eptr) eptr = std::current_exception();
      }
    }
  }
  if (eptr) std::rethrow_exception(eptr);

  NumericMatrix glob_mat(n_rep, 8);
  for (int rep = 0; rep < n_rep; ++rep)
    for (int k = 0; k < 8; ++k)
      glob_mat(rep, k) = null_glob[static_cast<size_t>(rep)][static_cast<size_t>(k)];

  // Deterministic per-site dispersion & per-species diversity field null mean/SD/p
  auto summarize_field = [&](const std::vector<double>& obs_f, const std::vector<std::vector<double>>& null_f) {
    const size_t M = obs_f.size();
    NumericVector f_mean(M, NA_REAL), f_sd(M, NA_REAL), f_ses(M, NA_REAL), f_p(M, NA_REAL);
    IntegerVector f_nval(M, 0), f_inv(M, 0);
    for (size_t i = 0; i < M; ++i) {
      const double ov = obs_f[i];
      if (!std::isfinite(ov)) continue;
      const double tol = 1e-12 * std::max(1.0, std::fabs(ov));
      double s1 = 0.0, s2 = 0.0, max_diff = 0.0;
      int nv = 0, n_hi = 0, n_lo = 0;
      for (int rep = 0; rep < n_rep; ++rep) {
        const double v = null_f[static_cast<size_t>(rep)][i];
        if (!std::isfinite(v)) continue;
        s1 += v; ++nv;
        max_diff = std::max(max_diff, std::fabs(v - ov));
        if (v >= ov - tol) ++n_hi;
        if (v <= ov + tol) ++n_lo;
      }
      f_nval[static_cast<R_xlen_t>(i)] = nv;
      if (nv == 0) continue;
      const double mu = s1 / static_cast<double>(nv);
      f_mean[static_cast<R_xlen_t>(i)] = mu;
      for (int rep = 0; rep < n_rep; ++rep) {
        const double v = null_f[static_cast<size_t>(rep)][i];
        if (std::isfinite(v)) { double d = v - mu; s2 += d * d; }
      }
      if (nv > 1) {
        const double sd = std::sqrt(s2 / static_cast<double>(nv - 1));
        if (sd <= tol && max_diff <= tol) {
          f_sd[static_cast<R_xlen_t>(i)]  = 0.0;
          f_ses[static_cast<R_xlen_t>(i)] = NA_REAL;
          f_p[static_cast<R_xlen_t>(i)]   = 1.0;
          f_inv[static_cast<R_xlen_t>(i)] = 1;
        } else {
          f_sd[static_cast<R_xlen_t>(i)]  = sd;
          f_ses[static_cast<R_xlen_t>(i)] = (sd > 0.0) ? ((ov - mu) / sd) : NA_REAL;
          const double ph = static_cast<double>(n_hi + 1) / static_cast<double>(nv + 1);
          const double pl = static_cast<double>(n_lo + 1) / static_cast<double>(nv + 1);
          f_p[static_cast<R_xlen_t>(i)]   = std::min(1.0, 2.0 * std::min(ph, pl));
        }
      } else {
        // preserve NA sample SD when nv == 1 (never infer zero dispersion from one draw!)
        f_sd[static_cast<R_xlen_t>(i)]  = NA_REAL;
        f_ses[static_cast<R_xlen_t>(i)] = NA_REAL;
        const double ph = static_cast<double>(n_hi + 1) / static_cast<double>(nv + 1);
        const double pl = static_cast<double>(n_lo + 1) / static_cast<double>(nv + 1);
        f_p[static_cast<R_xlen_t>(i)]   = std::min(1.0, 2.0 * std::min(ph, pl));
      }
    }
    return List::create(Named("obs") = wrap(obs_f), Named("null_mean") = f_mean, Named("null_sd") = f_sd,
                        Named("SES") = f_ses, Named("p_value") = f_p, Named("n_valid") = f_nval,
                        Named("invariant") = f_inv);
  };

  NumericVector obs_g(8);
  for (int k = 0; k < 8; ++k) obs_g[k] = obs_glob[k];

  return List::create(
    Named("obs_global")     = obs_g,
    Named("null_global")    = glob_mat,
    Named("dispersion_cond") = summarize_field(obs_dc, null_dc),
    Named("dispersion_sum")  = wrap(obs_ds),
    Named("diversity_cond")  = summarize_field(obs_vc, null_vc),
    Named("diversity_sum")   = wrap(obs_vs)
  );
}

// Internal forced scalar-vs-SIMD parity hook (not exported in NAMESPACE)
// [[Rcpp::export(rng = false)]]
List cooc_simd_parity_cpp(SEXP X_obs) {
  const Rcpp::RObject observed_storage = fnull_bitmat::observed_input(X_obs);
  const auto observed = fnull_bitmat::make_view(observed_storage);
  const int N = observed.sites;
  const int S = observed.species;
  if (N < 1 || S < 1) stop("`X_obs` must have at least 1 site and 1 species.");
  const size_t W_N = (static_cast<size_t>(N) + 63ULL) / 64ULL;
  std::vector<uint64_t> bits;
  std::vector<int> r_col;
  fbc::pack_to_spbits(observed, N, S, W_N, bits, r_col);

  std::vector<double> pw_scalar, pw_simd;
  fbc::CoocStats st_scalar = fbc::compute_cooc_bitset_scalar(bits, r_col, N, S, W_N, &pw_scalar);
  const bool has_simd = fbc::cpu_supports_avx2_popcnt();
  fbc::CoocStats st_simd = st_scalar;
#if FBC_HAS_X86_SIMD_DISPATCH
  if (has_simd) {
    st_simd = fbc::compute_cooc_bitset_avx2_popcnt(bits, r_col, N, S, W_N, &pw_simd);
  } else {
    pw_simd = pw_scalar;
  }
#else
  pw_simd = pw_scalar;
#endif

  return List::create(
    Named("has_avx2_popcnt") = has_simd,
    Named("scalar") = List::create(
      Named("c_score") = st_scalar.c_score_mean,
      Named("perfect") = st_scalar.perfect_cb_count,
      Named("tog")     = st_scalar.togetherness_mean,
      Named("empty")   = st_scalar.n_empty_species,
      Named("pair_c")  = wrap(pw_scalar)
    ),
    Named("simd") = List::create(
      Named("c_score") = st_simd.c_score_mean,
      Named("perfect") = st_simd.perfect_cb_count,
      Named("tog")     = st_simd.togetherness_mean,
      Named("empty")   = st_simd.n_empty_species,
      Named("pair_c")  = wrap(pw_simd)
    )
  );
}
