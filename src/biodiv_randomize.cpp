#include <Rcpp.h>
#include "bitmat.h"
#include "spatial_grid.h"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numeric>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define FBR_HAS_X86_SIMD_DISPATCH 1
#include <immintrin.h>
#if defined(__MINGW32__)
#define FBR_TARGET_AVX2_POPCNT __attribute__((target("avx2,popcnt"), force_align_arg_pointer, noinline))
#else
#define FBR_TARGET_AVX2_POPCNT __attribute__((target("avx2,popcnt"), noinline))
#endif
#else
#define FBR_HAS_X86_SIMD_DISPATCH 0
#endif

using namespace Rcpp;

namespace fbr {

static inline int popcnt64_scalar(uint64_t x) noexcept {
  x = x - ((x >> 1) & 0x5555555555555555ULL);
  x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
  return static_cast<int>((((x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL) * 0x0101010101010101ULL) >> 56);
}

static inline bool cpu_supports_avx2_popcnt() noexcept {
#if FBR_HAS_X86_SIMD_DISPATCH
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

static inline int ctz64(uint64_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(x);
#else
  int c = 0;
  while ((x & 1ULL) == 0ULL) { x >>= 1; ++c; }
  return c;
#endif
}

static inline uint64_t sm64(uint64_t& x) noexcept {
  uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static inline uint64_t mix_seed(uint64_t a, uint64_t b, uint64_t c, uint64_t d = 0ULL) noexcept {
  uint64_t x = a ^ 0xA5A5A5A55A5A5A5AULL;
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
    // Strictly in (0, 1) for safe log(u) in Efraimidis-Spirakis PPS sampling!
    return (static_cast<double>(next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  }
  inline uint64_t next_below(uint64_t bound) noexcept {
    if (bound <= 1ULL) return 0ULL;
    uint64_t th = (-bound) % bound;
    for (;;) {
      uint64_t r = next_u64();
      if (r >= th) return r % bound;
    }
  }
};

// Exact Efraimidis-Spirakis (2006) successive weighted sampling without replacement (PPS):
// Key k_i = log(U_i) / w_i (monotone equivalent of U_i^(1/w_i), zero underflow!), select top-m largest keys!
static void sample_pps_wor(const std::vector<int64_t>& ids,
                           const std::vector<double>& wts,
                           int64_t m,
                           Xoshiro256& rng,
                           std::vector<int64_t>& chosen) {
  chosen.clear();
  if (m <= 0) return;
  const size_t n = ids.size();
  std::vector<std::pair<double, int64_t>> keys;
  keys.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    if (wts[i] > 0.0) {
      const double u = rng.next_u01_open();
      keys.emplace_back(std::log(u) / wts[i], ids[i]);
    }
  }
  if (static_cast<int64_t>(keys.size()) < m) {
    // Feasibility is pre-validated on master thread before OpenMP (zero Rcpp::stop inside OMP!)
    m = static_cast<int64_t>(keys.size());
  }
  if (m <= 0) return;
  auto mid = keys.begin() + static_cast<std::ptrdiff_t>(m);
  std::nth_element(keys.begin(), mid, keys.end(),
                   [](const auto& a, const auto& b) {
                     if (a.first != b.first) return a.first > b.first;
                     return a.second < b.second;
                   });
  chosen.reserve(static_cast<size_t>(m));
  for (int64_t i = 0; i < m; ++i) chosen.push_back(keys[static_cast<size_t>(i)].second);
}

// Uniform without-replacement sample of m items from ids
static void sample_uniform_wor(std::vector<int64_t>& ids,
                               int64_t m,
                               Xoshiro256& rng,
                               std::vector<int64_t>& chosen) {
  chosen.clear();
  if (m <= 0) return;
  const int64_t n = static_cast<int64_t>(ids.size());
  if (n < m) m = n;  // Pre-validated before OpenMP (zero Rcpp::stop inside OMP!)
  if (m <= 0) return;
  chosen.reserve(static_cast<size_t>(m));
  for (int64_t i = 0; i < m; ++i) {
    int64_t j = i + static_cast<int64_t>(rng.next_below(static_cast<uint64_t>(n - i)));
    std::swap(ids[static_cast<size_t>(i)], ids[static_cast<size_t>(j)]);
    chosen.push_back(ids[static_cast<size_t>(i)]);
  }
}

// Bitwise Strona Curveball trade between two sites respecting optional permanent admissible_mask!
// Portable scalar path (0-ULP reference).
static bool curveball_trade_pair_masked_scalar(uint64_t* r1, uint64_t* r2,
                                               const uint64_t* m1, const uint64_t* m2,
                                               bool has_mask, size_t W,
                                               Xoshiro256& rng,
                                               std::vector<int>& pool,
                                               std::vector<uint64_t>& old1) {
  int k1 = 0, k2 = 0;
  for (size_t w = 0; w < W; ++w) {
    uint64_t both_adm = has_mask ? (m1[w] & m2[w]) : ~0ULL;
    uint64_t d = (r1[w] ^ r2[w]) & both_adm;
    k1 += popcnt64_scalar(r1[w] & d);
    k2 += popcnt64_scalar(r2[w] & d);
  }
  if (k1 == 0 || k2 == 0) return false;

  pool.clear();
  if (old1.size() < W) old1.resize(W);
  for (size_t w = 0; w < W; ++w) {
    old1[w] = r1[w];
    uint64_t both_adm = has_mask ? (m1[w] & m2[w]) : ~0ULL;
    uint64_t d = (r1[w] ^ r2[w]) & both_adm;
    int base = static_cast<int>(w << 6);
    uint64_t u = d;
    while (u) {
      pool.push_back(base + ctz64(u));
      u &= (u - 1ULL);
    }
    r1[w] &= ~d;
    r2[w] &= ~d;
  }
  const int tot = static_cast<int>(pool.size());
  for (int i = 0; i < k1; ++i) {
    int j = i + static_cast<int>(rng.next_below(static_cast<uint64_t>(tot - i)));
    std::swap(pool[static_cast<size_t>(i)], pool[static_cast<size_t>(j)]);
    int sp = pool[static_cast<size_t>(i)];
    r1[static_cast<size_t>(sp >> 6)] |= (1ULL << (sp & 63));
  }
  for (int i = k1; i < tot; ++i) {
    int sp = pool[static_cast<size_t>(i)];
    r2[static_cast<size_t>(sp >> 6)] |= (1ULL << (sp & 63));
  }
  bool changed = false;
  for (size_t w = 0; w < W; ++w) {
    if (r1[w] != old1[w]) { changed = true; break; }
  }
  return changed;
}

// Whole-kernel scalar Curveball trade driver (0-ULP reference)
static void run_curveball_trades_scalar(std::vector<uint64_t>& state,
                                        const std::vector<uint64_t>& mask_bits,
                                        bool has_mask, int N, size_t W,
                                        int group_mode,
                                        const std::vector<std::vector<int>>& sp_nbr_vec,
                                        const std::vector<std::vector<int>>* grp_ptr,
                                        const std::vector<uint64_t>* cdf_ptr,
                                        uint64_t grp_tot,
                                        int n_tr,
                                        Xoshiro256& rng,
                                        std::vector<int>& pool,
                                        std::vector<uint64_t>& old1_buf,
                                        int64_t& att_c, int64_t& eff_c) {
  if (N < 2) return;
  for (int t = 0; t < n_tr; ++t) {
    int i1 = -1, i2 = -1;
    if (group_mode == 0) {
      i1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
      i2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N - 1)));
      if (i2 >= i1) ++i2;
    } else if (group_mode == 4) {
      i1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
      const auto& nb = sp_nbr_vec[static_cast<size_t>(i1)];
      if (nb.empty()) continue;
      i2 = nb[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(nb.size())))];
    } else {
      if (grp_ptr->empty() || grp_tot == 0ULL) break;
      const uint64_t u_pair = rng.next_below(grp_tot);
      size_t gi = static_cast<size_t>(std::upper_bound(cdf_ptr->begin(), cdf_ptr->end(), u_pair) - cdf_ptr->begin());
      if (gi >= grp_ptr->size()) gi = grp_ptr->size() - 1;
      const auto& g = (*grp_ptr)[gi];
      const size_t gs = g.size();
      size_t a = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(gs)));
      size_t b = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(gs - 1)));
      if (b >= a) ++b;
      i1 = g[a]; i2 = g[b];
    }
    ++att_c;
    const uint64_t* m1 = has_mask ? (mask_bits.data() + static_cast<size_t>(i1) * W) : nullptr;
    const uint64_t* m2 = has_mask ? (mask_bits.data() + static_cast<size_t>(i2) * W) : nullptr;
    if (curveball_trade_pair_masked_scalar(state.data() + static_cast<size_t>(i1) * W,
                                           state.data() + static_cast<size_t>(i2) * W,
                                           m1, m2, has_mask, W, rng, pool, old1_buf)) {
      ++eff_c;
    }
  }
}

#if FBR_HAS_X86_SIMD_DISPATCH
// Whole-kernel AVX2 + hardware POPCNT Curveball trade driver (NO fma, unaligned loads!)
FBR_TARGET_AVX2_POPCNT
static void run_curveball_trades_avx2_popcnt(std::vector<uint64_t>& state,
                                             const std::vector<uint64_t>& mask_bits,
                                             bool has_mask, int N, size_t W,
                                             int group_mode,
                                             const std::vector<std::vector<int>>& sp_nbr_vec,
                                             const std::vector<std::vector<int>>* grp_ptr,
                                             const std::vector<uint64_t>* cdf_ptr,
                                             uint64_t grp_tot,
                                             int n_tr,
                                             Xoshiro256& rng,
                                             std::vector<int>& pool,
                                             std::vector<uint64_t>& old1_buf,
                                             int64_t& att_c, int64_t& eff_c) {
  if (N < 2) return;
  if (old1_buf.size() < W) old1_buf.resize(W);
  for (int t = 0; t < n_tr; ++t) {
    int i1 = -1, i2 = -1;
    if (group_mode == 0) {
      i1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
      i2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N - 1)));
      if (i2 >= i1) ++i2;
    } else if (group_mode == 4) {
      i1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
      const auto& nb = sp_nbr_vec[static_cast<size_t>(i1)];
      if (nb.empty()) continue;
      i2 = nb[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(nb.size())))];
    } else {
      if (grp_ptr->empty() || grp_tot == 0ULL) break;
      const uint64_t u_pair = rng.next_below(grp_tot);
      size_t gi = static_cast<size_t>(std::upper_bound(cdf_ptr->begin(), cdf_ptr->end(), u_pair) - cdf_ptr->begin());
      if (gi >= grp_ptr->size()) gi = grp_ptr->size() - 1;
      const auto& g = (*grp_ptr)[gi];
      const size_t gs = g.size();
      size_t a = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(gs)));
      size_t b = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(gs - 1)));
      if (b >= a) ++b;
      i1 = g[a]; i2 = g[b];
    }
    ++att_c;
    uint64_t* r1 = state.data() + static_cast<size_t>(i1) * W;
    uint64_t* r2 = state.data() + static_cast<size_t>(i2) * W;
    const uint64_t* m1 = has_mask ? (mask_bits.data() + static_cast<size_t>(i1) * W) : nullptr;
    const uint64_t* m2 = has_mask ? (mask_bits.data() + static_cast<size_t>(i2) * W) : nullptr;

    int k1 = 0, k2 = 0;
    size_t w = 0;
#if defined(__OPTIMIZE__)
    for (; w + 4 <= W; w += 4) {
      const __m256i vr1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(r1 + w));
      const __m256i vr2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(r2 + w));
      __m256i vd = _mm256_xor_si256(vr1, vr2);
      if (has_mask) {
        const __m256i vm1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(m1 + w));
        const __m256i vm2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(m2 + w));
        vd = _mm256_and_si256(vd, _mm256_and_si256(vm1, vm2));
      }
      const __m256i v1 = _mm256_and_si256(vr1, vd);
      const __m256i v2 = _mm256_and_si256(vr2, vd);
      uint64_t l1[4], l2[4];
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(l1), v1);
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(l2), v2);
      k1 += __builtin_popcountll(l1[0]) + __builtin_popcountll(l1[1]) +
            __builtin_popcountll(l1[2]) + __builtin_popcountll(l1[3]);
      k2 += __builtin_popcountll(l2[0]) + __builtin_popcountll(l2[1]) +
            __builtin_popcountll(l2[2]) + __builtin_popcountll(l2[3]);
    }
#endif
    for (; w < W; ++w) {
      const uint64_t both_adm = has_mask ? (m1[w] & m2[w]) : ~0ULL;
      const uint64_t d = (r1[w] ^ r2[w]) & both_adm;
      k1 += __builtin_popcountll(r1[w] & d);
      k2 += __builtin_popcountll(r2[w] & d);
    }
    if (k1 == 0 || k2 == 0) continue;

    pool.clear();
    for (size_t ww = 0; ww < W; ++ww) {
      old1_buf[ww] = r1[ww];
      const uint64_t both_adm = has_mask ? (m1[ww] & m2[ww]) : ~0ULL;
      const uint64_t d = (r1[ww] ^ r2[ww]) & both_adm;
      const int base = static_cast<int>(ww << 6);
      uint64_t u = d;
      while (u) {
        pool.push_back(base + __builtin_ctzll(u));
        u &= (u - 1ULL);
      }
      r1[ww] &= ~d;
      r2[ww] &= ~d;
    }
    const int tot = static_cast<int>(pool.size());
    for (int i = 0; i < k1; ++i) {
      int j = i + static_cast<int>(rng.next_below(static_cast<uint64_t>(tot - i)));
      std::swap(pool[static_cast<size_t>(i)], pool[static_cast<size_t>(j)]);
      int sp = pool[static_cast<size_t>(i)];
      r1[static_cast<size_t>(sp >> 6)] |= (1ULL << (sp & 63));
    }
    for (int i = k1; i < tot; ++i) {
      int sp = pool[static_cast<size_t>(i)];
      r2[static_cast<size_t>(sp >> 6)] |= (1ULL << (sp & 63));
    }
    bool changed = false;
    for (size_t ww = 0; ww < W; ++ww) {
      if (r1[ww] != old1_buf[ww]) { changed = true; break; }
    }
    if (changed) ++eff_c;
  }
}
#endif

static inline void run_curveball_trades(std::vector<uint64_t>& state,
                                        const std::vector<uint64_t>& mask_bits,
                                        bool has_mask, int N, size_t W,
                                        int group_mode,
                                        const std::vector<std::vector<int>>& sp_nbr_vec,
                                        const std::vector<std::vector<int>>* grp_ptr,
                                        const std::vector<uint64_t>* cdf_ptr,
                                        uint64_t grp_tot,
                                        int n_tr,
                                        Xoshiro256& rng,
                                        std::vector<int>& pool,
                                        std::vector<uint64_t>& old1_buf,
                                        int64_t& att_c, int64_t& eff_c,
                                        bool use_simd) {
#if FBR_HAS_X86_SIMD_DISPATCH
  if (use_simd) {
    run_curveball_trades_avx2_popcnt(state, mask_bits, has_mask, N, W, group_mode,
                                     sp_nbr_vec, grp_ptr, cdf_ptr, grp_tot, n_tr,
                                     rng, pool, old1_buf, att_c, eff_c);
    return;
  }
#else
  (void)use_simd;
#endif
  run_curveball_trades_scalar(state, mask_bits, has_mask, N, W, group_mode,
                              sp_nbr_vec, grp_ptr, cdf_ptr, grp_tot, n_tr,
                              rng, pool, old1_buf, att_c, eff_c);
}

// Cumulative choose(|g|, 2) weights for uniform within-group site-pair selection
static uint64_t build_group_pair_cdf(const std::vector<std::vector<int>>& groups,
                                     std::vector<uint64_t>& cdf) {
  cdf.clear();
  cdf.reserve(groups.size());
  uint64_t acc = 0ULL;
  for (const auto& g : groups) {
    const uint64_t gs = static_cast<uint64_t>(g.size());
    const uint64_t pairs = (gs >= 2ULL) ? (gs * (gs - 1ULL) / 2ULL) : 0ULL;
    acc += pairs;
    cdf.push_back(acc);
  }
  return acc;
}

// Reversible multistratum directed-cycle trade between two rows (r1, r2).
// Walks directed edges c1[j] -> c2[j] up to length plen <= n_cats (unlocks length-16 cycles and 3x3 Latin squares).
// Preserves exact row and column category multisets and skips structural NA (< 0) cells.
static bool cat_cycle_trade_rows(int* c1, int* c2,
                                 double* v1, double* v2,
                                 bool has_cont,
                                 int S, int n_cats,
                                 Xoshiro256& rng,
                                 std::vector<int>& diff_cols,
                                 std::vector<std::vector<int>>& adj,
                                 std::vector<int>& pos_in_path,
                                 std::vector<int>& path_col) {
  if (n_cats <= 2 || S < 2) return false;
  diff_cols.clear();
  for (int b = 0; b < n_cats; ++b) adj[static_cast<size_t>(b)].clear();
  for (int j = 0; j < S; ++j) {
    const int a = c1[j], b = c2[j];
    if (a >= 0 && b >= 0 && a != b && a < n_cats && b < n_cats) {
      diff_cols.push_back(j);
      adj[static_cast<size_t>(a)].push_back(j);
    }
  }
  if (diff_cols.size() < 2) return false;

  std::fill(pos_in_path.begin(), pos_in_path.end(), -1);
  const int start_col = diff_cols[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(diff_cols.size())))];
  int cur_v = c1[start_col];
  pos_in_path[static_cast<size_t>(cur_v)] = 0;
  path_col[0] = start_col;
  cur_v = c2[start_col];
  int plen = 1;

  while (plen <= n_cats) {
    if (pos_in_path[static_cast<size_t>(cur_v)] >= 0) {
      const int cyc_start = pos_in_path[static_cast<size_t>(cur_v)];
      const int cyc_len = plen - cyc_start;
      if (cyc_len >= 2 && (rng.next_u64() & 1ULL)) {
        for (int k = cyc_start; k < plen; ++k) {
          const int j = path_col[static_cast<size_t>(k)];
          std::swap(c1[j], c2[j]);
          if (has_cont) std::swap(v1[j], v2[j]);
        }
        return true;
      }
      return false;
    }
    if (plen >= n_cats) return false;
    const auto& out_edges = adj[static_cast<size_t>(cur_v)];
    if (out_edges.empty()) return false;
    const int next_col = out_edges[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(out_edges.size())))];
    pos_in_path[static_cast<size_t>(cur_v)] = plen;
    path_col[static_cast<size_t>(plen)] = next_col;
    cur_v = c2[next_col];
    ++plen;
  }
  return false;
}

// Reversible multistratum directed-cycle trade between two columns (j1, j2).
static bool cat_cycle_trade_cols(int* cur_c, double* cur_v,
                                 bool has_cont,
                                 int N, int S, int j1, int j2, int n_cats,
                                 Xoshiro256& rng,
                                 std::vector<int>& diff_rows,
                                 std::vector<std::vector<int>>& adj,
                                 std::vector<int>& pos_in_path,
                                 std::vector<int>& path_row) {
  if (n_cats <= 2 || N < 2) return false;
  diff_rows.clear();
  for (int b = 0; b < n_cats; ++b) adj[static_cast<size_t>(b)].clear();
  for (int i = 0; i < N; ++i) {
    const size_t r_off = static_cast<size_t>(i) * static_cast<size_t>(S);
    const int a = cur_c[r_off + static_cast<size_t>(j1)];
    const int b = cur_c[r_off + static_cast<size_t>(j2)];
    if (a >= 0 && b >= 0 && a != b && a < n_cats && b < n_cats) {
      diff_rows.push_back(i);
      adj[static_cast<size_t>(a)].push_back(i);
    }
  }
  if (diff_rows.size() < 2) return false;

  std::fill(pos_in_path.begin(), pos_in_path.end(), -1);
  const int start_row = diff_rows[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(diff_rows.size())))];
  int cur_vtx = cur_c[static_cast<size_t>(start_row) * static_cast<size_t>(S) + static_cast<size_t>(j1)];
  pos_in_path[static_cast<size_t>(cur_vtx)] = 0;
  path_row[0] = start_row;
  cur_vtx = cur_c[static_cast<size_t>(start_row) * static_cast<size_t>(S) + static_cast<size_t>(j2)];
  int plen = 1;

  while (plen <= n_cats) {
    if (pos_in_path[static_cast<size_t>(cur_vtx)] >= 0) {
      const int cyc_start = pos_in_path[static_cast<size_t>(cur_vtx)];
      const int cyc_len = plen - cyc_start;
      if (cyc_len >= 2 && (rng.next_u64() & 1ULL)) {
        for (int k = cyc_start; k < plen; ++k) {
          const int i = path_row[static_cast<size_t>(k)];
          const size_t r_off = static_cast<size_t>(i) * static_cast<size_t>(S);
          std::swap(cur_c[r_off + static_cast<size_t>(j1)], cur_c[r_off + static_cast<size_t>(j2)]);
          if (has_cont) {
            std::swap(cur_v[r_off + static_cast<size_t>(j1)], cur_v[r_off + static_cast<size_t>(j2)]);
          }
        }
        return true;
      }
      return false;
    }
    if (plen >= n_cats) return false;
    const auto& out_edges = adj[static_cast<size_t>(cur_vtx)];
    if (out_edges.empty()) return false;
    const int next_row = out_edges[static_cast<size_t>(rng.next_below(static_cast<uint64_t>(out_edges.size())))];
    pos_in_path[static_cast<size_t>(cur_vtx)] = plen;
    path_row[static_cast<size_t>(plen)] = next_row;
    cur_vtx = cur_c[static_cast<size_t>(next_row) * static_cast<size_t>(S) + static_cast<size_t>(j2)];
    ++plen;
  }
  return false;
}

// Symmetric 3-row / 2-column multiset-preserving swap move for K > 2 categories.
// Unlocks multi-row Latin-square cycles while preserving exact row & column multisets and detailed balance.
static bool cat_3row_colswap(int* cur_c, double* cur_v,
                             bool has_cont,
                             int N, int S,
                             Xoshiro256& rng) {
  if (N < 3 || S < 2) return false;
  int r[3];
  r[0] = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
  r[1] = static_cast<int>(rng.next_below(static_cast<uint64_t>(N - 1)));
  if (r[1] >= r[0]) ++r[1];
  r[2] = static_cast<int>(rng.next_below(static_cast<uint64_t>(N - 2)));
  const int lo = std::min(r[0], r[1]);
  const int hi = std::max(r[0], r[1]);
  if (r[2] >= lo) ++r[2];
  if (r[2] >= hi) ++r[2];

  int c1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S)));
  int c2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S - 1)));
  if (c2 >= c1) ++c2;

  int a[3], b[3];
  bool any_diff = false;
  for (int k = 0; k < 3; ++k) {
    const size_t r_off = static_cast<size_t>(r[k]) * static_cast<size_t>(S);
    a[k] = cur_c[r_off + static_cast<size_t>(c1)];
    b[k] = cur_c[r_off + static_cast<size_t>(c2)];
    if (a[k] < 0 || b[k] < 0) return false;
    if (a[k] != b[k]) any_diff = true;
  }
  if (!any_diff) return false;

  auto sort3 = [](int x[3]) noexcept {
    if (x[0] > x[1]) std::swap(x[0], x[1]);
    if (x[1] > x[2]) std::swap(x[1], x[2]);
    if (x[0] > x[1]) std::swap(x[0], x[1]);
  };
  sort3(a);
  sort3(b);
  if (a[0] == b[0] && a[1] == b[1] && a[2] == b[2] && (rng.next_u64() & 1ULL)) {
    for (int k = 0; k < 3; ++k) {
      const size_t r_off = static_cast<size_t>(r[k]) * static_cast<size_t>(S);
      std::swap(cur_c[r_off + static_cast<size_t>(c1)], cur_c[r_off + static_cast<size_t>(c2)]);
      if (has_cont) {
        std::swap(cur_v[r_off + static_cast<size_t>(c1)], cur_v[r_off + static_cast<size_t>(c2)]);
      }
    }
    return true;
  }
  return false;
}

// Compute random grid or random hex tile groups for spatial tiling (matches fastbiodiv canape.R!)
// exact (gx, gy) integer coordinate pair grouping with representability checks (zero XOR collisions!)
static void assign_random_tiles(const double* x, const double* y, int N,
                                int tile_mode, double dx, double dy,
                                Xoshiro256& rng,
                                std::vector<std::vector<int>>& groups) {
  groups.clear();
  if (!std::isfinite(dx) || !std::isfinite(dy) || dx <= 0.0 || dy <= 0.0) return;
  static constexpr double SQRT3          = 1.7320508075688772935;
  static constexpr double INV_SQRT3      = 0.5773502691896257645;
  static constexpr double TWO_OVER_SQRT3 = 1.1547005383792515290;
  // Exact periodic shift matching biodiv_multiphylo.cpp:316-328
  const double ox = rng.next_u01_open() * dx;
  const double oy = (tile_mode == 2) ? (rng.next_u01_open() * dy) : (rng.next_u01_open() * (SQRT3 * dx));
  struct TileKey {
    int64_t gx;
    int64_t gy;
    int idx;
    bool operator<(const TileKey& o) const noexcept {
      if (gx != o.gx) return gx < o.gx;
      if (gy != o.gy) return gy < o.gy;
      return idx < o.idx;
    }
  };
  constexpr double kMaxExactInt = 4503599627370496.0; // 2^52 (exact IEEE-754 integer boundary)
  std::vector<TileKey> keys;
  keys.reserve(static_cast<size_t>(N));
  for (int i = 0; i < N; ++i) {
    if (!std::isfinite(x[i]) || !std::isfinite(y[i])) continue;
    double gxf = 0.0, gyf = 0.0;
    if (tile_mode == 2) {
      // random_grid
      gxf = std::floor((x[i] - ox) / dx);
      gyf = std::floor((y[i] - oy) / dy);
    } else {
      // random_hex: regular pointy-top hexagonal tiling with center-to-center spacing s = dx
      // (hex area = (sqrt(3)/2) * dx^2, matching biodiv_multiphylo.cpp & canape.R!)
      const double px = (x[i] - ox) / dx;
      const double py = (y[i] - oy) / dx;
      const double qf = px - py * INV_SQRT3;
      const double rf = py * TWO_OVER_SQRT3;
      const double sf = -qf - rf;
      double rq = std::round(qf), rr = std::round(rf), rs = std::round(sf);
      const double dq = std::fabs(rq - qf), dr = std::fabs(rr - rf), ds = std::fabs(rs - sf);
      if (dq > dr && dq > ds) rq = -rr - rs;
      else if (dr > ds) rr = -rq - rs;
      gxf = rq;
      gyf = rr;
    }
    if (!std::isfinite(gxf) || !std::isfinite(gyf) ||
        std::fabs(gxf) > kMaxExactInt || std::fabs(gyf) > kMaxExactInt) {
      continue;
    }
    keys.push_back({static_cast<int64_t>(gxf), static_cast<int64_t>(gyf), i});
  }
  std::sort(keys.begin(), keys.end());
  for (size_t i = 0; i < keys.size(); ) {
    size_t j = i + 1;
    while (j < keys.size() && keys[j].gx == keys[i].gx && keys[j].gy == keys[i].gy) ++j;
    if (j - i >= 2) {
      std::vector<int> g;
      g.reserve(j - i);
      for (size_t k = i; k < j; ++k) g.push_back(keys[k].idx);
      groups.push_back(std::move(g));
    }
    i = j;
  }
}

}  // namespace fbr

// =============================================================================
// 1. Unified Binary Matrix Randomizer: Gotelli (2000, Table 2) SIM1-SIM9
//    (Sites x Species orientation; exact SIM6 vs SIM7; spatial constraints; 1T==NT)
// =============================================================================
// [[Rcpp::export(rng = false)]]
List biodiv_randomize_binary_cpp(SEXP X_bin,
                                 int method_code,
                                 int n_rep,
                                 SEXP adm_mask,
                                 bool has_mask,
                                 int group_mode,
                                 const IntegerVector& static_groups,
                                 const NumericVector& site_x,
                                 const NumericVector& site_y,
                                 double tile_dx, double tile_dy,
                                 const List& spatial_nbrs,
                                 int burnin_trades,
                                 int thin_trades,
                                 int n_chains,
                                 int seed,
                                 int n_threads,
                                 bool packed_output = false,
                                 Nullable<CharacterVector> disk_files = R_NilValue) {
  const Rcpp::RObject observed_storage = fnull_bitmat::observed_input(X_bin);
  const fnull_bitmat::BinaryView observed = fnull_bitmat::make_view(observed_storage);
  const int N = observed.sites;
  const int S = observed.species;
  if (N < 1 || S < 1) stop("Matrix must have at least 1 site and 1 species.");
  if (method_code < 1 || method_code > 9) stop("Invalid `method_code` (%d); expected 1..9.", method_code);
  if (n_rep < 1 || burnin_trades < 1 || thin_trades < 1 || n_chains < 1) {
    stop("`n_rep`, `burnin_trades`, `thin_trades`, and `n_chains` must all be >= 1.");
  }
  if (n_threads < 1) stop("`n_threads` must be >= 1.");
  const int64_t n64 = static_cast<int64_t>(N);
  const int64_t s64 = static_cast<int64_t>(S);
  const int64_t max_r_len = static_cast<int64_t>(std::min<uint64_t>(
    static_cast<uint64_t>(R_XLEN_T_MAX),
    static_cast<uint64_t>(std::numeric_limits<int64_t>::max())
  ));
  if (n64 > max_r_len / s64) {
    stop("Matrix dimensions `N * S` exceed addressable memory limits.");
  }
  const int64_t NS_chk = n64 * s64;
  if (static_cast<int64_t>(n_rep) > std::numeric_limits<int64_t>::max() / NS_chk) {
    stop("Requested `n_rep * N * S` buffer size exceeds 64-bit budget.");
  }
  if (group_mode < 0 || group_mode > 4) stop("Invalid `group_mode` (%d); expected 0..4.", group_mode);
  fnull_bitmat::BinaryView explicit_mask;
  Rcpp::RObject mask_storage;
  if (has_mask) {
    mask_storage = fnull_bitmat::observed_input(adm_mask);
    explicit_mask = fnull_bitmat::make_view(mask_storage);
    if (explicit_mask.sites != N || explicit_mask.species != S) {
      stop("`adm_mask` dimensions must match `X_bin`.");
    }
  }
  const bool want_explicit_mask = has_mask;
  has_mask = has_mask || observed.eligible != nullptr;
  if (group_mode == 1 && static_groups.size() != N) {
    stop("`static_groups` length (%lld) must match N (%d).", static_cast<long long>(static_groups.size()), N);
  }
  if (group_mode == 2 || group_mode == 3) {
    if (site_x.size() != N || site_y.size() != N) {
      stop("`site_x` and `site_y` lengths must match N (%d) for tiled site_groups.", N);
    }
    if (!std::isfinite(tile_dx) || tile_dx <= 0.0 || !std::isfinite(tile_dy) || tile_dy <= 0.0) {
      stop("`tile_dx` and `tile_dy` must be finite and strictly positive.");
    }
  }
  const bool from_grid = group_mode == 4 && spatial_nbrs.inherits("fnull_neighbour_grid");
  if (group_mode == 4 && !from_grid) {
    if (spatial_nbrs.size() != N) {
      stop("`spatial_nbrs` length (%lld) must match N (%d).", static_cast<long long>(spatial_nbrs.size()), N);
    }
    for (int i = 0; i < N; ++i) {
      IntegerVector nb = spatial_nbrs[i];
      for (R_xlen_t k = 0; k < nb.size(); ++k) {
        if (nb[k] == NA_INTEGER || nb[k] < 0 || nb[k] >= N) {
          stop("`spatial_nbrs[[%d]]` contains out-of-range site index.", i + 1);
        }
      }
    }
  }

  // Compute observed site richness q_i, species incidence r_j, total fill F
  std::vector<int> q_row(static_cast<size_t>(N), 0);
  std::vector<int> r_col(static_cast<size_t>(S), 0);
  int64_t F_tot = 0;
  const size_t W = (static_cast<size_t>(S) + 63ULL) / 64ULL;
  std::vector<uint64_t> bits0(static_cast<size_t>(N) * W, 0ULL);
  std::vector<uint64_t> mask_bits(has_mask ? (static_cast<size_t>(N) * W) : 0ULL, 0ULL);

  for (int i = 0; i < N; ++i) {
    for (int j = 0; j < S; ++j) {
      const bool allowed = observed.can_use(i, j) &&
        (!want_explicit_mask || explicit_mask.has(i, j));
      const size_t word = static_cast<size_t>(i) * W + static_cast<size_t>(j >> 6);
      const uint64_t bit = 1ULL << (j & 63);
      if (has_mask && allowed) mask_bits[word] |= bit;
      if (observed.has(i, j)) {
        if (!allowed) {
          stop("Observed presence at (%d, %d) lies outside `admissible_mask`.", i + 1, j + 1);
        }
        ++q_row[static_cast<size_t>(i)];
        ++r_col[static_cast<size_t>(j)];
        ++F_tot;
        bits0[word] |= bit;
      }
    }
  }

  auto is_adm = [&](int i, int j) -> bool {
    if (!has_mask) return true;
    return ((mask_bits[static_cast<size_t>(i) * W + static_cast<size_t>(j >> 6)] >> (j & 63)) & 1ULL) != 0ULL;
  };

  // Pre-validate support feasibility BEFORE OpenMP region!
  if (method_code == 1) {
    int64_t cap = 0;
    for (int i = 0; i < N; ++i) for (int j = 0; j < S; ++j) if (is_adm(i, j)) ++cap;
    if (cap < F_tot) stop("sim1: admissible cell capacity (%lld) < total fill (%lld).", static_cast<long long>(cap), static_cast<long long>(F_tot));
  } else if (method_code == 2 || method_code == 4) {
    for (int j = 0; j < S; ++j) {
      int cap = 0;
      for (int i = 0; i < N; ++i) {
        if (is_adm(i, j) && (method_code == 2 || q_row[static_cast<size_t>(i)] > 0)) ++cap;
      }
      if (cap < r_col[static_cast<size_t>(j)]) {
        stop("sim%d: species %d requires incidence %d but only %d positive-weight admissible site(s) exist.",
             method_code, j + 1, r_col[static_cast<size_t>(j)], cap);
      }
    }
  } else if (method_code == 3 || method_code == 5) {
    for (int i = 0; i < N; ++i) {
      int cap = 0;
      for (int j = 0; j < S; ++j) {
        if (is_adm(i, j) && (method_code == 3 || r_col[static_cast<size_t>(j)] > 0)) ++cap;
      }
      if (cap < q_row[static_cast<size_t>(i)]) {
        stop("sim%d: site %d requires richness %d but only %d positive-weight admissible species exist.",
             method_code, i + 1, q_row[static_cast<size_t>(i)], cap);
      }
    }
  } else if (method_code == 6 || method_code == 7 || method_code == 8) {
    int64_t cap = 0;
    for (int i = 0; i < N; ++i) {
      for (int j = 0; j < S; ++j) {
        if (!is_adm(i, j)) continue;
        double w = (method_code == 6) ? static_cast<double>(q_row[static_cast<size_t>(i)])
                 : (method_code == 7) ? static_cast<double>(r_col[static_cast<size_t>(j)])
                 : (static_cast<double>(q_row[static_cast<size_t>(i)]) * static_cast<double>(r_col[static_cast<size_t>(j)]));
        if (w > 0.0) ++cap;
      }
    }
    if (cap < F_tot) {
      stop("sim%d: positive-weight admissible cell capacity (%lld) < total fill (%lld).",
           method_code, static_cast<long long>(cap), static_cast<long long>(F_tot));
    }
  }

  // Static groups & spatial neighbors pre-parsed
  std::vector<std::vector<int>> stat_grp_vec;
  std::vector<uint64_t> stat_grp_cdf;
  uint64_t stat_grp_tot = 0ULL;
  if (group_mode == 1 && static_groups.size() == N) {
    int max_g = 0;
    for (int i = 0; i < N; ++i) {
      if (static_groups[i] == NA_INTEGER || static_groups[i] < 1) {
        stop("`static_groups` must contain positive finite integer group IDs.");
      }
      if (static_groups[i] > max_g) max_g = static_groups[i];
    }
    stat_grp_vec.resize(static_cast<size_t>(max_g));
    for (int i = 0; i < N; ++i) {
      int g = static_groups[i] - 1;
      if (g >= 0 && g < max_g) stat_grp_vec[static_cast<size_t>(g)].push_back(i);
    }
    stat_grp_vec.erase(std::remove_if(stat_grp_vec.begin(), stat_grp_vec.end(),
                                      [](const auto& v) { return v.size() < 2; }),
                       stat_grp_vec.end());
    stat_grp_tot = fbr::build_group_pair_cdf(stat_grp_vec, stat_grp_cdf);
  }
  std::vector<std::vector<int>> sp_nbr_vec;
  if (from_grid) {
    const IntegerVector rows = spatial_nbrs["row"], cols = spatial_nbrs["col"];
    const int radius = as<int>(spatial_nbrs["radius"]);
    if (rows.size() != N || cols.size() != N || radius < 1)
      stop("Invalid spatial neighbour grid.");
    fnull_grid::neighbours(rows.begin(), cols.begin(), N, radius, sp_nbr_vec);
  } else if (group_mode == 4 && spatial_nbrs.size() == N) {
    sp_nbr_vec.resize(static_cast<size_t>(N));
    for (int i = 0; i < N; ++i) {
      IntegerVector nv = spatial_nbrs[i];
      sp_nbr_vec[static_cast<size_t>(i)].assign(nv.begin(), nv.end());
    }
  }

  const int64_t NS = static_cast<int64_t>(N) * static_cast<int64_t>(S);
  const size_t bytes = fnull_bitmat::packed_bytes(N, W);
  const bool write_disk = disk_files.isNotNull();
  std::vector<std::filesystem::path> paths;
  if (write_disk) {
    const CharacterVector file_names(disk_files);
    if (!packed_output || file_names.size() != n_rep) {
      stop("Disk output requires one packed path per replicate.");
    }
    paths.reserve(static_cast<size_t>(n_rep));
    for (int rep = 0; rep < n_rep; ++rep) {
      const String file = file_names[rep];
      if (file == NA_STRING) stop("Disk output paths must not be missing.");
      paths.emplace_back(std::filesystem::u8path(Rf_translateCharUTF8(file.get_sexp())));
    }
  }

  List mats(write_disk ? 0 : n_rep);
  std::vector<unsigned char*> raw_destinations;
  std::vector<int*> dense_destinations;
  if (!write_disk && packed_output) {
    raw_destinations.resize(static_cast<size_t>(n_rep));
    for (int rep = 0; rep < n_rep; ++rep) {
      RawVector value(static_cast<R_xlen_t>(bytes));
      raw_destinations[rep] = RAW(value);
      mats[rep] = value;
    }
  } else if (!write_disk) {
    dense_destinations.resize(static_cast<size_t>(n_rep));
    for (int rep = 0; rep < n_rep; ++rep) {
      IntegerMatrix value(N, S);
      dense_destinations[rep] = INTEGER(value);
      mats[rep] = value;
    }
  }

  std::vector<uint64_t> changed(bits0.size(), 0ULL);
  const auto emit_draw = [&](int rep, const std::vector<uint64_t>& words) {
    if (write_disk) {
      std::ofstream file(paths[rep], std::ios::binary | std::ios::trunc);
      file.exceptions(std::ios::badbit | std::ios::failbit);
      if (fnull_bitmat::host_little_endian()) {
        file.write(reinterpret_cast<const char*>(words.data()), static_cast<std::streamsize>(bytes));
      } else {
        for (const uint64_t word : words) {
          unsigned char buffer[8];
          fnull_bitmat::store_word(buffer, 0, word);
          file.write(reinterpret_cast<const char*>(buffer), 8);
        }
      }
      file.close();
    } else if (packed_output) {
      unsigned char* destination = raw_destinations[rep];
      for (size_t i = 0; i < words.size(); ++i) {
        fnull_bitmat::store_word(destination, i, words[i]);
      }
    } else {
      int* destination = dense_destinations[rep];
      for (int j = 0; j < S; ++j) {
        for (int i = 0; i < N; ++i) {
          destination[static_cast<size_t>(j) * N + i] =
            (words[static_cast<size_t>(i) * W + (j >> 6)] >> (j & 63)) & 1ULL;
        }
      }
    }

    // Only one packed change mask is retained, including in disk mode.
#ifdef _OPENMP
#pragma omp critical(fbr_bitmat_frozen_mask)
#endif
    {
      for (size_t i = 0; i < words.size(); ++i) changed[i] |= words[i] ^ bits0[i];
    }
  };
  std::vector<int64_t> att_trades_rep(static_cast<size_t>(n_rep), 0);
  std::vector<int64_t> eff_trades_rep(static_cast<size_t>(n_rep), 0);

#ifdef _OPENMP
  const int nt = n_rep == 1 ? 1 : std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

  if (method_code == 9) {
    // sim9 / curveball: independent chains (or per-replicate tiled chains) for 1T == NT!
    const int n_ch = (group_mode == 2 || group_mode == 3) ? n_rep : std::max(1, std::min(n_chains, n_rep));
    // extract raw double pointers on master thread BEFORE OpenMP (zero REAL() inside OMP!)
    const double* sx_ptr = (site_x.size() == N) ? REAL(site_x) : nullptr;
    const double* sy_ptr = (site_y.size() == N) ? REAL(site_y) : nullptr;
    if ((group_mode == 2 || group_mode == 3) && (!sx_ptr || !sy_ptr)) {
      stop("Random tiling modes require finite `site_x` and `site_y` vectors of length N.");
    }
    // Partition replicates across chains deterministically
    std::vector<std::vector<int>> chain_reps(static_cast<size_t>(n_ch));
    for (int r = 0; r < n_rep; ++r) chain_reps[static_cast<size_t>(r % n_ch)].push_back(r);
    const bool use_simd = fbr::cpu_supports_avx2_popcnt();

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && n_ch > 1)
#endif
    for (int ch = 0; ch < n_ch; ++ch) {
      if (failed.load(std::memory_order_relaxed)) continue;
      try {
        fbr::Xoshiro256 rng(fbr::mix_seed(static_cast<uint64_t>(seed), 0xC0B9ULL,
                                          static_cast<uint64_t>(ch + 1), static_cast<uint64_t>(group_mode)));
        std::vector<uint64_t> state = bits0;
        std::vector<int> pool;
        pool.reserve(static_cast<size_t>(S));
        std::vector<uint64_t> old1_buf(W, 0ULL);

        std::vector<std::vector<int>> dyn_groups;
        std::vector<uint64_t> dyn_cdf;
        const std::vector<std::vector<int>>* grp_ptr = &stat_grp_vec;
        const std::vector<uint64_t>* cdf_ptr = &stat_grp_cdf;
        uint64_t grp_tot = stat_grp_tot;
        if (group_mode == 2 || group_mode == 3) {
          fbr::assign_random_tiles(sx_ptr, sy_ptr, N, group_mode, tile_dx, tile_dy, rng, dyn_groups);
          grp_tot = fbr::build_group_pair_cdf(dyn_groups, dyn_cdf);
          grp_ptr = &dyn_groups;
          cdf_ptr = &dyn_cdf;
        }

        int64_t att0 = 0, eff0 = 0;
        fbr::run_curveball_trades(state, mask_bits, has_mask, N, W, group_mode,
                                  sp_nbr_vec, grp_ptr, cdf_ptr, grp_tot,
                                  burnin_trades, rng, pool, old1_buf, att0, eff0, use_simd);

        for (size_t k = 0; k < chain_reps[static_cast<size_t>(ch)].size(); ++k) {
          const int rep = chain_reps[static_cast<size_t>(ch)][k];
          int64_t att_k = (k == 0) ? att0 : 0;
          int64_t eff_k = (k == 0) ? eff0 : 0;
          if (k > 0) {
            fbr::run_curveball_trades(state, mask_bits, has_mask, N, W, group_mode,
                                      sp_nbr_vec, grp_ptr, cdf_ptr, grp_tot,
                                      thin_trades, rng, pool, old1_buf, att_k, eff_k, use_simd);
          }
          att_trades_rep[static_cast<size_t>(rep)] = att_k;
          eff_trades_rep[static_cast<size_t>(rep)] = eff_k;

          emit_draw(rep, state);
        }
      } catch (...) {
        failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fbr_bin_sim9_exc)
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
    }
    if (eptr) std::rethrow_exception(eptr);
  } else {
    // Direct independent draws SIM1..SIM8 -> strict 1T == NT per-replicate bit-identity!
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
    for (int rep = 0; rep < n_rep; ++rep) {
      if (failed.load(std::memory_order_relaxed)) continue;
      try {
        fbr::Xoshiro256 rng(fbr::mix_seed(static_cast<uint64_t>(seed), 0x51A0ULL,
                                          static_cast<uint64_t>(rep + 1), static_cast<uint64_t>(method_code)));
        std::vector<uint64_t> words(bits0.size(), 0ULL);
        const auto mark = [&](int i, int j) {
          words[static_cast<size_t>(i) * W + (j >> 6)] |= 1ULL << (j & 63);
        };
        std::vector<int64_t> ids, chosen;
        std::vector<double> wts;

        if (method_code == 1) {
          ids.reserve(static_cast<size_t>(NS));
          for (int j = 0; j < S; ++j)
            for (int i = 0; i < N; ++i)
              if (is_adm(i, j)) ids.push_back(static_cast<int64_t>(j) * N + i);
          fbr::sample_uniform_wor(ids, F_tot, rng, chosen);
          for (int64_t c : chosen) mark(static_cast<int>(c % N), static_cast<int>(c / N));

        } else if (method_code == 2 || method_code == 4) {
          for (int j = 0; j < S; ++j) {
            const int rj = r_col[static_cast<size_t>(j)];
            if (rj <= 0) continue;
            ids.clear(); wts.clear();
            for (int i = 0; i < N; ++i) {
              if (!is_adm(i, j)) continue;
              if (method_code == 2) {
                ids.push_back(i);
              } else if (q_row[static_cast<size_t>(i)] > 0) {
                ids.push_back(i);
                wts.push_back(static_cast<double>(q_row[static_cast<size_t>(i)]));
              }
            }
            if (method_code == 2) fbr::sample_uniform_wor(ids, rj, rng, chosen);
            else fbr::sample_pps_wor(ids, wts, rj, rng, chosen);
            for (int64_t i : chosen) mark(static_cast<int>(i), j);
          }

        } else if (method_code == 3 || method_code == 5) {
          for (int i = 0; i < N; ++i) {
            const int qi = q_row[static_cast<size_t>(i)];
            if (qi <= 0) continue;
            ids.clear(); wts.clear();
            for (int j = 0; j < S; ++j) {
              if (!is_adm(i, j)) continue;
              if (method_code == 3) {
                ids.push_back(j);
              } else if (r_col[static_cast<size_t>(j)] > 0) {
                ids.push_back(j);
                wts.push_back(static_cast<double>(r_col[static_cast<size_t>(j)]));
              }
            }
            if (method_code == 3) fbr::sample_uniform_wor(ids, qi, rng, chosen);
            else fbr::sample_pps_wor(ids, wts, qi, rng, chosen);
            for (int64_t j : chosen) mark(i, static_cast<int>(j));
          }

        } else {
          // SIM6 (proportional site richness q_i, equiprobable species)
          // SIM7 (equiprobable sites, proportional species incidence r_j)
          // SIM8 (proportional q_i * r_j)
          ids.reserve(static_cast<size_t>(NS));
          wts.reserve(static_cast<size_t>(NS));
          for (int j = 0; j < S; ++j) {
            const double rj = static_cast<double>(r_col[static_cast<size_t>(j)]);
            for (int i = 0; i < N; ++i) {
              if (!is_adm(i, j)) continue;
              const double qi = static_cast<double>(q_row[static_cast<size_t>(i)]);
              const double w = (method_code == 6) ? qi : (method_code == 7) ? rj : (qi * rj);
              if (w > 0.0) {
                ids.push_back(static_cast<int64_t>(j) * N + i);
                wts.push_back(w);
              }
            }
          }
          fbr::sample_pps_wor(ids, wts, F_tot, rng, chosen);
          for (int64_t c : chosen) mark(static_cast<int>(c % N), static_cast<int>(c / N));
        }

        emit_draw(rep, words);
      } catch (...) {
        failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fbr_bin_sim18_exc)
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
    }
    if (eptr) std::rethrow_exception(eptr);
  }

  int64_t n_changed = 0;
  for (const uint64_t word : changed) n_changed += fbr::popcnt64_scalar(word);
  const double frozen_frac = static_cast<double>(NS - n_changed) / static_cast<double>(NS);
  const int64_t tot_att = std::accumulate(att_trades_rep.begin(), att_trades_rep.end(), int64_t{0});
  const int64_t tot_eff = std::accumulate(eff_trades_rep.begin(), eff_trades_rep.end(), int64_t{0});

  if (packed_output && has_mask) {
    RawVector eligibility(static_cast<R_xlen_t>(bytes));
    unsigned char* destination = RAW(eligibility);
    for (size_t i = 0; i < mask_bits.size(); ++i) {
      fnull_bitmat::store_word(destination, i, mask_bits[i]);
    }
    return List::create(
      Named("matrices")             = mats,
      Named("attempted_trades")     = static_cast<double>(tot_att),
      Named("effective_trades")     = static_cast<double>(tot_eff),
      Named("frozen_cell_fraction") = frozen_frac,
      Named("eligible_bits_raw")    = eligibility
    );
  }
  return List::create(
    Named("matrices")             = mats,
    Named("attempted_trades")     = static_cast<double>(tot_att),
    Named("effective_trades")     = static_cast<double>(tot_eff),
    Named("frozen_cell_fraction") = frozen_frac
  );
}

// =============================================================================
// 2. Categorical / Quantized Continuous Randomizer: quantize, curvecat, swapcat,
//    strata_shuffle (honest mixing/immobility diagnostics, 1T==NT)
//    mode_code: 0=curvecat, 1=swapcat, 2=quantize_cell, 3=quantize_stratum, 4=strata_shuffle
// =============================================================================
// [[Rcpp::export(rng = false)]]
List biodiv_randomize_cat_cpp(const IntegerMatrix& S_cat,
                              const NumericMatrix& V_cont,
                              bool has_cont,
                              int n_cats,
                              int mode_code,
                              int n_rep,
                              int burnin_trades,
                              int thin_trades,
                              int n_chains,
                              int seed,
                              int n_threads) {
  const int N = S_cat.nrow();
  const int S = S_cat.ncol();
  if (N < 1 || S < 1) stop("Categorical/continuous matrix must have at least 1 site and 1 species.");
  if (n_cats < 1) stop("`n_cats` must be >= 1.");
  if (mode_code < 0 || mode_code > 4) stop("Invalid `mode_code` (%d); expected 0..4.", mode_code);
  if (n_rep < 1 || burnin_trades < 1 || thin_trades < 1 || n_chains < 1) {
    stop("`n_rep`, `burnin_trades`, `thin_trades`, and `n_chains` must all be >= 1.");
  }
  if (n_threads < 1) stop("`n_threads` must be >= 1.");
  if (has_cont && (V_cont.nrow() != N || V_cont.ncol() != S)) {
    stop("`V_cont` dimensions (%d x %d) must match `S_cat` (%d x %d).", V_cont.nrow(), V_cont.ncol(), N, S);
  }
  const int64_t n64 = static_cast<int64_t>(N);
  const int64_t s64 = static_cast<int64_t>(S);
  const int64_t max_r_len = static_cast<int64_t>(std::min<uint64_t>(
    static_cast<uint64_t>(R_XLEN_T_MAX),
    static_cast<uint64_t>(std::numeric_limits<int64_t>::max())
  ));
  if (n64 > max_r_len / s64) {
    stop("Matrix dimensions `N * S` exceed addressable memory limits.");
  }
  const int64_t NS = n64 * s64;
  if (static_cast<int64_t>(n_rep) > std::numeric_limits<int64_t>::max() / NS) {
    stop("Requested `n_rep * N * S` buffer size exceeds 64-bit budget.");
  }

  // Row-major baseline copies (-1 marks structural NA cell -> NEVER traded!)
  std::vector<int> cat0(static_cast<size_t>(NS), -1);
  std::vector<double> val0(has_cont ? static_cast<size_t>(NS) : 0ULL, NA_REAL);
  std::vector<std::vector<double>> stratum_vals(static_cast<size_t>(std::max(1, n_cats)));

  for (int i = 0; i < N; ++i) {
    for (int j = 0; j < S; ++j) {
      int c = S_cat(i, j);
      const size_t pos = static_cast<size_t>(i) * static_cast<size_t>(S) + static_cast<size_t>(j);
      if (c == NA_INTEGER || c < 0 || c >= n_cats) {
        cat0[pos] = -1;
      } else {
        cat0[pos] = c;
        if (has_cont) {
          val0[pos] = V_cont(i, j);
          stratum_vals[static_cast<size_t>(c)].push_back(V_cont(i, j));
        }
      }
    }
  }

  std::vector<std::vector<int>> rep_cats(static_cast<size_t>(n_rep));
  std::vector<std::vector<double>> rep_vals(has_cont ? static_cast<size_t>(n_rep) : 0ULL);
  std::vector<int64_t> att_rep(static_cast<size_t>(n_rep), 0);
  std::vector<int64_t> eff_rep(static_cast<size_t>(n_rep), 0);

#ifdef _OPENMP
  const int nt = n_rep == 1 ? 1 : std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

  if (mode_code == 4) {
    // ESM-verse strata_shuffle: permute continuous values strictly within each stratum
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
    for (int rep = 0; rep < n_rep; ++rep) {
      if (failed.load(std::memory_order_relaxed)) continue;
      try {
        fbr::Xoshiro256 rng(fbr::mix_seed(static_cast<uint64_t>(seed), 0x57A7ULL, static_cast<uint64_t>(rep + 1)));
        std::vector<std::vector<double>> pools = stratum_vals;
        std::vector<size_t> ptr(static_cast<size_t>(n_cats), 0);
        for (int c = 0; c < n_cats; ++c) {
          auto& pv = pools[static_cast<size_t>(c)];
          for (size_t i = pv.size(); i > 1; --i) {
            size_t j = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(i)));
            std::swap(pv[i - 1], pv[j]);
          }
        }
        std::vector<double> vout(static_cast<size_t>(NS), NA_REAL);
        for (int64_t k = 0; k < NS; ++k) {
          int c = cat0[static_cast<size_t>(k)];
          if (c >= 0) vout[static_cast<size_t>(k)] = pools[static_cast<size_t>(c)][ptr[static_cast<size_t>(c)]++];
        }
        rep_cats[static_cast<size_t>(rep)] = cat0;
        rep_vals[static_cast<size_t>(rep)] = std::move(vout);
      } catch (...) {
        failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fbr_cat_ss_exc)
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
    }
    if (eptr) std::rethrow_exception(eptr);
  } else {
    const int n_ch = std::max(1, std::min(n_chains, n_rep));
    std::vector<std::vector<int>> chain_reps(static_cast<size_t>(n_ch));
    for (int r = 0; r < n_rep; ++r) chain_reps[static_cast<size_t>(r % n_ch)].push_back(r);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1 && n_ch > 1)
#endif
    for (int ch = 0; ch < n_ch; ++ch) {
      if (failed.load(std::memory_order_relaxed)) continue;
      try {
        fbr::Xoshiro256 rng(fbr::mix_seed(static_cast<uint64_t>(seed), 0xCA75ULL,
                                          static_cast<uint64_t>(ch + 1), static_cast<uint64_t>(mode_code)));
        std::vector<int> cur_c = cat0;
        std::vector<double> cur_v = val0;
        std::vector<int> idx_buf;
        idx_buf.reserve(static_cast<size_t>(std::max(N, S)));
        std::vector<std::pair<int, int>> pairs_seen;
        // Reusable buffers for cycle moves (plen <= n_cats)
        std::vector<int> diff_buf;
        diff_buf.reserve(static_cast<size_t>(std::max(N, S)));
        std::vector<std::vector<int>> cyc_adj(static_cast<size_t>(n_cats));
        std::vector<int> pos_in_path(static_cast<size_t>(n_cats), -1);
        std::vector<int> path_buf(static_cast<size_t>(n_cats), 0);

        auto do_row_curvecat = [&](int64_t& eff_c) {
          int r1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
          int r2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N - 1)));
          if (r2 >= r1) ++r2;
          int* c1 = cur_c.data() + static_cast<size_t>(r1) * static_cast<size_t>(S);
          int* c2 = cur_c.data() + static_cast<size_t>(r2) * static_cast<size_t>(S);
          double* v1 = has_cont ? (cur_v.data() + static_cast<size_t>(r1) * static_cast<size_t>(S)) : nullptr;
          double* v2 = has_cont ? (cur_v.data() + static_cast<size_t>(r2) * static_cast<size_t>(S)) : nullptr;

          bool any_chg = false;
          pairs_seen.clear();
          for (int j = 0; j < S; ++j) {
            if (c1[j] < 0 || c2[j] < 0 || c1[j] == c2[j]) continue;
            int lo = std::min(c1[j], c2[j]), hi = std::max(c1[j], c2[j]);
            bool exists = false;
            for (const auto& pr : pairs_seen) if (pr.first == lo && pr.second == hi) { exists = true; break; }
            if (!exists) pairs_seen.emplace_back(lo, hi);
          }
          for (const auto& pr : pairs_seen) {
            idx_buf.clear();
            int k1 = 0;
            for (int j = 0; j < S; ++j) {
              if ((c1[j] == pr.first && c2[j] == pr.second) || (c1[j] == pr.second && c2[j] == pr.first)) {
                idx_buf.push_back(j);
                if (c1[j] == pr.first) ++k1;
              }
            }
            const int tot = static_cast<int>(idx_buf.size());
            if (k1 == 0 || k1 == tot) continue;
            for (int i = 0; i < k1; ++i) {
              int sw = i + static_cast<int>(rng.next_below(static_cast<uint64_t>(tot - i)));
              std::swap(idx_buf[static_cast<size_t>(i)], idx_buf[static_cast<size_t>(sw)]);
              int j = idx_buf[static_cast<size_t>(i)];
              if (c1[j] != pr.first) {
                c1[j] = pr.first; c2[j] = pr.second;
                if (has_cont) std::swap(v1[j], v2[j]);
                any_chg = true;
              }
            }
            for (int i = k1; i < tot; ++i) {
              int j = idx_buf[static_cast<size_t>(i)];
              if (c1[j] != pr.second) {
                c1[j] = pr.second; c2[j] = pr.first;
                if (has_cont) std::swap(v1[j], v2[j]);
                any_chg = true;
              }
            }
          }
          if (any_chg) ++eff_c;
        };

        auto do_col_curvecat = [&](int64_t& eff_c) {
          int j1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S)));
          int j2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S - 1)));
          if (j2 >= j1) ++j2;

          bool any_chg = false;
          pairs_seen.clear();
          for (int i = 0; i < N; ++i) {
            const size_t r_off = static_cast<size_t>(i) * static_cast<size_t>(S);
            const int a = cur_c[r_off + static_cast<size_t>(j1)];
            const int b = cur_c[r_off + static_cast<size_t>(j2)];
            if (a < 0 || b < 0 || a == b) continue;
            int lo = std::min(a, b), hi = std::max(a, b);
            bool exists = false;
            for (const auto& pr : pairs_seen) if (pr.first == lo && pr.second == hi) { exists = true; break; }
            if (!exists) pairs_seen.emplace_back(lo, hi);
          }
          for (const auto& pr : pairs_seen) {
            idx_buf.clear();
            int k1 = 0;
            for (int i = 0; i < N; ++i) {
              const size_t r_off = static_cast<size_t>(i) * static_cast<size_t>(S);
              const int a = cur_c[r_off + static_cast<size_t>(j1)];
              const int b = cur_c[r_off + static_cast<size_t>(j2)];
              if ((a == pr.first && b == pr.second) || (a == pr.second && b == pr.first)) {
                idx_buf.push_back(i);
                if (a == pr.first) ++k1;
              }
            }
            const int tot = static_cast<int>(idx_buf.size());
            if (k1 == 0 || k1 == tot) continue;
            for (int p = 0; p < k1; ++p) {
              int sw = p + static_cast<int>(rng.next_below(static_cast<uint64_t>(tot - p)));
              std::swap(idx_buf[static_cast<size_t>(p)], idx_buf[static_cast<size_t>(sw)]);
              int i = idx_buf[static_cast<size_t>(p)];
              const size_t r_off = static_cast<size_t>(i) * static_cast<size_t>(S);
              if (cur_c[r_off + static_cast<size_t>(j1)] != pr.first) {
                cur_c[r_off + static_cast<size_t>(j1)] = pr.first;
                cur_c[r_off + static_cast<size_t>(j2)] = pr.second;
                if (has_cont) std::swap(cur_v[r_off + static_cast<size_t>(j1)], cur_v[r_off + static_cast<size_t>(j2)]);
                any_chg = true;
              }
            }
            for (int p = k1; p < tot; ++p) {
              int i = idx_buf[static_cast<size_t>(p)];
              const size_t r_off = static_cast<size_t>(i) * static_cast<size_t>(S);
              if (cur_c[r_off + static_cast<size_t>(j1)] != pr.second) {
                cur_c[r_off + static_cast<size_t>(j1)] = pr.second;
                cur_c[r_off + static_cast<size_t>(j2)] = pr.first;
                if (has_cont) std::swap(cur_v[r_off + static_cast<size_t>(j1)], cur_v[r_off + static_cast<size_t>(j2)]);
                any_chg = true;
              }
            }
          }
          if (any_chg) ++eff_c;
        };

        auto do_trades = [&](int n_tr, int64_t& att_c, int64_t& eff_c) {
          if (N < 2 || S < 2) return;
          for (int t = 0; t < n_tr; ++t) {
            ++att_c;
            if (mode_code == 1) {
              // swapcat: pick 2 rows & 2 cols; swap iff ((a, b), (b, a)) with a != b, both non-NA!
              int r1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
              int r2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N - 1)));
              if (r2 >= r1) ++r2;
              int j1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S)));
              int j2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S - 1)));
              if (j2 >= j1) ++j2;
              int* c1 = cur_c.data() + static_cast<size_t>(r1) * static_cast<size_t>(S);
              int* c2 = cur_c.data() + static_cast<size_t>(r2) * static_cast<size_t>(S);
              const int a1 = c1[j1], a2 = c1[j2], b1 = c2[j1], b2 = c2[j2];
              if (a1 >= 0 && a2 >= 0 && b1 >= 0 && b2 >= 0 && a1 != a2 && a1 == b2 && a2 == b1) {
                if ((t & 1) == 0) {
                  std::swap(c1[j1], c2[j1]); std::swap(c1[j2], c2[j2]);
                  if (has_cont) {
                    double* v1 = cur_v.data() + static_cast<size_t>(r1) * static_cast<size_t>(S);
                    double* v2 = cur_v.data() + static_cast<size_t>(r2) * static_cast<size_t>(S);
                    std::swap(v1[j1], v2[j1]); std::swap(v1[j2], v2[j2]);
                  }
                } else {
                  std::swap(c1[j1], c1[j2]); std::swap(c2[j1], c2[j2]);
                  if (has_cont) {
                    double* v1 = cur_v.data() + static_cast<size_t>(r1) * static_cast<size_t>(S);
                    double* v2 = cur_v.data() + static_cast<size_t>(r2) * static_cast<size_t>(S);
                    std::swap(v1[j1], v1[j2]); std::swap(v2[j1], v2[j2]);
                  }
                }
                ++eff_c;
              }
            } else if (n_cats > 2) {
              // cycle across 2-row curvecat, 2-col curvecat, directed cycle (plen <= n_cats),
              // and 3-row / 2-column multiset swap so 3x3 Latin squares & length-K cycles mix cleanly!
              const int phase = t & 3;
              if (phase == 0) {
                do_row_curvecat(eff_c);
              } else if (phase == 1) {
                do_col_curvecat(eff_c);
              } else if (phase == 2) {
                bool chg = false;
                if (((t >> 2) & 1) == 0) {
                  int r1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N)));
                  int r2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(N - 1)));
                  if (r2 >= r1) ++r2;
                  int* c1 = cur_c.data() + static_cast<size_t>(r1) * static_cast<size_t>(S);
                  int* c2 = cur_c.data() + static_cast<size_t>(r2) * static_cast<size_t>(S);
                  double* v1 = has_cont ? (cur_v.data() + static_cast<size_t>(r1) * static_cast<size_t>(S)) : nullptr;
                  double* v2 = has_cont ? (cur_v.data() + static_cast<size_t>(r2) * static_cast<size_t>(S)) : nullptr;
                  chg = fbr::cat_cycle_trade_rows(c1, c2, v1, v2, has_cont, S, n_cats, rng,
                                                  diff_buf, cyc_adj, pos_in_path, path_buf);
                } else {
                  int j1 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S)));
                  int j2 = static_cast<int>(rng.next_below(static_cast<uint64_t>(S - 1)));
                  if (j2 >= j1) ++j2;
                  chg = fbr::cat_cycle_trade_cols(cur_c.data(), has_cont ? cur_v.data() : nullptr,
                                                  has_cont, N, S, j1, j2, n_cats, rng,
                                                  diff_buf, cyc_adj, pos_in_path, path_buf);
                }
                if (chg) ++eff_c;
              } else {
                if (N >= 3) {
                  if (fbr::cat_3row_colswap(cur_c.data(), has_cont ? cur_v.data() : nullptr,
                                            has_cont, N, S, rng)) {
                    ++eff_c;
                  }
                } else {
                  do_row_curvecat(eff_c);
                }
              }
            } else if ((t & 1) == 0) {
              do_row_curvecat(eff_c);
            } else {
              do_col_curvecat(eff_c);
            }
          }
        };

        int64_t att0 = 0, eff0 = 0;
        do_trades(burnin_trades, att0, eff0);

        for (size_t k = 0; k < chain_reps[static_cast<size_t>(ch)].size(); ++k) {
          const int rep = chain_reps[static_cast<size_t>(ch)][k];
          int64_t att_k = (k == 0) ? att0 : 0;
          int64_t eff_k = (k == 0) ? eff0 : 0;
          if (k > 0) do_trades(thin_trades, att_k, eff_k);
          att_rep[static_cast<size_t>(rep)] = att_k;
          eff_rep[static_cast<size_t>(rep)] = eff_k;
          rep_cats[static_cast<size_t>(rep)] = cur_c;
          if (has_cont) {
            if (mode_code == 3) {
              // quantize with fixed = "stratum": permute continuous values within each final stratum
              std::vector<std::vector<double>> pools = stratum_vals;
              std::vector<size_t> ptr(static_cast<size_t>(n_cats), 0);
              for (int c = 0; c < n_cats; ++c) {
                auto& pv = pools[static_cast<size_t>(c)];
                for (size_t i = pv.size(); i > 1; --i) {
                  size_t j = static_cast<size_t>(rng.next_below(static_cast<uint64_t>(i)));
                  std::swap(pv[i - 1], pv[j]);
                }
              }
              std::vector<double> vout(static_cast<size_t>(NS), NA_REAL);
              for (int64_t idx = 0; idx < NS; ++idx) {
                int c = cur_c[static_cast<size_t>(idx)];
                if (c >= 0) vout[static_cast<size_t>(idx)] = pools[static_cast<size_t>(c)][ptr[static_cast<size_t>(c)]++];
              }
              rep_vals[static_cast<size_t>(rep)] = std::move(vout);
            } else {
              rep_vals[static_cast<size_t>(rep)] = cur_v;
            }
          }
        }
      } catch (...) {
        failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fbr_cat_chain_exc)
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
    }
    if (eptr) std::rethrow_exception(eptr);
  }

  // Honest frozen_cell_fraction across non-NA cells
  int64_t n_valid_cells = 0, n_frozen = 0;
  for (int64_t pos = 0; pos < NS; ++pos) {
    if (cat0[static_cast<size_t>(pos)] < 0) continue;
    ++n_valid_cells;
    bool chg = false;
    for (int rep = 0; rep < n_rep; ++rep) {
      if (has_cont) {
        if (rep_vals[static_cast<size_t>(rep)][static_cast<size_t>(pos)] != val0[static_cast<size_t>(pos)]) { chg = true; break; }
      } else {
        if (rep_cats[static_cast<size_t>(rep)][static_cast<size_t>(pos)] != cat0[static_cast<size_t>(pos)]) { chg = true; break; }
      }
    }
    if (!chg) ++n_frozen;
  }
  const double frozen_frac = (n_valid_cells > 0) ? (static_cast<double>(n_frozen) / static_cast<double>(n_valid_cells)) : 1.0;

  List out_mats(n_rep);
  int64_t tot_att = 0, tot_eff = 0;
  for (int rep = 0; rep < n_rep; ++rep) {
    tot_att += att_rep[static_cast<size_t>(rep)];
    tot_eff += eff_rep[static_cast<size_t>(rep)];
    if (has_cont) {
      NumericMatrix M(N, S);
      const auto& src = rep_vals[static_cast<size_t>(rep)];
      for (int i = 0; i < N; ++i)
        for (int j = 0; j < S; ++j)
          M(i, j) = src[static_cast<size_t>(i) * static_cast<size_t>(S) + static_cast<size_t>(j)];
      out_mats[rep] = M;
    } else {
      IntegerMatrix M(N, S);
      const auto& src = rep_cats[static_cast<size_t>(rep)];
      for (int i = 0; i < N; ++i)
        for (int j = 0; j < S; ++j) {
          int c = src[static_cast<size_t>(i) * static_cast<size_t>(S) + static_cast<size_t>(j)];
          M(i, j) = (c < 0) ? NA_INTEGER : (c + 1);
        }
      out_mats[rep] = M;
    }
  }

  return List::create(
    Named("matrices")             = out_mats,
    Named("attempted_trades")     = static_cast<double>(tot_att),
    Named("effective_trades")     = static_cast<double>(tot_eff),
    Named("frozen_cell_fraction") = frozen_frac
  );
}

// Internal forced scalar-vs-SIMD parity hook (not exported in NAMESPACE)
// [[Rcpp::export(rng = false)]]
List randomize_simd_parity_cpp(const IntegerMatrix& X_bin,
                               const IntegerMatrix& adm_mask,
                               bool has_mask,
                               int n_trades,
                               int seed) {
  const int N = X_bin.nrow();
  const int S = X_bin.ncol();
  if (N < 2 || S < 1 || n_trades < 1) stop("Invalid arguments to randomize_simd_parity_cpp().");
  if (has_mask && (adm_mask.nrow() != N || adm_mask.ncol() != S)) {
    stop("`adm_mask` dimensions must match `X_bin`.");
  }
  const size_t W = (static_cast<size_t>(S) + 63ULL) / 64ULL;
  std::vector<uint64_t> bits0(static_cast<size_t>(N) * W, 0ULL);
  std::vector<uint64_t> mask_bits(has_mask ? (static_cast<size_t>(N) * W) : 0ULL, 0ULL);
  for (int j = 0; j < S; ++j) {
    for (int i = 0; i < N; ++i) {
      if (has_mask && adm_mask(i, j) != 0) {
        mask_bits[static_cast<size_t>(i) * W + static_cast<size_t>(j >> 6)] |= (1ULL << (j & 63));
      }
      if (X_bin(i, j) != 0) {
        bits0[static_cast<size_t>(i) * W + static_cast<size_t>(j >> 6)] |= (1ULL << (j & 63));
      }
    }
  }

  auto unpack_bits = [&](const std::vector<uint64_t>& st) -> IntegerMatrix {
    IntegerMatrix M(N, S);
    int* mp = INTEGER(M);
    std::fill(mp, mp + static_cast<size_t>(N) * static_cast<size_t>(S), 0);
    for (int j = 0; j < S; ++j) {
      const size_t w = static_cast<size_t>(j >> 6);
      const uint64_t bit = 1ULL << (j & 63);
      for (int i = 0; i < N; ++i) {
        if (st[static_cast<size_t>(i) * W + w] & bit) {
          mp[static_cast<size_t>(j) * static_cast<size_t>(N) + static_cast<size_t>(i)] = 1;
        }
      }
    }
    return M;
  };

  std::vector<std::vector<int>> empty_nbrs, empty_grps;
  std::vector<uint64_t> empty_cdf;
  std::vector<int> pool;
  pool.reserve(static_cast<size_t>(S));
  std::vector<uint64_t> old1_buf(W, 0ULL);

  std::vector<uint64_t> st_scalar = bits0;
  fbr::Xoshiro256 rng_s(fbr::mix_seed(static_cast<uint64_t>(seed), 0xC0B9ULL, 1ULL, 0ULL));
  int64_t att_s = 0, eff_s = 0;
  fbr::run_curveball_trades_scalar(st_scalar, mask_bits, has_mask, N, W, 0,
                                   empty_nbrs, &empty_grps, &empty_cdf, 0ULL,
                                   n_trades, rng_s, pool, old1_buf, att_s, eff_s);

  const bool has_simd = fbr::cpu_supports_avx2_popcnt();
  std::vector<uint64_t> st_simd = bits0;
  fbr::Xoshiro256 rng_v(fbr::mix_seed(static_cast<uint64_t>(seed), 0xC0B9ULL, 1ULL, 0ULL));
  int64_t att_v = 0, eff_v = 0;
  fbr::run_curveball_trades(st_simd, mask_bits, has_mask, N, W, 0,
                            empty_nbrs, &empty_grps, &empty_cdf, 0ULL,
                            n_trades, rng_v, pool, old1_buf, att_v, eff_v, has_simd);

  return List::create(
    Named("has_avx2_popcnt") = has_simd,
    Named("scalar_mat")      = unpack_bits(st_scalar),
    Named("simd_mat")        = unpack_bits(st_simd),
    Named("scalar_att")      = static_cast<double>(att_s),
    Named("simd_att")        = static_cast<double>(att_v),
    Named("scalar_eff")      = static_cast<double>(eff_s),
    Named("simd_eff")        = static_cast<double>(eff_v)
  );
}
