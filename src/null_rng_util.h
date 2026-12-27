#ifndef FASTESM_NULL_RNG_UTIL_H
#define FASTESM_NULL_RNG_UTIL_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace fesm_null {

static constexpr double kPi = 3.141592653589793238462643383279502884;
static constexpr double kDegToRad = kPi / 180.0;
static constexpr double kEarthRadiusM = 6378137.0;

// Deterministic SplitMix64 bit-mixer (zero additive seed collisions across tuples)
static inline uint64_t splitmix64_next(uint64_t& x) noexcept {
  uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static inline uint64_t mix_tuple_seed(uint64_t s0, uint64_t s1 = 0ULL,
                                      uint64_t s2 = 0ULL, uint64_t s3 = 0ULL) noexcept {
  uint64_t h = s0 ^ 0x243F6A8885A308D3ULL;
  h = splitmix64_next(h);
  h ^= s1 + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
  h = splitmix64_next(h);
  h ^= s2 + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
  h = splitmix64_next(h);
  h ^= s3 + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
  return splitmix64_next(h);
}

// Cross-platform deterministic xoshiro256** PRNG + explicit Box-Muller (zero std::*_distribution)
struct Xoshiro256 {
  uint64_t s[4];
  bool has_spare;
  double spare;

  explicit Xoshiro256(uint64_t seed) noexcept : has_spare(false), spare(0.0) {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) s[i] = splitmix64_next(x);
  }

  static inline uint64_t rotl(uint64_t x, int k) noexcept {
    return (x << k) | (x >> (64 - k));
  }

  inline uint64_t next_u64() noexcept {
    const uint64_t result = rotl(s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl(s[3], 45);
    return result;
  }

  // Unbiased rejection sampling in [0, bound)
  inline uint64_t next_below(uint64_t bound) noexcept {
    if (bound <= 1ULL) return 0ULL;
    const uint64_t threshold = (-bound) % bound;
    for (;;) {
      const uint64_t r = next_u64();
      if (r >= threshold) return r % bound;
    }
  }

  // Uniform in [0, 1) with exact 53-bit precision
  inline double next_u01() noexcept {
    return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
  }

  // Uniform in (0, 1] strictly positive (safe for log)
  inline double next_u01_open_low() noexcept {
    return (static_cast<double>(next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  }

  // Deterministic Box-Muller standard normal with open lower bound
  inline double next_normal() noexcept {
    if (has_spare) {
      has_spare = false;
      return spare;
    }
    const double u1 = next_u01_open_low();
    const double u2 = next_u01();
    const double r = std::sqrt(-2.0 * std::log(u1));
    const double theta = 2.0 * kPi * u2;
    spare = r * std::sin(theta);
    has_spare = true;
    return r * std::cos(theta);
  }
};

// Exact geodesic Haversine distance in metres (Earth radius default 6378137 m for dismo parity)
static inline double haversine_m(double lon1, double lat1,
                                 double lon2, double lat2,
                                 double radius_m = kEarthRadiusM) noexcept {
  const double dlat = (lat2 - lat1) * kDegToRad;
  const double dlon = (lon2 - lon1) * kDegToRad;
  const double rlat1 = lat1 * kDegToRad;
  const double rlat2 = lat2 * kDegToRad;
  const double s1 = std::sin(0.5 * dlat);
  const double s2 = std::sin(0.5 * dlon);
  double a = s1 * s1 + std::cos(rlat1) * std::cos(rlat2) * s2 * s2;
  if (a < 0.0) a = 0.0;
  if (a > 1.0) a = 1.0;
  return 2.0 * radius_m * std::asin(std::sqrt(a));
}

static inline double pair_dist_m(double x1, double y1, double x2, double y2,
                                 bool is_lonlat,
                                 double radius_m = kEarthRadiusM) noexcept {
  if (is_lonlat) return haversine_m(x1, y1, x2, y2, radius_m);
  const double dx = x2 - x1;
  const double dy = y2 - y1;
  return std::hypot(dx, dy);
}

// Fixed-chunk sequential/OpenMP dot product guaranteeing identical 1T == NT parenthesisation
static inline double fixed_chunk_dot(const double* a, const double* b, int64_t n,
                                     int n_threads = 1, int64_t chunk = 1024) {
  if (n <= 0) return 0.0;
  const int64_t n_chunks = (n + chunk - 1) / chunk;
  std::vector<double> partials(static_cast<size_t>(n_chunks), 0.0);
#ifdef _OPENMP
  int nt = (n_chunks >= 4 && n_threads > 1) ? n_threads : 1;
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#else
  (void)n_threads;
#endif
  for (int64_t c = 0; c < n_chunks; ++c) {
    const int64_t i0 = c * chunk;
    const int64_t i1 = std::min(n, i0 + chunk);
    double s = 0.0;
    for (int64_t i = i0; i < i1; ++i) s += a[i] * b[i];
    partials[static_cast<size_t>(c)] = s;
  }
  double total = 0.0;
  for (int64_t c = 0; c < n_chunks; ++c) total += partials[static_cast<size_t>(c)];
  return total;
}

static inline double fixed_chunk_sum(const double* a, int64_t n,
                                     int n_threads = 1, int64_t chunk = 1024) {
  if (n <= 0) return 0.0;
  const int64_t n_chunks = (n + chunk - 1) / chunk;
  std::vector<double> partials(static_cast<size_t>(n_chunks), 0.0);
#ifdef _OPENMP
  int nt = (n_chunks >= 4 && n_threads > 1) ? n_threads : 1;
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#else
  (void)n_threads;
#endif
  for (int64_t c = 0; c < n_chunks; ++c) {
    const int64_t i0 = c * chunk;
    const int64_t i1 = std::min(n, i0 + chunk);
    double s = 0.0;
    for (int64_t i = i0; i < i1; ++i) s += a[i];
    partials[static_cast<size_t>(c)] = s;
  }
  double total = 0.0;
  for (int64_t c = 0; c < n_chunks; ++c) total += partials[static_cast<size_t>(c)];
  return total;
}

}  // namespace fesm_null

#endif  // FASTESM_NULL_RNG_UTIL_H
