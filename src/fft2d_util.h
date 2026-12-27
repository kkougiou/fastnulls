#ifndef FASTESM_FFT2D_UTIL_H
#define FASTESM_FFT2D_UTIL_H

#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace fesm_fft {

#if defined(__GNUC__) || defined(__clang__)
#define FESM_FFT_NOINLINE __attribute__((noinline))
#else
#define FESM_FFT_NOINLINE
#endif

static constexpr double kPi = 3.141592653589793238462643383279502884;
using cplx = std::complex<double>;

static inline bool is_pow2(int64_t n) noexcept {
  return n > 0 && (n & (n - 1)) == 0;
}

static inline int64_t next_pow2(int64_t n) {
  if (n <= 1) return 1;
  constexpr int64_t kMaxPow2 = (1LL << 61);
  if (n > kMaxPow2) {
    throw std::overflow_error("next_pow2(): requested FFT length exceeds 64-bit limit.");
  }
  int64_t p = 1;
  while (p < n) p <<= 1;
  return p;
}

// 32x32 cache-tiled out-of-place 2D transpose (row-major H x W -> W x H).
// Strictly rearranges storage only (0.0 ULP impact on arithmetic).
template <typename T>
static inline void transpose_tiled_32(const T* src, T* dst,
                                      int64_t H, int64_t W,
                                      int n_threads = 1) noexcept {
  constexpr int64_t kTile = 32;
  const int64_t n_rtiles = (H + kTile - 1) / kTile;
#ifdef _OPENMP
  const int nt = (n_threads > 1 && n_rtiles >= 2 &&
                  H <= std::numeric_limits<int64_t>::max() / std::max<int64_t>(1, W) &&
                  H * W >= 4096) ? n_threads : 1;
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#else
  (void)n_threads;
#endif
  for (int64_t rt = 0; rt < n_rtiles; ++rt) {
    const int64_t r0 = rt * kTile;
    const int64_t r1 = std::min(H, r0 + kTile);
    for (int64_t c0 = 0; c0 < W; c0 += kTile) {
      const int64_t c1 = std::min(W, c0 + kTile);
      for (int64_t r = r0; r < r1; ++r) {
        const T* src_row = src + static_cast<size_t>(r * W);
        for (int64_t c = c0; c < c1; ++c) {
          dst[static_cast<size_t>(c * H + r)] = src_row[static_cast<size_t>(c)];
        }
      }
    }
  }
}

// Reusable power-of-2 radix-2 Cooley-Tukey plan.
// Twiddles are precomputed by replaying the exact `w *= wlen` recurrence per stage
// so every butterfly factor is 0.0-ULP bit-identical to the uncached loop.
struct Radix2Plan {
  int64_t n;
  bool inverse;
  std::vector<std::pair<int64_t, int64_t>> bitrev_swaps;
  std::vector<cplx> twiddles; // stage offset = half - 1, total length n - 1

  Radix2Plan() noexcept : n(0), inverse(false) {}

  Radix2Plan(int64_t n_in, bool inv) : n(n_in), inverse(inv) {
    if (n <= 1) return;
    if (!is_pow2(n)) {
      throw std::invalid_argument("Radix2Plan(): length must be a power of 2.");
    }
    bitrev_swaps.reserve(static_cast<size_t>(n / 2));
    for (int64_t i = 1, j = 0; i < n; ++i) {
      int64_t bit = n >> 1;
      for (; j & bit; bit >>= 1) j ^= bit;
      j ^= bit;
      if (i < j) bitrev_swaps.emplace_back(i, j);
    }
    twiddles.resize(static_cast<size_t>(n - 1));
    for (int64_t len = 2; len <= n; len <<= 1) {
      const double ang = (inverse ? 2.0 : -2.0) * kPi / static_cast<double>(len);
      const cplx wlen(std::cos(ang), std::sin(ang));
      const int64_t half = len >> 1;
      cplx* dst = twiddles.data() + static_cast<size_t>(half - 1);
      cplx w(1.0, 0.0);
      for (int64_t j = 0; j < half; ++j) {
        dst[static_cast<size_t>(j)] = w;
        w *= wlen;
      }
    }
  }

  // Prevent per-call-site inlining differences between serial and OpenMP loops.
  FESM_FFT_NOINLINE void execute(cplx* a) const noexcept {
    if (n <= 1) return;
    for (const auto& sw : bitrev_swaps) {
      std::swap(a[static_cast<size_t>(sw.first)], a[static_cast<size_t>(sw.second)]);
    }
    for (int64_t len = 2; len <= n; len <<= 1) {
      const int64_t half = len >> 1;
      const cplx* tw = twiddles.data() + static_cast<size_t>(half - 1);
      for (int64_t i = 0; i < n; i += len) {
        for (int64_t j = 0; j < half; ++j) {
          const cplx u = a[static_cast<size_t>(i + j)];
          const cplx v = a[static_cast<size_t>(i + j + half)] * tw[static_cast<size_t>(j)];
          a[static_cast<size_t>(i + j)] = u + v;
          a[static_cast<size_t>(i + j + half)] = u - v;
        }
      }
    }
    if (inverse) {
      const double inv_n = 1.0 / static_cast<double>(n);
      for (int64_t i = 0; i < n; ++i) a[static_cast<size_t>(i)] *= inv_n;
    }
  }
};

// Reusable arbitrary-length 1D FFT plan (radix-2 or Bluestein chirp-z).
// Immutable once constructed: safe to share read-only across OpenMP threads.
struct Fft1DPlan {
  int64_t n;
  bool inverse;
  bool pow2;
  int64_t m;
  Radix2Plan r2_direct;
  Radix2Plan r2_fwd;
  Radix2Plan r2_inv;
  std::vector<cplx> chirp;
  std::vector<cplx> fft_B;

  Fft1DPlan() noexcept : n(0), inverse(false), pow2(true), m(0) {}

  Fft1DPlan(int64_t n_in, bool inv) : n(n_in), inverse(inv), pow2(true), m(n_in) {
    if (n <= 1) return;
    if (is_pow2(n)) {
      pow2 = true;
      m = n;
      r2_direct = Radix2Plan(n, inv);
      return;
    }
    if (n > (1LL << 60)) {
      throw std::overflow_error("Fft1DPlan(): length exceeds Bluestein 64-bit limit.");
    }
    pow2 = false;
    m = next_pow2(2 * n - 1);
    r2_fwd = Radix2Plan(m, false);
    r2_inv = Radix2Plan(m, true);

    chirp.resize(static_cast<size_t>(n));
    const double sign = inverse ? 1.0 : -1.0;
    const uint64_t mod2n_u = static_cast<uint64_t>(2) * static_cast<uint64_t>(n);
    for (int64_t k = 0; k < n; ++k) {
      // Exact verbatim chirp angle expression (widened guard for huge n > 3e9)
      const int64_t k2 = (k <= 3000000000LL)
          ? ((k * k) % (2 * n))
          : static_cast<int64_t>((static_cast<uint64_t>(k) * static_cast<uint64_t>(k)) % mod2n_u);
      const double ang = sign * kPi * static_cast<double>(k2) / static_cast<double>(n);
      chirp[static_cast<size_t>(k)] = cplx(std::cos(ang), std::sin(ang));
    }

    fft_B.assign(static_cast<size_t>(m), cplx(0.0, 0.0));
    fft_B[0] = std::conj(chirp[0]);
    for (int64_t k = 1; k < n; ++k) {
      const cplx c = std::conj(chirp[static_cast<size_t>(k)]);
      fft_B[static_cast<size_t>(k)] = c;
      fft_B[static_cast<size_t>(m - k)] = c;
    }
    r2_fwd.execute(fft_B.data());
  }

  size_t scratch_size() const noexcept {
    return (n <= 1 || pow2) ? 0U : static_cast<size_t>(m);
  }

  // Keep 1T and OpenMP paths on one identical compiled machine-code body.
  FESM_FFT_NOINLINE void execute(cplx* a, std::vector<cplx>& scratch_A) const {
    if (n <= 1) return;
    if (pow2) {
      r2_direct.execute(a);
      return;
    }
    const size_t mu = static_cast<size_t>(m);
    if (scratch_A.size() < mu) scratch_A.resize(mu);
    for (int64_t k = 0; k < n; ++k) {
      scratch_A[static_cast<size_t>(k)] = a[static_cast<size_t>(k)] * chirp[static_cast<size_t>(k)];
    }
    for (int64_t k = n; k < m; ++k) {
      scratch_A[static_cast<size_t>(k)] = cplx(0.0, 0.0);
    }
    r2_fwd.execute(scratch_A.data());
    for (int64_t i = 0; i < m; ++i) {
      scratch_A[static_cast<size_t>(i)] *= fft_B[static_cast<size_t>(i)];
    }
    r2_inv.execute(scratch_A.data());

    const double scale = inverse ? (1.0 / static_cast<double>(n)) : 1.0;
    for (int64_t k = 0; k < n; ++k) {
      a[static_cast<size_t>(k)] = scratch_A[static_cast<size_t>(k)] * chirp[static_cast<size_t>(k)] * scale;
    }
  }
};

// Reusable orthonormal 1D DCT-II / IDCT-II plan via Makhoul permutation + Fft1DPlan.
struct Dct1DPlan {
  int64_t n;
  bool inverse;
  double s0;
  double s1;
  Fft1DPlan fft_plan;
  std::vector<cplx> rot;

  Dct1DPlan() noexcept : n(0), inverse(false), s0(1.0), s1(1.0) {}

  Dct1DPlan(int64_t n_in, bool inv) : n(n_in), inverse(inv), s0(1.0), s1(1.0) {
    if (n <= 1) return;
    fft_plan = Fft1DPlan(n, inv);
    rot.resize(static_cast<size_t>(n), cplx(1.0, 0.0));
    if (!inverse) {
      s0 = std::sqrt(1.0 / static_cast<double>(n));
      s1 = std::sqrt(2.0 / static_cast<double>(n));
      for (int64_t k = 1; k < n; ++k) {
        const double ang = -kPi * static_cast<double>(k) / (2.0 * static_cast<double>(n));
        rot[static_cast<size_t>(k)] = cplx(std::cos(ang), std::sin(ang));
      }
    } else {
      s0 = std::sqrt(static_cast<double>(n));
      s1 = std::sqrt(0.5 * static_cast<double>(n));
      for (int64_t k = 1; k < n; ++k) {
        const double ang = kPi * static_cast<double>(k) / (2.0 * static_cast<double>(n));
        rot[static_cast<size_t>(k)] = cplx(std::cos(ang), std::sin(ang));
      }
    }
  }

  size_t fft_scratch_size() const noexcept {
    return fft_plan.scratch_size();
  }

  FESM_FFT_NOINLINE void execute(double* x, std::vector<cplx>& y_buf, std::vector<cplx>& fft_scratch) const {
    if (n <= 1) return;
    const size_t nu = static_cast<size_t>(n);
    if (y_buf.size() < nu) y_buf.resize(nu);
    const int64_t half = (n + 1) / 2;
    if (!inverse) {
      for (int64_t i = 0; i < half; ++i) {
        y_buf[static_cast<size_t>(i)] = cplx(x[static_cast<size_t>(2 * i)], 0.0);
      }
      for (int64_t i = 0; i < n / 2; ++i) {
        y_buf[static_cast<size_t>(n - 1 - i)] = cplx(x[static_cast<size_t>(2 * i + 1)], 0.0);
      }
      fft_plan.execute(y_buf.data(), fft_scratch);
      x[0] = y_buf[0].real() * s0;
      for (int64_t k = 1; k < n; ++k) {
        x[static_cast<size_t>(k)] = (y_buf[static_cast<size_t>(k)] * rot[static_cast<size_t>(k)]).real() * s1;
      }
    } else {
      y_buf[0] = cplx(x[0] * s0, 0.0);
      for (int64_t k = 1; k < n; ++k) {
        const double a = x[static_cast<size_t>(k)] * s1;
        const double b = x[static_cast<size_t>(n - k)] * s1;
        y_buf[static_cast<size_t>(k)] = rot[static_cast<size_t>(k)] * cplx(a, -b);
      }
      fft_plan.execute(y_buf.data(), fft_scratch);
      for (int64_t i = 0; i < half; ++i) {
        x[static_cast<size_t>(2 * i)] = y_buf[static_cast<size_t>(i)].real();
      }
      for (int64_t i = 0; i < n / 2; ++i) {
        x[static_cast<size_t>(2 * i + 1)] = y_buf[static_cast<size_t>(n - 1 - i)].real();
      }
    }
  }
};

// In-place iterative radix-2 Cooley-Tukey 1D FFT (length N must be power of 2)
static inline void fft1d_radix2(std::vector<cplx>& a, bool inverse) {
  const int64_t n = static_cast<int64_t>(a.size());
  if (n <= 1) return;
  Radix2Plan plan(n, inverse);
  plan.execute(a.data());
}

// Arbitrary-length 1D FFT via Bluestein chirp-z algorithm (exact for any N >= 1)
static inline void fft1d(std::vector<cplx>& a, bool inverse) {
  const int64_t n = static_cast<int64_t>(a.size());
  if (n <= 1) return;
  Fft1DPlan plan(n, inverse);
  std::vector<cplx> scratch(plan.scratch_size());
  plan.execute(a.data(), scratch);
}

// Zero-allocation single-threaded 2D FFT execution using precomputed plans & caller scratch.
static inline void fft2d_execute_1t(std::vector<cplx>& grid,
                                    int64_t H, int64_t W,
                                    const Fft1DPlan& plan_row,
                                    const Fft1DPlan& plan_col,
                                    std::vector<cplx>& grid_T,
                                    std::vector<cplx>& scratch_1d) {
  if (H <= 0 || W <= 0) return;
  if (H > std::numeric_limits<int64_t>::max() / W ||
      static_cast<uint64_t>(H) * static_cast<uint64_t>(W) > static_cast<uint64_t>(grid.size())) {
    throw std::invalid_argument("fft2d_execute_1t(): grid dimensions exceed buffer size.");
  }
  const size_t need_scr = std::max(plan_row.scratch_size(), plan_col.scratch_size());
  if (scratch_1d.size() < need_scr) scratch_1d.resize(need_scr);

  if (W > 1) {
    for (int64_t r = 0; r < H; ++r) {
      plan_row.execute(grid.data() + static_cast<size_t>(r * W), scratch_1d);
    }
  }
  if (H > 1) {
    if (W == 1) {
      plan_col.execute(grid.data(), scratch_1d);
    } else {
      const size_t n_tot = static_cast<size_t>(H) * static_cast<size_t>(W);
      if (grid_T.size() < n_tot) grid_T.resize(n_tot);
      transpose_tiled_32(grid.data(), grid_T.data(), H, W, 1);
      for (int64_t c = 0; c < W; ++c) {
        plan_col.execute(grid_T.data() + static_cast<size_t>(c * H), scratch_1d);
      }
      transpose_tiled_32(grid_T.data(), grid.data(), W, H, 1);
    }
  }
}

// 2D row-major complex FFT/IFFT with precomputed plans & 32x32 tiled transpose (OpenMP exception-safe)
static inline void fft2d_with_plans(std::vector<cplx>& grid, int64_t H, int64_t W,
                                    const Fft1DPlan& plan_row, const Fft1DPlan& plan_col,
                                    int n_threads = 1) {
  if (H <= 0 || W <= 0) return;
  if (H > std::numeric_limits<int64_t>::max() / W ||
      static_cast<uint64_t>(H) * static_cast<uint64_t>(W) > static_cast<uint64_t>(grid.size())) {
    throw std::invalid_argument("fft2d(): grid dimensions exceed buffer size.");
  }
  int nt = (n_threads > 1) ? n_threads : 1;
  if (nt == 1) {
    std::vector<cplx> grid_T;
    std::vector<cplx> scratch_1d;
    fft2d_execute_1t(grid, H, W, plan_row, plan_col, grid_T, scratch_1d);
    return;
  }

  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

  // Transform rows in-place at unit stride
  if (W > 1) {
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && H >= 8)
#endif
    {
      std::vector<cplx> scratch_1d;
      bool thread_ok = true;
      try {
        scratch_1d.resize(plan_row.scratch_size());
      } catch (...) {
        thread_ok = false;
        failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fesm_fft2d_row_exc)
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int64_t r = 0; r < H; ++r) {
        if (!thread_ok || failed.load(std::memory_order_relaxed)) continue;
        try {
          plan_row.execute(grid.data() + static_cast<size_t>(r * W), scratch_1d);
        } catch (...) {
          failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fesm_fft2d_row_exc)
#endif
          {
            if (!eptr) eptr = std::current_exception();
          }
        }
      }
    }
    if (eptr) std::rethrow_exception(eptr);
  }

  // Transform columns at unit stride via 32x32 cache-tiled transpose
  if (H > 1) {
    if (W == 1) {
      std::vector<cplx> scratch_1d(plan_col.scratch_size());
      plan_col.execute(grid.data(), scratch_1d);
    } else {
      std::vector<cplx> grid_T(static_cast<size_t>(H) * static_cast<size_t>(W));
      transpose_tiled_32(grid.data(), grid_T.data(), H, W, nt);
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && W >= 8)
#endif
      {
        std::vector<cplx> scratch_1d;
        bool thread_ok = true;
        try {
          scratch_1d.resize(plan_col.scratch_size());
        } catch (...) {
          thread_ok = false;
          failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fesm_fft2d_col_exc)
#endif
          {
            if (!eptr) eptr = std::current_exception();
          }
        }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int64_t c = 0; c < W; ++c) {
          if (!thread_ok || failed.load(std::memory_order_relaxed)) continue;
          try {
            plan_col.execute(grid_T.data() + static_cast<size_t>(c * H), scratch_1d);
          } catch (...) {
            failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fesm_fft2d_col_exc)
#endif
            {
              if (!eptr) eptr = std::current_exception();
            }
          }
        }
      }
      if (eptr) std::rethrow_exception(eptr);
      transpose_tiled_32(grid_T.data(), grid.data(), W, H, nt);
    }
  }
}

static inline void fft2d(std::vector<cplx>& grid, int64_t H, int64_t W,
                         bool inverse, int n_threads = 1) {
  if (H <= 0 || W <= 0) return;
  Fft1DPlan plan_row(W, inverse);
  if (H == W) {
    fft2d_with_plans(grid, H, W, plan_row, plan_row, n_threads);
  } else {
    Fft1DPlan plan_col(H, inverse);
    fft2d_with_plans(grid, H, W, plan_row, plan_col, n_threads);
  }
}

// Orthonormal 1D DCT-II (forward) via Makhoul O(N log N) permutation + FFT
static inline void dct2_1d(std::vector<double>& x) {
  const int64_t n = static_cast<int64_t>(x.size());
  if (n <= 1) return;
  Dct1DPlan plan(n, false);
  std::vector<cplx> y_buf(static_cast<size_t>(n));
  std::vector<cplx> scratch(plan.fft_scratch_size());
  plan.execute(x.data(), y_buf, scratch);
}

// Exact inverse of orthonormal 1D DCT-II (= orthonormal 1D DCT-III) in O(N log N)
static inline void idct2_1d(std::vector<double>& X) {
  const int64_t n = static_cast<int64_t>(X.size());
  if (n <= 1) return;
  Dct1DPlan plan(n, true);
  std::vector<cplx> y_buf(static_cast<size_t>(n));
  std::vector<cplx> scratch(plan.fft_scratch_size());
  plan.execute(X.data(), y_buf, scratch);
}

// Zero-allocation single-threaded 2D DCT-II / IDCT-II using precomputed plans & caller scratch.
static inline void dct2_2d_execute_1t(std::vector<double>& grid,
                                      int64_t H, int64_t W,
                                      const Dct1DPlan& plan_row,
                                      const Dct1DPlan& plan_col,
                                      std::vector<double>& grid_T,
                                      std::vector<cplx>& y_buf,
                                      std::vector<cplx>& fft_scratch) {
  if (H <= 0 || W <= 0) return;
  if (H > std::numeric_limits<int64_t>::max() / W ||
      static_cast<uint64_t>(H) * static_cast<uint64_t>(W) > static_cast<uint64_t>(grid.size())) {
    throw std::invalid_argument("dct2_2d_execute_1t(): grid dimensions exceed buffer size.");
  }
  const size_t need_y = static_cast<size_t>(std::max(H, W));
  if (y_buf.size() < need_y) y_buf.resize(need_y);
  const size_t need_scr = std::max(plan_row.fft_scratch_size(), plan_col.fft_scratch_size());
  if (fft_scratch.size() < need_scr) fft_scratch.resize(need_scr);

  if (W > 1) {
    for (int64_t r = 0; r < H; ++r) {
      plan_row.execute(grid.data() + static_cast<size_t>(r * W), y_buf, fft_scratch);
    }
  }
  if (H > 1) {
    if (W == 1) {
      plan_col.execute(grid.data(), y_buf, fft_scratch);
    } else {
      const size_t n_tot = static_cast<size_t>(H) * static_cast<size_t>(W);
      if (grid_T.size() < n_tot) grid_T.resize(n_tot);
      transpose_tiled_32(grid.data(), grid_T.data(), H, W, 1);
      for (int64_t c = 0; c < W; ++c) {
        plan_col.execute(grid_T.data() + static_cast<size_t>(c * H), y_buf, fft_scratch);
      }
      transpose_tiled_32(grid_T.data(), grid.data(), W, H, 1);
    }
  }
}

// Orthonormal 2D DCT-II / IDCT-II with precomputed plans & 32x32 tiled transpose (OpenMP exception-safe)
static inline void dct2_2d_with_plans(std::vector<double>& grid, int64_t H, int64_t W,
                                      const Dct1DPlan& plan_row, const Dct1DPlan& plan_col,
                                      int n_threads = 1) {
  if (H <= 0 || W <= 0) return;
  if (H > std::numeric_limits<int64_t>::max() / W ||
      static_cast<uint64_t>(H) * static_cast<uint64_t>(W) > static_cast<uint64_t>(grid.size())) {
    throw std::invalid_argument("dct2_2d(): grid dimensions exceed buffer size.");
  }
  int nt = (n_threads > 1) ? n_threads : 1;
  if (nt == 1) {
    std::vector<double> grid_T;
    std::vector<cplx> y_buf;
    std::vector<cplx> fft_scratch;
    dct2_2d_execute_1t(grid, H, W, plan_row, plan_col, grid_T, y_buf, fft_scratch);
    return;
  }

  std::exception_ptr eptr = nullptr;
  std::atomic<bool> failed(false);

  if (W > 1) {
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && H >= 8)
#endif
    {
      std::vector<cplx> y_buf;
      std::vector<cplx> fft_scratch;
      bool thread_ok = true;
      try {
        y_buf.resize(static_cast<size_t>(W));
        fft_scratch.resize(plan_row.fft_scratch_size());
      } catch (...) {
        thread_ok = false;
        failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fesm_dct2_row_exc)
#endif
        {
          if (!eptr) eptr = std::current_exception();
        }
      }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int64_t r = 0; r < H; ++r) {
        if (!thread_ok || failed.load(std::memory_order_relaxed)) continue;
        try {
          plan_row.execute(grid.data() + static_cast<size_t>(r * W), y_buf, fft_scratch);
        } catch (...) {
          failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fesm_dct2_row_exc)
#endif
          {
            if (!eptr) eptr = std::current_exception();
          }
        }
      }
    }
    if (eptr) std::rethrow_exception(eptr);
  }

  if (H > 1) {
    if (W == 1) {
      std::vector<cplx> y_buf(static_cast<size_t>(H));
      std::vector<cplx> fft_scratch(plan_col.fft_scratch_size());
      plan_col.execute(grid.data(), y_buf, fft_scratch);
    } else {
      std::vector<double> grid_T(static_cast<size_t>(H) * static_cast<size_t>(W));
      transpose_tiled_32(grid.data(), grid_T.data(), H, W, nt);
#ifdef _OPENMP
#pragma omp parallel num_threads(nt) if(nt > 1 && W >= 8)
#endif
      {
        std::vector<cplx> y_buf;
        std::vector<cplx> fft_scratch;
        bool thread_ok = true;
        try {
          y_buf.resize(static_cast<size_t>(H));
          fft_scratch.resize(plan_col.fft_scratch_size());
        } catch (...) {
          thread_ok = false;
          failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fesm_dct2_col_exc)
#endif
          {
            if (!eptr) eptr = std::current_exception();
          }
        }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int64_t c = 0; c < W; ++c) {
          if (!thread_ok || failed.load(std::memory_order_relaxed)) continue;
          try {
            plan_col.execute(grid_T.data() + static_cast<size_t>(c * H), y_buf, fft_scratch);
          } catch (...) {
            failed.store(true, std::memory_order_relaxed);
#ifdef _OPENMP
#pragma omp critical(fesm_dct2_col_exc)
#endif
            {
              if (!eptr) eptr = std::current_exception();
            }
          }
        }
      }
      if (eptr) std::rethrow_exception(eptr);
      transpose_tiled_32(grid_T.data(), grid.data(), W, H, nt);
    }
  }
}

static inline void dct2_2d(std::vector<double>& grid, int64_t H, int64_t W,
                           bool inverse, int n_threads = 1) {
  if (H <= 0 || W <= 0) return;
  Dct1DPlan plan_row(W, inverse);
  if (H == W) {
    dct2_2d_with_plans(grid, H, W, plan_row, plan_row, n_threads);
  } else {
    Dct1DPlan plan_col(H, inverse);
    dct2_2d_with_plans(grid, H, W, plan_row, plan_col, n_threads);
  }
}

}  // namespace fesm_fft

#endif  // FASTESM_FFT2D_UTIL_H
