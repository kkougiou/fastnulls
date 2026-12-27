#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "null_rng_util.h"

using namespace Rcpp;
using namespace fesm_null;

namespace {

using GridCell = std::pair<std::int64_t, std::int64_t>;

struct GridHash {
  std::size_t operator()(const GridCell& cell) const noexcept {
    const auto x = static_cast<std::uint64_t>(cell.first);
    const auto y = static_cast<std::uint64_t>(cell.second);
    return static_cast<std::size_t>(x ^ (y + 0x9e3779b97f4a7c15ULL + (x << 6) + (x >> 2)));
  }
};

class LocalPoolIndex {
public:
  void build(const double* x, const double* y, std::int64_t size,
             bool geographic, double earth_radius, double step_m) {
    size_ = size;
    geographic_ = geographic;
    radius_ = earth_radius;
    origin_x_ = geographic ? 0.0 : *std::min_element(x, x + size);
    origin_y_ = geographic ? -90.0 : *std::min_element(y, y + size);
    width_ = geographic ? std::max(1e-4, std::min(5.0, step_m / radius_ / kDegToRad)) :
      std::max(1.0, step_m);
    if (geographic) {
      columns_ = static_cast<std::int64_t>(std::ceil(360.0 / width_));
      width_ = 360.0 / static_cast<double>(columns_);
    }
    buckets_.reserve(static_cast<std::size_t>(size));
    for (std::int64_t i = 0; i < size; ++i) buckets_[cell(x[i], y[i])].push_back(i);
  }

  template <class Visit>
  void visit(double x, double y, double radius_m, Visit handle) const {
    double dx = radius_m;
    double dy = radius_m;
    if (geographic_) {
      const double angle = radius_m / radius_;
      dy = angle / kDegToRad;
      const double latitude = std::abs(y) * kDegToRad;
      dx = latitude + angle >= 90.0 * kDegToRad ? 180.0 :
        std::asin(std::min(1.0, std::sin(angle) / std::cos(latitude))) / kDegToRad;
      x = longitude(x);
    }
    const auto first_x = index(x - dx, origin_x_);
    const auto last_x = index(x + dx, origin_x_);
    const auto first_y = index(y - dy, origin_y_);
    const auto last_y = index(y + dy, origin_y_);
    const double bin_count = (1.0 + last_x - first_x) * (1.0 + last_y - first_y);
    if ((dx >= 180.0 && geographic_) || bin_count >= static_cast<double>(buckets_.size())) {
      for (std::int64_t i = 0; i < size_; ++i) handle(i);
      return;
    }
    for (std::int64_t iy = first_y; iy <= last_y; ++iy) {
      for (std::int64_t ix = first_x; ix <= last_x; ++ix) {
        std::int64_t wrapped = ix;
        if (geographic_) wrapped = (ix % columns_ + columns_) % columns_;
        const auto group = buckets_.find({wrapped, iy});
        if (group != buckets_.end()) {
          for (const auto i : group->second) handle(i);
        }
      }
    }
  }

private:
  static double longitude(double x) {
    const double value = std::fmod(x, 360.0);
    return value < 0.0 ? value + 360.0 : value;
  }

  std::int64_t index(double value, double origin) const {
    constexpr double limit = 1e15;
    return static_cast<std::int64_t>(std::max(-limit, std::min(limit, std::floor((value - origin) / width_))));
  }

  GridCell cell(double x, double y) const {
    return {index(geographic_ ? longitude(x) : x, origin_x_), index(y, origin_y_)};
  }

  std::unordered_map<GridCell, std::vector<std::int64_t>, GridHash> buckets_;
  std::int64_t size_ = 0;
  std::int64_t columns_ = 0;
  bool geographic_ = false;
  double radius_ = 1.0;
  double width_ = 1.0;
  double origin_x_ = 0.0, origin_y_ = 0.0;
};

// Exact Haversine `a` term using precomputed cos(lat * deg2rad) — bit-identical to haversine_m()'s `a`.
static inline double haversine_a_precos(double lon1, double lat1, double cos_lat1,
                                        double lon2, double lat2, double cos_lat2) noexcept {
  const double dlat = (lat2 - lat1) * kDegToRad;
  const double dlon = (lon2 - lon1) * kDegToRad;
  const double s1 = std::sin(0.5 * dlat);
  const double s2 = std::sin(0.5 * dlon);
  double a = s1 * s1 + cos_lat1 * cos_lat2 * s2 * s2;
  if (a < 0.0) a = 0.0;
  if (a > 1.0) a = 1.0;
  return a;
}

struct DistHist {
  int n_bins;       // total histogram bins (including 1 overflow bin if used)
  int n_core_bins;  // core bins over observed range
  bool has_overflow;
  double alpha;     // count smoothing (1.0 Laplace for osborne, 0.5 Jeffreys for rare_endemic)
  double log_scale; // 1/log(10) for osborne base-10, 1.0 for natural log
  int div_code;     // 0 = KL, 1 = JSD
  bool is_lonlat;
  double earth_radius_m;
  std::vector<double> edges;  // length n_core_bins + 1
  std::vector<int64_t> obs_counts;
  int64_t obs_total;
  std::vector<double> p_obs;

  // monotone transformed edges (Haversine a_b or planar e_b^2) with 64*eps boundary bands
  bool fast_ok;
  std::vector<double> fast_edges;
  std::vector<double> fast_bands;

  // exact per-bin score term LUT (zero inner-loop std::log, 0.0-ULP identical!)
  bool has_lut;
  int64_t lut_sim_total;
  size_t lut_stride;
  std::vector<double> kl_lut;
  std::vector<double> jsd_lut_p;
  std::vector<double> jsd_lut_q;

  void build_fast_edges(bool lonlat_in, double radius_m_in) {
    is_lonlat = lonlat_in;
    earth_radius_m = radius_m_in;
    const size_t ne = edges.size();
    fast_edges.assign(ne, 0.0);
    fast_bands.assign(ne, std::numeric_limits<double>::infinity());
    fast_ok = (ne >= 2);
    if (!fast_ok) return;
    const double eps = std::numeric_limits<double>::epsilon();
    const double band_mult = 64.0 * eps;

    if (is_lonlat) {
      const double antipode_guard = kPi * earth_radius_m * 0.99;
      for (size_t b = 0; b < ne; ++b) {
        const double eb = edges[b];
        if (!std::isfinite(eb)) {
          fast_ok = false;
          return;
        }
        if (eb < 0.0) {
          // Exact d >= 0 is always strictly greater than a negative edge
          fast_edges[b] = -1.0;
          fast_bands[b] = 0.0;
        } else if (eb == 0.0) {
          fast_edges[b] = 0.0;
          fast_bands[b] = band_mult;
        } else if (eb >= antipode_guard) {
          fast_edges[b] = 1.0;
          fast_bands[b] = std::numeric_limits<double>::infinity();
        } else {
          const double sb = std::sin(eb / (2.0 * earth_radius_m));
          const double ab = sb * sb;
          fast_edges[b] = ab;
          fast_bands[b] = (ab > 0.999)
              ? std::numeric_limits<double>::infinity()
              : (band_mult * std::max(ab, 1e-300));
        }
      }
    } else {
      for (size_t b = 0; b < ne; ++b) {
        const double eb = edges[b];
        if (!std::isfinite(eb)) {
          fast_ok = false;
          return;
        }
        if (eb < 0.0) {
          fast_edges[b] = -1.0;
          fast_bands[b] = 0.0;
        } else if (eb == 0.0) {
          fast_edges[b] = 0.0;
          fast_bands[b] = band_mult;
        } else if (eb > 1e145 || eb < 1e-145) {
          fast_ok = false;
          return;
        } else {
          const double e2 = eb * eb;
          fast_edges[b] = e2;
          fast_bands[b] = band_mult * std::max(e2, 1e-300);
        }
      }
    }
    for (size_t b = 1; b < ne; ++b) {
      if (fast_edges[b] < fast_edges[b - 1]) {
        fast_ok = false;
        return;
      }
    }
  }

  void build_score_lut(int64_t expected_total) {
    has_lut = false;
    lut_sim_total = -1;
    lut_stride = 0;
    kl_lut.clear();
    jsd_lut_p.clear();
    jsd_lut_q.clear();
    if (n_bins <= 0 || expected_total < 0) return;
    const uint64_t stride_u = static_cast<uint64_t>(expected_total) + 1ULL;
    if (static_cast<uint64_t>(n_bins) > 2000000ULL / stride_u) return;
    const double denom_q = static_cast<double>(expected_total) + alpha * static_cast<double>(n_bins);
    if (denom_q <= 0.0) return;

    lut_sim_total = expected_total;
    lut_stride = static_cast<size_t>(stride_u);
    const size_t total_entries = static_cast<size_t>(n_bins) * lut_stride;

    if (div_code == 0) {
      kl_lut.assign(total_entries, 0.0);
      for (int b = 0; b < n_bins; ++b) {
        const double p = p_obs[static_cast<size_t>(b)];
        const size_t row_off = static_cast<size_t>(b) * lut_stride;
        for (int64_t cnt = 0; cnt <= expected_total; ++cnt) {
          const double q = (static_cast<double>(cnt) + alpha) / denom_q;
          if (p > 0.0 && q > 0.0) {
            kl_lut[row_off + static_cast<size_t>(cnt)] = p * std::log(p / q) * log_scale;
          }
        }
      }
    } else {
      // Store p-term and q-term separately so (val + term_p) + term_q preserves exact IEEE-754 association!
      jsd_lut_p.assign(total_entries, 0.0);
      jsd_lut_q.assign(total_entries, 0.0);
      for (int b = 0; b < n_bins; ++b) {
        const double p = p_obs[static_cast<size_t>(b)];
        const size_t row_off = static_cast<size_t>(b) * lut_stride;
        for (int64_t cnt = 0; cnt <= expected_total; ++cnt) {
          const double q = (static_cast<double>(cnt) + alpha) / denom_q;
          const double m = 0.5 * (p + q);
          if (p > 0.0 && m > 0.0) {
            jsd_lut_p[row_off + static_cast<size_t>(cnt)] = 0.5 * p * std::log(p / m) * log_scale;
          }
          if (q > 0.0 && m > 0.0) {
            jsd_lut_q[row_off + static_cast<size_t>(cnt)] = 0.5 * q * std::log(q / m) * log_scale;
          }
        }
      }
    }
    has_lut = true;
  }

  int bin_of(double d) const noexcept {
    if (d < edges.front() || d > edges.back()) {
      return has_overflow ? n_core_bins : (d < edges.front() ? 0 : n_core_bins - 1);
    }
    if (n_core_bins <= 1) return 0;
    auto it = std::upper_bound(edges.begin() + 1, edges.end() - 1, d);
    int b = static_cast<int>(it - edges.begin()) - 1;
    if (b < 0) b = 0;
    if (b >= n_core_bins) b = n_core_bins - 1;
    return b;
  }

  // Exact fast bin lookup from Haversine `a` (lon/lat) or `d^2` (planar).
  // Falls back to exact pair_dist_m() inside the 64*eps boundary band of any edge (0.0 ULP!).
  template <typename ExactDistFn>
  int bin_of_fast(double mv, bool mv_valid, ExactDistFn&& exact_dist_fn) const noexcept {
    if (!fast_ok || !mv_valid) {
      return bin_of(exact_dist_fn());
    }
    const double f_lo = fast_edges.front();
    const double b_lo = fast_bands.front();
    const double f_hi = fast_edges.back();
    const double b_hi = fast_bands.back();
    if (!std::isfinite(b_lo) || std::fabs(mv - f_lo) <= b_lo) {
      return bin_of(exact_dist_fn());
    }
    if (!std::isfinite(b_hi) || std::fabs(mv - f_hi) <= b_hi) {
      return bin_of(exact_dist_fn());
    }
    if (mv < f_lo || mv > f_hi) {
      return has_overflow ? n_core_bins : (mv < f_lo ? 0 : n_core_bins - 1);
    }
    if (n_core_bins <= 1) return 0;
    auto it = std::upper_bound(fast_edges.begin() + 1, fast_edges.end() - 1, mv);
    int b = static_cast<int>(it - fast_edges.begin()) - 1;
    if (b < 0) b = 0;
    if (b >= n_core_bins) b = n_core_bins - 1;
    if (b >= 1) {
      const double bnd = fast_bands[static_cast<size_t>(b)];
      if (!std::isfinite(bnd) || (mv - fast_edges[static_cast<size_t>(b)]) <= bnd) {
        return bin_of(exact_dist_fn());
      }
    }
    if (b + 1 < n_core_bins) {
      const double bnd = fast_bands[static_cast<size_t>(b + 1)];
      if (!std::isfinite(bnd) || (fast_edges[static_cast<size_t>(b + 1)] - mv) <= bnd) {
        return bin_of(exact_dist_fn());
      }
    }
    return b;
  }

  double score(const std::vector<int64_t>& sim_counts, int64_t sim_total) const noexcept {
    const double denom_q = static_cast<double>(sim_total) + alpha * static_cast<double>(n_bins);
    if (denom_q <= 0.0) return 0.0;
    double val = 0.0;
    if (has_lut && sim_total == lut_sim_total) {
      if (div_code == 0) {
        for (int b = 0; b < n_bins; ++b) {
          const int64_t cnt = sim_counts[static_cast<size_t>(b)];
          if (p_obs[static_cast<size_t>(b)] > 0.0 && (static_cast<double>(cnt) + alpha) > 0.0) {
            val += kl_lut[static_cast<size_t>(b) * lut_stride + static_cast<size_t>(cnt)];
          }
        }
      } else {
        for (int b = 0; b < n_bins; ++b) {
          const int64_t cnt = sim_counts[static_cast<size_t>(b)];
          const double p = p_obs[static_cast<size_t>(b)];
          const double q_num = static_cast<double>(cnt) + alpha;
          const size_t idx = static_cast<size_t>(b) * lut_stride + static_cast<size_t>(cnt);
          if (p > 0.0 && (p > 0.0 || q_num > 0.0)) val += jsd_lut_p[idx];
          if (q_num > 0.0) val += jsd_lut_q[idx];
        }
      }
      return (val < 0.0 && val > -1e-12) ? 0.0 : val;
    }

    if (div_code == 0) {
      // D_KL(P_obs || Q_sim)
      for (int b = 0; b < n_bins; ++b) {
        const double p = p_obs[static_cast<size_t>(b)];
        const double q = (static_cast<double>(sim_counts[static_cast<size_t>(b)]) + alpha) / denom_q;
        if (p > 0.0 && q > 0.0) {
          val += p * std::log(p / q) * log_scale;
        }
      }
    } else {
      // Jensen-Shannon divergence (symmetric, bounded in [0, ln 2])
      for (int b = 0; b < n_bins; ++b) {
        const double p = p_obs[static_cast<size_t>(b)];
        const double q = (static_cast<double>(sim_counts[static_cast<size_t>(b)]) + alpha) / denom_q;
        const double m = 0.5 * (p + q);
        if (p > 0.0 && m > 0.0) val += 0.5 * p * std::log(p / m) * log_scale;
        if (q > 0.0 && m > 0.0) val += 0.5 * q * std::log(q / m) * log_scale;
      }
    }
    return (val < 0.0 && val > -1e-12) ? 0.0 : val;
  }
};

static DistHist build_hist(const std::vector<double>& obs_dists,
                           int req_bins,
                           bool quantile_edges,
                           double alpha,
                           double log_scale,
                           int div_code,
                           bool has_overflow,
                           bool is_lonlat,
                           double earth_radius_m) {
  DistHist h;
  h.alpha = alpha;
  h.log_scale = log_scale;
  h.div_code = div_code;
  h.has_overflow = has_overflow;
  h.is_lonlat = is_lonlat;
  h.earth_radius_m = earth_radius_m;
  h.fast_ok = false;
  h.has_lut = false;
  h.lut_sim_total = -1;
  h.lut_stride = 0;
  const int64_t m = static_cast<int64_t>(obs_dists.size());
  h.obs_total = m;

  std::vector<double> sd = obs_dists;
  std::sort(sd.begin(), sd.end());
  const double dmin = sd.empty() ? 0.0 : sd.front();
  const double dmax = sd.empty() ? 1.0 : sd.back();

  int nb = req_bins;
  if (nb <= 0) {
    int auto_b = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(std::max<int64_t>(1, m)))));
    nb = std::max(3, std::min(30, auto_b));
  }
  if (dmax <= dmin + 1e-12) {
    nb = 1;
    h.edges = {dmin - 1e-9, dmax + 1e-9};
  } else if (quantile_edges) {
    h.edges.clear();
    h.edges.push_back(dmin);
    for (int b = 1; b < nb; ++b) {
      double pos = (static_cast<double>(b) / static_cast<double>(nb)) * static_cast<double>(m - 1);
      int64_t i0 = static_cast<int64_t>(std::floor(pos));
      int64_t i1 = std::min(m - 1, i0 + 1);
      double frac = pos - static_cast<double>(i0);
      double val = sd[static_cast<size_t>(i0)] * (1.0 - frac) + sd[static_cast<size_t>(i1)] * frac;
      if (val > h.edges.back() + 1e-12) h.edges.push_back(val);
    }
    if (dmax > h.edges.back() + 1e-12) {
      h.edges.push_back(dmax);
    } else {
      h.edges.back() = dmax;
    }
    nb = std::max(1, static_cast<int>(h.edges.size()) - 1);
  } else {
    h.edges.resize(static_cast<size_t>(nb + 1));
    const double step = (dmax - dmin) / static_cast<double>(nb);
    for (int b = 0; b <= nb; ++b) {
      h.edges[static_cast<size_t>(b)] = (b == nb) ? dmax : (dmin + static_cast<double>(b) * step);
    }
  }

  h.n_core_bins = nb;
  h.n_bins = has_overflow ? (nb + 1) : nb;
  h.obs_counts.assign(static_cast<size_t>(h.n_bins), 0);
  for (int64_t i = 0; i < m; ++i) {
    int b = h.bin_of(obs_dists[static_cast<size_t>(i)]);
    h.obs_counts[static_cast<size_t>(b)] += 1;
  }
  const double denom_p = static_cast<double>(m) + alpha * static_cast<double>(h.n_bins);
  h.p_obs.resize(static_cast<size_t>(h.n_bins), 0.0);
  for (int b = 0; b < h.n_bins; ++b) {
    h.p_obs[static_cast<size_t>(b)] = (static_cast<double>(h.obs_counts[static_cast<size_t>(b)]) + alpha) / denom_p;
  }
  h.build_fast_edges(is_lonlat, earth_radius_m);
  h.build_score_lut(m);
  return h;
}

// Exact 1D Wasserstein-1 distance between two pre-sorted equal-length distance vectors (0.0 ULP!)
static inline double wasserstein_1d_sorted(const std::vector<double>& a_sorted,
                                           const std::vector<double>& b_sorted,
                                           double norm_span) noexcept {
  if (a_sorted.empty() || a_sorted.size() != b_sorted.size()) return 0.0;
  double s = 0.0;
  const size_t n = a_sorted.size();
  for (size_t i = 0; i < n; ++i) s += std::fabs(a_sorted[i] - b_sorted[i]);
  return (s / static_cast<double>(n)) / std::max(1e-9, norm_span);
}

// Exact sorted-multiset update preserving multiplicities (A08: remove exact K copies in `rem`, merge `add`).
// Returns true on exact match (always true for finite distances copied verbatim from pair_dist_mat).
static bool update_sorted_multiset(const std::vector<double>& cur_sorted,
                                   std::vector<double>& rem_vals,
                                   std::vector<double>& add_vals,
                                   std::vector<double>& kept,
                                   std::vector<double>& out_sorted) {
  std::sort(rem_vals.begin(), rem_vals.end());
  std::sort(add_vals.begin(), add_vals.end());
  kept.clear();
  if (kept.capacity() < cur_sorted.size()) kept.reserve(cur_sorted.size());
  size_t r = 0;
  const size_t nr = rem_vals.size();
  for (size_t i = 0; i < cur_sorted.size(); ++i) {
    if (r < nr && cur_sorted[i] == rem_vals[r]) {
      ++r;
    } else {
      kept.push_back(cur_sorted[i]);
    }
  }
  if (r != nr) return false;
  out_sorted.resize(cur_sorted.size());
  std::merge(kept.begin(), kept.end(), add_vals.begin(), add_vals.end(), out_sorted.begin());
  return true;
}

}  // namespace

// [[Rcpp::export(rng = false)]]
IntegerVector fauxcurrence_nearest_pool_cpp(const NumericVector& obs_x,
                                           const NumericVector& obs_y,
                                           const NumericVector& pool_x,
                                           const NumericVector& pool_y,
                                           bool is_lonlat) {
  if (obs_x.size() != obs_y.size() || pool_x.size() != pool_y.size() || pool_x.size() == 0) {
    stop("Observed and pool coordinates must have aligned x and y values and a nonempty pool.");
  }
  if (pool_x.size() > std::numeric_limits<int>::max()) {
    stop("The candidate pool exceeds the supported number of rows.");
  }
  std::vector<double> pool_cos;
  if (is_lonlat) {
    pool_cos.resize(static_cast<size_t>(pool_y.size()));
    for (R_xlen_t j = 0; j < pool_y.size(); ++j) {
      if (std::abs(pool_y[j]) > 90.0) stop("Geographic pool latitudes must lie within [-90, 90] degrees.");
      pool_cos[static_cast<size_t>(j)] = std::cos(pool_y[j] * kDegToRad);
    }
  }
  IntegerVector nearest(obs_x.size());
  for (R_xlen_t i = 0; i < obs_x.size(); ++i) {
    if (is_lonlat && std::abs(obs_y[i]) > 90.0) {
      stop("Geographic observed latitudes must lie within [-90, 90] degrees.");
    }
    const double cos_lat = is_lonlat ? std::cos(obs_y[i] * kDegToRad) : 0.0;
    double best = std::numeric_limits<double>::infinity();
    R_xlen_t best_row = 0;
    for (R_xlen_t j = 0; j < pool_x.size(); ++j) {
      const double dx = pool_x[j] - obs_x[i];
      const double dy = pool_y[j] - obs_y[i];
      const double distance = is_lonlat ?
        haversine_a_precos(obs_x[i], obs_y[i], cos_lat, pool_x[j], pool_y[j],
                          pool_cos[static_cast<size_t>(j)]) : dx * dx + dy * dy;
      if (distance < best) {
        best = distance;
        best_row = j;
      }
    }
    nearest[i] = static_cast<int>(best_row + 1);
  }
  return nearest;
}

// =============================================================================
// Compiled C++17 OpenMP Fauxcurrence Engine
// Supports:
//   - mode_code: 0 = intra, 1 = inter (species-specific focal-vs-het), 2 = inter_sep
//   - variant_code: 0 = osborne (20 equal bins, +1 Laplace, log10 KL, greedy)
//                   1 = rare_endemic (adaptive quantile bins, +0.5 Jeffreys, mixed proposals)
//   - div_code: 0 = KL, 1 = JSD, 2 = Wasserstein-1 (normalized)
//   - opt_code: 0 = greedy (improvement-only), 1 = cooled Metropolis
// =============================================================================
// [[Rcpp::export(rng = false)]]
List fauxcurrence_sim_cpp(const NumericVector& obs_x,
                          const NumericVector& obs_y,
                          const IntegerVector& obs_sp,
                          const NumericVector& pool_x,
                          const NumericVector& pool_y,
                          int n_species,
                          int mode_code,
                          int variant_code,
                          int div_code,
                          int opt_code,
                          int n_rep,
                          int n_bins,
                          int patience,
                          int max_iter,
                          double kl_tol,
                          bool dedup_cells,
                          double inter_weight,
                          bool is_lonlat,
                          double earth_radius_m,
                          int seed,
                          int n_threads,
                          bool spatial_hash = false) {
  const int64_t N_obs = static_cast<int64_t>(obs_x.size());
  const int64_t N_pool = static_cast<int64_t>(pool_x.size());
  if (obs_y.size() != N_obs || obs_sp.size() != N_obs) {
    stop("`obs_x`, `obs_y`, and `obs_sp` must have identical lengths.");
  }
  if (pool_y.size() != N_pool) {
    stop("`pool_x` and `pool_y` must have identical lengths.");
  }
  if (N_obs < 4 || N_pool < 4 || n_species < 1 || n_rep < 1 || n_bins < 0 || patience < 1 || max_iter < 1 || n_threads < 1) {
    stop("Invalid dimensions, counts, or thread count supplied to fauxcurrence_sim_cpp().");
  }
  if (mode_code < 0 || mode_code > 2 || variant_code < 0 || variant_code > 1 ||
      div_code < 0 || div_code > 2 || opt_code < 0 || opt_code > 1) {
    stop("Invalid method/variant/divergence/optimizer code supplied to fauxcurrence_sim_cpp().");
  }
  if (!std::isfinite(kl_tol) || kl_tol < 0.0) {
    stop("`kl_tol` must be a non-negative finite number.");
  }
  if (!std::isfinite(inter_weight) || inter_weight < 0.0 || !std::isfinite(earth_radius_m) || earth_radius_m <= 0.0) {
    stop("Invalid `inter_weight` or `earth_radius_m` supplied to fauxcurrence_sim_cpp().");
  }
  if (static_cast<int64_t>(n_species) > std::numeric_limits<int64_t>::max() / static_cast<int64_t>(n_species)) {
    stop("Species count exceeds 64-bit pair-lookup budget.");
  }
  for (int64_t i = 0; i < N_obs; ++i) {
    if (!std::isfinite(obs_x[static_cast<R_xlen_t>(i)]) || !std::isfinite(obs_y[static_cast<R_xlen_t>(i)])) {
      stop("Observed coordinates in fauxcurrence_sim_cpp() must be finite.");
    }
    if (is_lonlat && (obs_y[static_cast<R_xlen_t>(i)] < -90.0 || obs_y[static_cast<R_xlen_t>(i)] > 90.0)) {
      stop("Geographic observed latitudes must lie within [-90, 90] degrees.");
    }
  }
  for (int64_t i = 0; i < N_pool; ++i) {
    if (!std::isfinite(pool_x[static_cast<R_xlen_t>(i)]) || !std::isfinite(pool_y[static_cast<R_xlen_t>(i)])) {
      stop("Pool coordinates in fauxcurrence_sim_cpp() must be finite.");
    }
    if (is_lonlat && (pool_y[static_cast<R_xlen_t>(i)] < -90.0 || pool_y[static_cast<R_xlen_t>(i)] > 90.0)) {
      stop("Geographic pool latitudes must lie within [-90, 90] degrees.");
    }
  }

  // Group observed indices per species (0-based sp id)
  std::vector<std::vector<int64_t>> sp_obs_idx(static_cast<size_t>(n_species));
  for (int64_t i = 0; i < N_obs; ++i) {
    int s = obs_sp[static_cast<R_xlen_t>(i)] - 1;
    if (s < 0 || s >= n_species) stop("Invalid species index in obs_sp.");
    sp_obs_idx[static_cast<size_t>(s)].push_back(i);
  }
  std::vector<int> sp_n(static_cast<size_t>(n_species), 0);
  int64_t N_tot = 0;
  for (int s = 0; s < n_species; ++s) {
    sp_n[static_cast<size_t>(s)] = static_cast<int>(sp_obs_idx[static_cast<size_t>(s)].size());
    if (sp_n[static_cast<size_t>(s)] < 4) {
      stop("Each species requires at least 4 occurrences for fauxcurrence simulation.");
    }
    if (dedup_cells && sp_n[static_cast<size_t>(s)] > N_pool) {
      stop("Candidate pool has fewer valid cells than required occurrences for a species.");
    }
    N_tot += sp_n[static_cast<size_t>(s)];
  }

  const double* ox = REAL(obs_x);
  const double* oy = REAL(obs_y);
  const double* px = REAL(pool_x);
  const double* py = REAL(pool_y);

  // Precompute cos(lat * deg2rad) for all pool cells ONCE outside OpenMP (bit-identical to haversine_m!)
  std::vector<double> pool_cos_lat;
  if (is_lonlat) {
    pool_cos_lat.resize(static_cast<size_t>(N_pool));
    for (int64_t c = 0; c < N_pool; ++c) {
      pool_cos_lat[static_cast<size_t>(c)] = std::cos(py[c] * kDegToRad);
    }
  }

  const bool use_quantile = (variant_code == 1);
  const double alpha = (variant_code == 0) ? 1.0 : 0.5;
  const double log_scale = (variant_code == 0) ? (1.0 / std::log(10.0)) : 1.0;
  const bool has_overflow = true;

  // 1. Build observed intra-species distributions
  std::vector<DistHist> intra_hist(static_cast<size_t>(n_species));
  std::vector<std::vector<double>> intra_obs_sorted(static_cast<size_t>(n_species));
  std::vector<double> intra_span(static_cast<size_t>(n_species), 1.0);
  std::vector<double> intra_med_dist(static_cast<size_t>(n_species), 1.0);

  for (int s = 0; s < n_species; ++s) {
    const auto& idx = sp_obs_idx[static_cast<size_t>(s)];
    const size_t ns = idx.size();
    std::vector<double> dists;
    dists.reserve(ns * (ns - 1) / 2);
    for (size_t a = 0; a < ns; ++a) {
      for (size_t b = a + 1; b < ns; ++b) {
        dists.push_back(pair_dist_m(ox[idx[a]], oy[idx[a]], ox[idx[b]], oy[idx[b]],
                                    is_lonlat, earth_radius_m));
      }
    }
    intra_hist[static_cast<size_t>(s)] =
        build_hist(dists, n_bins, use_quantile, alpha, log_scale, div_code == 1 ? 1 : 0,
                   has_overflow, is_lonlat, earth_radius_m);
    std::sort(dists.begin(), dists.end());
    intra_span[static_cast<size_t>(s)] = std::max(1e-6, dists.back() - dists.front());
    intra_med_dist[static_cast<size_t>(s)] = dists[dists.size() / 2];
    if (div_code == 2) intra_obs_sorted[static_cast<size_t>(s)] = std::move(dists);
  }

  // 2. Build observed inter-species distributions (mode 1 = per-species focal-vs-het, mode 2 = per-pair)
  int n_inter = 0;
  std::vector<std::pair<int, int>> pair_list;
  if (n_species >= 2 && mode_code == 1) {
    n_inter = n_species;
  } else if (n_species >= 2 && mode_code == 2) {
    for (int s = 0; s < n_species; ++s) {
      for (int t = s + 1; t < n_species; ++t) pair_list.emplace_back(s, t);
    }
    n_inter = static_cast<int>(pair_list.size());
  }

  std::vector<DistHist> inter_hist(static_cast<size_t>(n_inter));
  std::vector<std::vector<double>> inter_obs_sorted(static_cast<size_t>(n_inter));
  std::vector<double> inter_span(static_cast<size_t>(n_inter), 1.0);

  if (n_inter > 0) {
    if (mode_code == 1) {
      // Osborne et al. (2022) Inter: one distribution per species s to all heterospecific points
      for (int s = 0; s < n_species; ++s) {
        const auto& idx_s = sp_obs_idx[static_cast<size_t>(s)];
        std::vector<double> dists;
        for (int t = 0; t < n_species; ++t) {
          if (t == s) continue;
          const auto& idx_t = sp_obs_idx[static_cast<size_t>(t)];
          for (int64_t a : idx_s) {
            for (int64_t b : idx_t) {
              dists.push_back(pair_dist_m(ox[a], oy[a], ox[b], oy[b], is_lonlat, earth_radius_m));
            }
          }
        }
        inter_hist[static_cast<size_t>(s)] =
            build_hist(dists, n_bins, use_quantile, alpha, log_scale, div_code == 1 ? 1 : 0,
                       has_overflow, is_lonlat, earth_radius_m);
        std::sort(dists.begin(), dists.end());
        inter_span[static_cast<size_t>(s)] = std::max(1e-6, dists.back() - dists.front());
        if (div_code == 2) inter_obs_sorted[static_cast<size_t>(s)] = std::move(dists);
      }
    } else {
      // Inter-sep: one distribution per unordered pair (s < t)
      for (int k = 0; k < n_inter; ++k) {
        const auto& idx_s = sp_obs_idx[static_cast<size_t>(pair_list[static_cast<size_t>(k)].first)];
        const auto& idx_t = sp_obs_idx[static_cast<size_t>(pair_list[static_cast<size_t>(k)].second)];
        std::vector<double> dists;
        dists.reserve(idx_s.size() * idx_t.size());
        for (int64_t a : idx_s) {
          for (int64_t b : idx_t) {
            dists.push_back(pair_dist_m(ox[a], oy[a], ox[b], oy[b], is_lonlat, earth_radius_m));
          }
        }
        inter_hist[static_cast<size_t>(k)] =
            build_hist(dists, n_bins, use_quantile, alpha, log_scale, div_code == 1 ? 1 : 0,
                       has_overflow, is_lonlat, earth_radius_m);
        std::sort(dists.begin(), dists.end());
        inter_span[static_cast<size_t>(k)] = std::max(1e-6, dists.back() - dists.front());
        if (div_code == 2) inter_obs_sorted[static_cast<size_t>(k)] = std::move(dists);
      }
    }
  }

  // Pair index lookup table for mode_code == 2
  std::vector<int> pair_lookup(static_cast<size_t>(n_species) * static_cast<size_t>(n_species), -1);
  if (mode_code == 2) {
    for (int k = 0; k < n_inter; ++k) {
      int s = pair_list[static_cast<size_t>(k)].first;
      int t = pair_list[static_cast<size_t>(k)].second;
      pair_lookup[static_cast<size_t>(s) * static_cast<size_t>(n_species) + static_cast<size_t>(t)] = k;
      pair_lookup[static_cast<size_t>(t) * static_cast<size_t>(n_species) + static_cast<size_t>(s)] = k;
    }
  }

  // Flattened species point layout [0 .. N_tot - 1]
  std::vector<int> pt_sp(static_cast<size_t>(N_tot), 0);
  std::vector<int> sp_offset(static_cast<size_t>(n_species), 0);
  {
    int cur = 0;
    for (int s = 0; s < n_species; ++s) {
      sp_offset[static_cast<size_t>(s)] = cur;
      for (int j = 0; j < sp_n[static_cast<size_t>(s)]; ++j) {
        pt_sp[static_cast<size_t>(cur++)] = s;
      }
    }
  }

  const double w_intra = (n_inter > 0) ? (1.0 / (1.0 + inter_weight)) : 1.0;
  const double w_inter = (n_inter > 0) ? (inter_weight / (1.0 + inter_weight)) : 0.0;

  // Output storage (strictly plain C++ STL containers inside OpenMP; zero worker Rcpp writes!)
  if (N_tot > 0 && static_cast<size_t>(n_rep) > std::numeric_limits<size_t>::max() / static_cast<size_t>(N_tot)) {
    stop("Requested fauxcurrence output buffer exceeds addressable memory.");
  }
  if (N_tot > 45000) {
    stop("Total occurrence count (%lld) exceeds quadratic pairwise distance workspace limit for fauxcurrence.",
         static_cast<long long>(N_tot));
  }
  if (dedup_cells && static_cast<size_t>(n_species) > std::numeric_limits<size_t>::max() / static_cast<size_t>(N_pool)) {
    stop("Deduplication occupancy table size exceeds addressable memory.");
  }
  std::vector<int> out_pool_idx(static_cast<size_t>(n_rep) * static_cast<size_t>(N_tot), 0);
  std::vector<double> out_kl_init(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> out_kl_final(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> out_intra_loss(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<double> out_inter_loss(static_cast<size_t>(n_rep), NA_REAL);
  std::vector<int> out_n_iter(static_cast<size_t>(n_rep), 0);
  std::vector<int> out_stopped_by(static_cast<size_t>(n_rep), 0); // 0=max_iter, 1=patience, 2=kl_tol, 3=zero_init
  std::vector<int> worker_err(static_cast<size_t>(n_rep), 0); // 0=ok, 1=bad_alloc, 2=other

#ifdef _OPENMP
  const int nt = n_rep == 1 ? 1 : std::max(1, n_threads);
#else
  (void)n_threads;
#endif

  // Local proposal radius for rare_endemic variant
  const double local_step_scale = (n_species > 0) ? intra_med_dist[0] : 1000.0;
  const bool use_hash = variant_code == 1 && spatial_hash;
  const bool use_local_mix = variant_code == 1 && (spatial_hash || N_pool > 50);
  LocalPoolIndex local_index;
  if (use_hash) local_index.build(px, py, N_pool, is_lonlat, earth_radius_m, local_step_scale);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
#endif
  for (int rep = 0; rep < n_rep; ++rep) {
    try {
      const uint64_t rseed = mix_tuple_seed(static_cast<uint64_t>(seed),
                                            0xFA0CULL,
                                            static_cast<uint64_t>(rep + 1),
                                            static_cast<uint64_t>(variant_code));
      Xoshiro256 rng(rseed);

      // Fast pair distance helper (bit-identical to pair_dist_m using precomputed cos_lat!)
      auto exact_pool_dist = [&](int64_t c1, int64_t c2) noexcept -> double {
        if (is_lonlat) {
          const double a = haversine_a_precos(px[c1], py[c1], pool_cos_lat[static_cast<size_t>(c1)],
                                              px[c2], py[c2], pool_cos_lat[static_cast<size_t>(c2)]);
          return 2.0 * earth_radius_m * std::asin(std::sqrt(a));
        }
        return std::hypot(px[c2] - px[c1], py[c2] - py[c1]);
      };

      // Current pool cell assignment per point [0..N_pool-1]
      std::vector<int64_t> cur_cell(static_cast<size_t>(N_tot), 0);
      std::vector<uint8_t> sp_occ;
      if (dedup_cells) {
        sp_occ.assign(static_cast<size_t>(n_species) * static_cast<size_t>(N_pool), 0U);
      }

      // Initialize randomly from valid pool
      for (int s = 0; s < n_species; ++s) {
        const int off = sp_offset[static_cast<size_t>(s)];
        const int ns = sp_n[static_cast<size_t>(s)];
        if (dedup_cells) {
          for (int j = 0; j < ns; ++j) {
            for (;;) {
              int64_t cand = static_cast<int64_t>(rng.next_below(static_cast<uint64_t>(N_pool)));
              size_t slot = static_cast<size_t>(s) * static_cast<size_t>(N_pool) + static_cast<size_t>(cand);
              if (!sp_occ[slot]) {
                sp_occ[slot] = 1U;
                cur_cell[static_cast<size_t>(off + j)] = cand;
                break;
              }
            }
          }
        } else {
          for (int j = 0; j < ns; ++j) {
            cur_cell[static_cast<size_t>(off + j)] =
                static_cast<int64_t>(rng.next_below(static_cast<uint64_t>(N_pool)));
          }
        }
      }

      const bool hist_mode = (div_code != 2);
      std::vector<int> pair_bin_intra;
      std::vector<int> pair_bin_inter1;
      std::vector<int> pair_bin_inter2;
      std::vector<double> pair_dist_mat;

      if (hist_mode) {
        pair_bin_intra.assign(static_cast<size_t>(N_tot) * static_cast<size_t>(N_tot), -1);
        if (n_inter > 0) {
          pair_bin_inter1.assign(static_cast<size_t>(N_tot) * static_cast<size_t>(N_tot), -1);
          if (mode_code == 1) {
            pair_bin_inter2.assign(static_cast<size_t>(N_tot) * static_cast<size_t>(N_tot), -1);
          }
        }
      } else {
        pair_dist_mat.assign(static_cast<size_t>(N_tot) * static_cast<size_t>(N_tot), 0.0);
      }

      std::vector<std::vector<int64_t>> sim_intra_cnt(static_cast<size_t>(n_species));
      std::vector<int64_t> sim_intra_tot(static_cast<size_t>(n_species), 0);
      for (int s = 0; s < n_species; ++s) {
        sim_intra_cnt[static_cast<size_t>(s)].assign(static_cast<size_t>(intra_hist[static_cast<size_t>(s)].n_bins), 0);
      }
      std::vector<std::vector<int64_t>> sim_inter_cnt(static_cast<size_t>(n_inter));
      std::vector<int64_t> sim_inter_tot(static_cast<size_t>(n_inter), 0);
      for (int k = 0; k < n_inter; ++k) {
        sim_inter_cnt[static_cast<size_t>(k)].assign(static_cast<size_t>(inter_hist[static_cast<size_t>(k)].n_bins), 0);
      }

      // Populate initial distances / histogram counts
      for (int64_t i = 0; i < N_tot; ++i) {
        const int si = pt_sp[static_cast<size_t>(i)];
        const int64_t ci = cur_cell[static_cast<size_t>(i)];
        for (int64_t j = i + 1; j < N_tot; ++j) {
          const int sj = pt_sp[static_cast<size_t>(j)];
          const int64_t cj = cur_cell[static_cast<size_t>(j)];
          if (!hist_mode) {
            const double d = exact_pool_dist(ci, cj);
            pair_dist_mat[static_cast<size_t>(i) * static_cast<size_t>(N_tot) + static_cast<size_t>(j)] = d;
            pair_dist_mat[static_cast<size_t>(j) * static_cast<size_t>(N_tot) + static_cast<size_t>(i)] = d;
          } else {
            double mv = 0.0;
            bool mv_valid = false;
            double cached_exact_d = -1.0;
            if (is_lonlat) {
              mv = haversine_a_precos(px[ci], py[ci], pool_cos_lat[static_cast<size_t>(ci)],
                                      px[cj], py[cj], pool_cos_lat[static_cast<size_t>(cj)]);
              mv_valid = (mv <= 0.999);
            } else {
              const double dx = px[cj] - px[ci];
              const double dy = py[cj] - py[ci];
              mv = dx * dx + dy * dy;
              mv_valid = std::isfinite(mv) &&
                         ((dx == 0.0 && dy == 0.0) || (mv >= 1e-290 && mv <= 1e290));
            }
            auto lazy_exact = [&]() noexcept -> double {
              if (cached_exact_d < 0.0) {
                cached_exact_d = is_lonlat
                    ? (2.0 * earth_radius_m * std::asin(std::sqrt(mv)))
                    : std::hypot(px[cj] - px[ci], py[cj] - py[ci]);
              }
              return cached_exact_d;
            };

            if (si == sj) {
              int b = intra_hist[static_cast<size_t>(si)].bin_of_fast(mv, mv_valid, lazy_exact);
              pair_bin_intra[static_cast<size_t>(i) * static_cast<size_t>(N_tot) + static_cast<size_t>(j)] = b;
              pair_bin_intra[static_cast<size_t>(j) * static_cast<size_t>(N_tot) + static_cast<size_t>(i)] = b;
              sim_intra_cnt[static_cast<size_t>(si)][static_cast<size_t>(b)] += 1;
              sim_intra_tot[static_cast<size_t>(si)] += 1;
            } else if (n_inter > 0) {
              if (mode_code == 1) {
                int b1 = inter_hist[static_cast<size_t>(si)].bin_of_fast(mv, mv_valid, lazy_exact);
                int b2 = inter_hist[static_cast<size_t>(sj)].bin_of_fast(mv, mv_valid, lazy_exact);
                pair_bin_inter1[static_cast<size_t>(i) * static_cast<size_t>(N_tot) + static_cast<size_t>(j)] = b1;
                pair_bin_inter1[static_cast<size_t>(j) * static_cast<size_t>(N_tot) + static_cast<size_t>(i)] = b2;
                pair_bin_inter2[static_cast<size_t>(i) * static_cast<size_t>(N_tot) + static_cast<size_t>(j)] = b2;
                pair_bin_inter2[static_cast<size_t>(j) * static_cast<size_t>(N_tot) + static_cast<size_t>(i)] = b1;
                sim_inter_cnt[static_cast<size_t>(si)][static_cast<size_t>(b1)] += 1;
                sim_inter_tot[static_cast<size_t>(si)] += 1;
                sim_inter_cnt[static_cast<size_t>(sj)][static_cast<size_t>(b2)] += 1;
                sim_inter_tot[static_cast<size_t>(sj)] += 1;
              } else {
                int k = pair_lookup[static_cast<size_t>(si) * static_cast<size_t>(n_species) + static_cast<size_t>(sj)];
                int b = inter_hist[static_cast<size_t>(k)].bin_of_fast(mv, mv_valid, lazy_exact);
                pair_bin_inter1[static_cast<size_t>(i) * static_cast<size_t>(N_tot) + static_cast<size_t>(j)] = b;
                pair_bin_inter1[static_cast<size_t>(j) * static_cast<size_t>(N_tot) + static_cast<size_t>(i)] = b;
                sim_inter_cnt[static_cast<size_t>(k)][static_cast<size_t>(b)] += 1;
                sim_inter_tot[static_cast<size_t>(k)] += 1;
              }
            }
          }
        }
      }

      std::vector<double> cur_intra_sc(static_cast<size_t>(n_species), 0.0);
      std::vector<double> cur_inter_sc(static_cast<size_t>(n_inter), 0.0);

      // Maintained sorted distance multisets for exact incremental Wasserstein-1 (A08)
      std::vector<std::vector<double>> cur_intra_sorted;
      std::vector<std::vector<double>> cur_inter_sorted;

      auto rebuild_intra_sorted = [&](int s, std::vector<double>& out_v) {
        const int off = sp_offset[static_cast<size_t>(s)];
        const int ns = sp_n[static_cast<size_t>(s)];
        out_v.clear();
        out_v.reserve(static_cast<size_t>(ns) * static_cast<size_t>(ns - 1) / 2);
        for (int a = 0; a < ns; ++a) {
          for (int b = a + 1; b < ns; ++b) {
            out_v.push_back(pair_dist_mat[static_cast<size_t>(off + a) * static_cast<size_t>(N_tot) +
                                          static_cast<size_t>(off + b)]);
          }
        }
        std::sort(out_v.begin(), out_v.end());
      };

      auto rebuild_inter_sorted = [&](int k, std::vector<double>& out_v) {
        out_v.clear();
        if (mode_code == 1) {
          const int s = k;
          const int off_s = sp_offset[static_cast<size_t>(s)];
          const int ns = sp_n[static_cast<size_t>(s)];
          for (int t = 0; t < n_species; ++t) {
            if (t == s) continue;
            const int off_t = sp_offset[static_cast<size_t>(t)];
            const int nt_s = sp_n[static_cast<size_t>(t)];
            for (int a = 0; a < ns; ++a) {
              for (int b = 0; b < nt_s; ++b) {
                out_v.push_back(pair_dist_mat[static_cast<size_t>(off_s + a) * static_cast<size_t>(N_tot) +
                                              static_cast<size_t>(off_t + b)]);
              }
            }
          }
        } else {
          const int s = pair_list[static_cast<size_t>(k)].first;
          const int t = pair_list[static_cast<size_t>(k)].second;
          const int off_s = sp_offset[static_cast<size_t>(s)];
          const int off_t = sp_offset[static_cast<size_t>(t)];
          out_v.reserve(static_cast<size_t>(sp_n[static_cast<size_t>(s)]) *
                        static_cast<size_t>(sp_n[static_cast<size_t>(t)]));
          for (int a = 0; a < sp_n[static_cast<size_t>(s)]; ++a) {
            for (int b = 0; b < sp_n[static_cast<size_t>(t)]; ++b) {
              out_v.push_back(pair_dist_mat[static_cast<size_t>(off_s + a) * static_cast<size_t>(N_tot) +
                                            static_cast<size_t>(off_t + b)]);
            }
          }
        }
        std::sort(out_v.begin(), out_v.end());
      };

      double cur_in = 0.0, cur_ex = 0.0;
      if (hist_mode) {
        double s_in = 0.0;
        for (int s = 0; s < n_species; ++s) {
          cur_intra_sc[static_cast<size_t>(s)] =
              intra_hist[static_cast<size_t>(s)].score(sim_intra_cnt[static_cast<size_t>(s)],
                                                       sim_intra_tot[static_cast<size_t>(s)]);
          s_in += cur_intra_sc[static_cast<size_t>(s)];
        }
        cur_in = s_in / static_cast<double>(n_species);
        if (n_inter > 0) {
          double s_ex = 0.0;
          for (int k = 0; k < n_inter; ++k) {
            cur_inter_sc[static_cast<size_t>(k)] =
                inter_hist[static_cast<size_t>(k)].score(sim_inter_cnt[static_cast<size_t>(k)],
                                                         sim_inter_tot[static_cast<size_t>(k)]);
            s_ex += cur_inter_sc[static_cast<size_t>(k)];
          }
          cur_ex = s_ex / static_cast<double>(n_inter);
        }
      } else {
        cur_intra_sorted.resize(static_cast<size_t>(n_species));
        double s_in = 0.0;
        for (int s = 0; s < n_species; ++s) {
          rebuild_intra_sorted(s, cur_intra_sorted[static_cast<size_t>(s)]);
          cur_intra_sc[static_cast<size_t>(s)] =
              wasserstein_1d_sorted(intra_obs_sorted[static_cast<size_t>(s)],
                                    cur_intra_sorted[static_cast<size_t>(s)],
                                    intra_span[static_cast<size_t>(s)]);
          s_in += cur_intra_sc[static_cast<size_t>(s)];
        }
        cur_in = s_in / static_cast<double>(n_species);
        if (n_inter > 0) {
          cur_inter_sorted.resize(static_cast<size_t>(n_inter));
          double s_ex = 0.0;
          for (int k = 0; k < n_inter; ++k) {
            rebuild_inter_sorted(k, cur_inter_sorted[static_cast<size_t>(k)]);
            cur_inter_sc[static_cast<size_t>(k)] =
                wasserstein_1d_sorted(inter_obs_sorted[static_cast<size_t>(k)],
                                      cur_inter_sorted[static_cast<size_t>(k)],
                                      inter_span[static_cast<size_t>(k)]);
            s_ex += cur_inter_sc[static_cast<size_t>(k)];
          }
          cur_ex = s_ex / static_cast<double>(n_inter);
        }
      }
      double cur_loss = w_intra * cur_in + w_inter * cur_ex;
      const double init_loss = cur_loss;

      double best_loss = cur_loss;
      double best_in = cur_in;
      double best_ex = cur_ex;
      std::vector<int64_t> best_cell = cur_cell;

      int no_improve = 0;
      int iter_done = 0;
      int stop_code = 0;

      if (cur_loss <= std::max(0.0, kl_tol) && cur_loss <= 1e-15) {
        stop_code = 3; // zero_init
      } else if (cur_loss <= kl_tol && kl_tol > 0.0) {
        stop_code = 2; // kl_tol
      } else {
        // Reusable scratch vectors for O(N_tot) incremental histogram / W1 updates
        std::vector<int> cand_bin_in(static_cast<size_t>(N_tot), -1);
        std::vector<int> cand_bin_ex1(static_cast<size_t>(N_tot), -1);
        std::vector<int> cand_bin_ex2(static_cast<size_t>(N_tot), -1);
        std::vector<double> old_row_dist(static_cast<size_t>(N_tot), 0.0);
        std::vector<double> new_row_dist(static_cast<size_t>(N_tot), 0.0);
        std::vector<double> w1_rem, w1_add, w1_kept, prop_intra_sorted;
        std::vector<std::vector<double>> prop_inter_sorted(hist_mode ? 0U : static_cast<size_t>(n_inter));
        std::vector<double> prop_inter_sc(hist_mode ? 0U : static_cast<size_t>(n_inter), 0.0);
        std::vector<int> affected_inter;
        std::vector<std::int64_t> local_cells;
        if (!hist_mode) affected_inter.reserve(static_cast<size_t>(n_inter));

        const double T0 = std::max(1e-4, 0.05 * init_loss);

        for (int it = 1; it <= max_iter; ++it) {
          iter_done = it;
          const int64_t pt = static_cast<int64_t>(rng.next_below(static_cast<uint64_t>(N_tot)));
          const int sp = pt_sp[static_cast<size_t>(pt)];
          const int64_t old_c = cur_cell[static_cast<size_t>(pt)];

          // Propose candidate cell
          int64_t cand_c = old_c;
          const bool try_local = use_local_mix && (rng.next_u01() < 0.5);
          int tries = 0;
          for (; tries < 16; ++tries) {
            if (try_local && use_hash) {
              const double step = intra_med_dist[static_cast<std::size_t>(sp)];
              const double target = std::fabs(rng.next_normal()) * 0.5 * step;
              const double radius = std::max(step, 2.0 * target);
              local_cells.clear();
              local_index.visit(px[old_c], py[old_c], radius, [&](std::int64_t candidate) {
                if (candidate == old_c ||
                    (dedup_cells && sp_occ[static_cast<size_t>(sp) * static_cast<size_t>(N_pool) +
                                           static_cast<size_t>(candidate)])) return;
                if (exact_pool_dist(old_c, candidate) <= radius) local_cells.push_back(candidate);
              });
              if (local_cells.empty()) {
                cand_c = old_c;
                break;
              }
              double best_error = std::numeric_limits<double>::infinity();
              for (int probe = 0; probe < 6; ++probe) {
                const auto candidate = local_cells[rng.next_below(local_cells.size())];
                const double error = std::fabs(exact_pool_dist(old_c, candidate) - target);
                if (error < best_error) {
                  best_error = error;
                  cand_c = candidate;
                }
              }
            } else if (try_local) {
              int64_t best_probe = static_cast<int64_t>(rng.next_below(static_cast<uint64_t>(N_pool)));
              double best_d = std::numeric_limits<double>::infinity();
              const double target_r = std::fabs(rng.next_normal()) * 0.5 * local_step_scale;
              for (int pr = 0; pr < 6; ++pr) {
                int64_t c_pr = static_cast<int64_t>(rng.next_below(static_cast<uint64_t>(N_pool)));
                if (c_pr == old_c) continue;
                if (dedup_cells && sp_occ[static_cast<size_t>(sp) * static_cast<size_t>(N_pool) +
                                          static_cast<size_t>(c_pr)]) continue;
                double dd = std::fabs(exact_pool_dist(old_c, c_pr) - target_r);
                if (dd < best_d) { best_d = dd; best_probe = c_pr; }
              }
              cand_c = best_probe;
            } else {
              cand_c = static_cast<int64_t>(rng.next_below(static_cast<uint64_t>(N_pool)));
            }
            if (cand_c == old_c) continue;
            if (dedup_cells && sp_occ[static_cast<size_t>(sp) * static_cast<size_t>(N_pool) +
                                      static_cast<size_t>(cand_c)]) continue;
            break;
          }
          if (cand_c == old_c ||
              (dedup_cells && sp_occ[static_cast<size_t>(sp) * static_cast<size_t>(N_pool) +
                                     static_cast<size_t>(cand_c)])) {
            ++no_improve;
            if (no_improve >= patience) { stop_code = 1; break; }
            continue;
          }

          double prop_in = cur_in;
          double prop_ex = cur_ex;
          double prop_loss = cur_loss;

          if (hist_mode) {
            // O(N_tot) incremental histogram update using Haversine a-space / planar d^2 + 64*eps guard!
            const double cx = px[cand_c];
            const double cy = py[cand_c];
            const double cos_cy = is_lonlat ? pool_cos_lat[static_cast<size_t>(cand_c)] : 0.0;
            const size_t row_base = static_cast<size_t>(pt) * static_cast<size_t>(N_tot);

            for (int64_t j = 0; j < N_tot; ++j) {
              if (j == pt) continue;
              const int sj = pt_sp[static_cast<size_t>(j)];
              const int64_t cj = cur_cell[static_cast<size_t>(j)];
              double mv = 0.0;
              bool mv_valid = false;
              double cached_exact_d = -1.0;
              if (is_lonlat) {
                mv = haversine_a_precos(cx, cy, cos_cy,
                                        px[cj], py[cj], pool_cos_lat[static_cast<size_t>(cj)]);
                mv_valid = (mv <= 0.999);
              } else {
                const double dx = px[cj] - cx;
                const double dy = py[cj] - cy;
                mv = dx * dx + dy * dy;
                mv_valid = std::isfinite(mv) &&
                           ((dx == 0.0 && dy == 0.0) || (mv >= 1e-290 && mv <= 1e290));
              }
              auto lazy_exact = [&]() noexcept -> double {
                if (cached_exact_d < 0.0) {
                  cached_exact_d = is_lonlat
                      ? (2.0 * earth_radius_m * std::asin(std::sqrt(mv)))
                      : std::hypot(px[cj] - cx, py[cj] - cy);
                }
                return cached_exact_d;
              };

              if (sj == sp) {
                int ob = pair_bin_intra[row_base + static_cast<size_t>(j)];
                int nb = intra_hist[static_cast<size_t>(sp)].bin_of_fast(mv, mv_valid, lazy_exact);
                cand_bin_in[static_cast<size_t>(j)] = nb;
                if (nb != ob) {
                  sim_intra_cnt[static_cast<size_t>(sp)][static_cast<size_t>(ob)] -= 1;
                  sim_intra_cnt[static_cast<size_t>(sp)][static_cast<size_t>(nb)] += 1;
                }
              } else if (n_inter > 0) {
                if (mode_code == 1) {
                  int ob1 = pair_bin_inter1[row_base + static_cast<size_t>(j)];
                  int ob2 = pair_bin_inter2[row_base + static_cast<size_t>(j)];
                  int nb1 = inter_hist[static_cast<size_t>(sp)].bin_of_fast(mv, mv_valid, lazy_exact);
                  int nb2 = inter_hist[static_cast<size_t>(sj)].bin_of_fast(mv, mv_valid, lazy_exact);
                  cand_bin_ex1[static_cast<size_t>(j)] = nb1;
                  cand_bin_ex2[static_cast<size_t>(j)] = nb2;
                  if (nb1 != ob1) {
                    sim_inter_cnt[static_cast<size_t>(sp)][static_cast<size_t>(ob1)] -= 1;
                    sim_inter_cnt[static_cast<size_t>(sp)][static_cast<size_t>(nb1)] += 1;
                  }
                  if (nb2 != ob2) {
                    sim_inter_cnt[static_cast<size_t>(sj)][static_cast<size_t>(ob2)] -= 1;
                    sim_inter_cnt[static_cast<size_t>(sj)][static_cast<size_t>(nb2)] += 1;
                  }
                } else {
                  int k = pair_lookup[static_cast<size_t>(sp) * static_cast<size_t>(n_species) + static_cast<size_t>(sj)];
                  int ob = pair_bin_inter1[row_base + static_cast<size_t>(j)];
                  int nb = inter_hist[static_cast<size_t>(k)].bin_of_fast(mv, mv_valid, lazy_exact);
                  cand_bin_ex1[static_cast<size_t>(j)] = nb;
                  if (nb != ob) {
                    sim_inter_cnt[static_cast<size_t>(k)][static_cast<size_t>(ob)] -= 1;
                    sim_inter_cnt[static_cast<size_t>(k)][static_cast<size_t>(nb)] += 1;
                  }
                }
              }
            }

            // Recompute only affected component scores via precomputed KL/JSD LUT
            const double new_sp_in =
                intra_hist[static_cast<size_t>(sp)].score(sim_intra_cnt[static_cast<size_t>(sp)],
                                                          sim_intra_tot[static_cast<size_t>(sp)]);
            prop_in = cur_in + (new_sp_in - cur_intra_sc[static_cast<size_t>(sp)]) / static_cast<double>(n_species);
            if (n_inter > 0) {
              double ex_delta = 0.0;
              if (mode_code == 1) {
                for (int k = 0; k < n_species; ++k) {
                  double sc = inter_hist[static_cast<size_t>(k)].score(sim_inter_cnt[static_cast<size_t>(k)],
                                                                       sim_inter_tot[static_cast<size_t>(k)]);
                  ex_delta += (sc - cur_inter_sc[static_cast<size_t>(k)]);
                }
              } else {
                for (int t = 0; t < n_species; ++t) {
                  if (t == sp) continue;
                  int k = pair_lookup[static_cast<size_t>(sp) * static_cast<size_t>(n_species) + static_cast<size_t>(t)];
                  double sc = inter_hist[static_cast<size_t>(k)].score(sim_inter_cnt[static_cast<size_t>(k)],
                                                                       sim_inter_tot[static_cast<size_t>(k)]);
                  ex_delta += (sc - cur_inter_sc[static_cast<size_t>(k)]);
                }
              }
              prop_ex = cur_ex + ex_delta / static_cast<double>(n_inter);
            }
            prop_loss = w_intra * prop_in + w_inter * prop_ex;

            bool accept = false;
            if (prop_loss < cur_loss - 1e-15) {
              accept = true;
            } else if (opt_code == 1) {
              double temp = T0 * std::pow(0.01, static_cast<double>(it) / static_cast<double>(max_iter));
              if (temp > 1e-12 && rng.next_u01() < std::exp(-(prop_loss - cur_loss) / temp)) {
                accept = true;
              }
            }

            if (accept) {
              if (dedup_cells) {
                sp_occ[static_cast<size_t>(sp) * static_cast<size_t>(N_pool) + static_cast<size_t>(old_c)] = 0U;
                sp_occ[static_cast<size_t>(sp) * static_cast<size_t>(N_pool) + static_cast<size_t>(cand_c)] = 1U;
              }
              cur_cell[static_cast<size_t>(pt)] = cand_c;
              cur_intra_sc[static_cast<size_t>(sp)] = new_sp_in;
              for (int64_t j = 0; j < N_tot; ++j) {
                if (j == pt) continue;
                const int sj = pt_sp[static_cast<size_t>(j)];
                const size_t j_base = static_cast<size_t>(j) * static_cast<size_t>(N_tot);
                if (sj == sp) {
                  int nb = cand_bin_in[static_cast<size_t>(j)];
                  pair_bin_intra[row_base + static_cast<size_t>(j)] = nb;
                  pair_bin_intra[j_base + static_cast<size_t>(pt)] = nb;
                } else if (n_inter > 0) {
                  if (mode_code == 1) {
                    int nb1 = cand_bin_ex1[static_cast<size_t>(j)];
                    int nb2 = cand_bin_ex2[static_cast<size_t>(j)];
                    pair_bin_inter1[row_base + static_cast<size_t>(j)] = nb1;
                    pair_bin_inter2[row_base + static_cast<size_t>(j)] = nb2;
                    pair_bin_inter1[j_base + static_cast<size_t>(pt)] = nb2;
                    pair_bin_inter2[j_base + static_cast<size_t>(pt)] = nb1;
                  } else {
                    int nb = cand_bin_ex1[static_cast<size_t>(j)];
                    pair_bin_inter1[row_base + static_cast<size_t>(j)] = nb;
                    pair_bin_inter1[j_base + static_cast<size_t>(pt)] = nb;
                  }
                }
              }
              if (n_inter > 0) {
                if (mode_code == 1) {
                  for (int k = 0; k < n_species; ++k) {
                    cur_inter_sc[static_cast<size_t>(k)] =
                        inter_hist[static_cast<size_t>(k)].score(sim_inter_cnt[static_cast<size_t>(k)],
                                                                 sim_inter_tot[static_cast<size_t>(k)]);
                  }
                } else {
                  for (int t = 0; t < n_species; ++t) {
                    if (t == sp) continue;
                    int k = pair_lookup[static_cast<size_t>(sp) * static_cast<size_t>(n_species) + static_cast<size_t>(t)];
                    cur_inter_sc[static_cast<size_t>(k)] =
                        inter_hist[static_cast<size_t>(k)].score(sim_inter_cnt[static_cast<size_t>(k)],
                                                                 sim_inter_tot[static_cast<size_t>(k)]);
                  }
                }
              }
              double sum_in = 0.0;
              for (int s2 = 0; s2 < n_species; ++s2) sum_in += cur_intra_sc[static_cast<size_t>(s2)];
              cur_in = sum_in / static_cast<double>(n_species);
              if (n_inter > 0) {
                double sum_ex = 0.0;
                for (int k2 = 0; k2 < n_inter; ++k2) sum_ex += cur_inter_sc[static_cast<size_t>(k2)];
                cur_ex = sum_ex / static_cast<double>(n_inter);
              } else {
                cur_ex = 0.0;
              }
              cur_loss = w_intra * cur_in + w_inter * cur_ex;
              if (cur_loss < best_loss - 1e-15) {
                best_loss = cur_loss;
                best_in = cur_in;
                best_ex = cur_ex;
                best_cell = cur_cell;
                no_improve = 0;
              } else {
                ++no_improve;
              }
            } else {
              // Roll back counts
              for (int64_t j = 0; j < N_tot; ++j) {
                if (j == pt) continue;
                const int sj = pt_sp[static_cast<size_t>(j)];
                if (sj == sp) {
                  int ob = pair_bin_intra[row_base + static_cast<size_t>(j)];
                  int nb = cand_bin_in[static_cast<size_t>(j)];
                  if (nb != ob) {
                    sim_intra_cnt[static_cast<size_t>(sp)][static_cast<size_t>(nb)] -= 1;
                    sim_intra_cnt[static_cast<size_t>(sp)][static_cast<size_t>(ob)] += 1;
                  }
                } else if (n_inter > 0) {
                  if (mode_code == 1) {
                    int ob1 = pair_bin_inter1[row_base + static_cast<size_t>(j)];
                    int ob2 = pair_bin_inter2[row_base + static_cast<size_t>(j)];
                    int nb1 = cand_bin_ex1[static_cast<size_t>(j)];
                    int nb2 = cand_bin_ex2[static_cast<size_t>(j)];
                    if (nb1 != ob1) {
                      sim_inter_cnt[static_cast<size_t>(sp)][static_cast<size_t>(nb1)] -= 1;
                      sim_inter_cnt[static_cast<size_t>(sp)][static_cast<size_t>(ob1)] += 1;
                    }
                    if (nb2 != ob2) {
                      sim_inter_cnt[static_cast<size_t>(sj)][static_cast<size_t>(nb2)] -= 1;
                      sim_inter_cnt[static_cast<size_t>(sj)][static_cast<size_t>(ob2)] += 1;
                    }
                  } else {
                    int k = pair_lookup[static_cast<size_t>(sp) * static_cast<size_t>(n_species) + static_cast<size_t>(sj)];
                    int ob = pair_bin_inter1[row_base + static_cast<size_t>(j)];
                    int nb = cand_bin_ex1[static_cast<size_t>(j)];
                    if (nb != ob) {
                      sim_inter_cnt[static_cast<size_t>(k)][static_cast<size_t>(nb)] -= 1;
                      sim_inter_cnt[static_cast<size_t>(k)][static_cast<size_t>(ob)] += 1;
                    }
                  }
                }
              }
              ++no_improve;
            }
          } else {
            // Exact incremental Wasserstein-1 update over ALL affected intra- & inter-species multisets!
            // Stages all candidate sorted arrays and scores without mutating live state; commits ONLY on acceptance.
            const size_t row_base = static_cast<size_t>(pt) * static_cast<size_t>(N_tot);
            for (int64_t j = 0; j < N_tot; ++j) {
              old_row_dist[static_cast<size_t>(j)] = pair_dist_mat[row_base + static_cast<size_t>(j)];
              if (j == pt) {
                new_row_dist[static_cast<size_t>(j)] = 0.0;
                continue;
              }
              new_row_dist[static_cast<size_t>(j)] = exact_pool_dist(cand_c, cur_cell[static_cast<size_t>(j)]);
            }

            // 1. Update affected intra-species multiset (species `sp` only)
            const int off_sp = sp_offset[static_cast<size_t>(sp)];
            const int n_sp = sp_n[static_cast<size_t>(sp)];
            w1_rem.clear();
            w1_add.clear();
            for (int a = 0; a < n_sp; ++a) {
              const int64_t j = static_cast<int64_t>(off_sp + a);
              if (j == pt) continue;
              w1_rem.push_back(old_row_dist[static_cast<size_t>(j)]);
              w1_add.push_back(new_row_dist[static_cast<size_t>(j)]);
            }
            if (!update_sorted_multiset(cur_intra_sorted[static_cast<size_t>(sp)],
                                        w1_rem, w1_add, w1_kept, prop_intra_sorted)) {
              // Defensive fallback (should never trigger on finite stored values)
              prop_intra_sorted.clear();
              for (int a = 0; a < n_sp; ++a) {
                const int64_t ia = static_cast<int64_t>(off_sp + a);
                for (int b = a + 1; b < n_sp; ++b) {
                  const int64_t ib = static_cast<int64_t>(off_sp + b);
                  const double d = (ia == pt) ? new_row_dist[static_cast<size_t>(ib)]
                                 : (ib == pt) ? new_row_dist[static_cast<size_t>(ia)]
                                 : pair_dist_mat[static_cast<size_t>(ia) * static_cast<size_t>(N_tot) + static_cast<size_t>(ib)];
                  prop_intra_sorted.push_back(d);
                }
              }
              std::sort(prop_intra_sorted.begin(), prop_intra_sorted.end());
            }
            const double prop_sp_in =
                wasserstein_1d_sorted(intra_obs_sorted[static_cast<size_t>(sp)],
                                      prop_intra_sorted, intra_span[static_cast<size_t>(sp)]);
            double sum_in = 0.0;
            for (int s2 = 0; s2 < n_species; ++s2) {
              sum_in += (s2 == sp) ? prop_sp_in : cur_intra_sc[static_cast<size_t>(s2)];
            }
            prop_in = sum_in / static_cast<double>(n_species);

            // 2. Update ALL affected inter-species multisets
            affected_inter.clear();
            if (n_inter > 0) {
              std::copy(cur_inter_sc.begin(), cur_inter_sc.end(), prop_inter_sc.begin());
              if (mode_code == 1) {
                // Focal species `sp` vs all heterospecific points
                w1_rem.clear();
                w1_add.clear();
                for (int64_t j = 0; j < N_tot; ++j) {
                  if (pt_sp[static_cast<size_t>(j)] == sp) continue;
                  w1_rem.push_back(old_row_dist[static_cast<size_t>(j)]);
                  w1_add.push_back(new_row_dist[static_cast<size_t>(j)]);
                }
                update_sorted_multiset(cur_inter_sorted[static_cast<size_t>(sp)],
                                       w1_rem, w1_add, w1_kept, prop_inter_sorted[static_cast<size_t>(sp)]);
                prop_inter_sc[static_cast<size_t>(sp)] =
                    wasserstein_1d_sorted(inter_obs_sorted[static_cast<size_t>(sp)],
                                          prop_inter_sorted[static_cast<size_t>(sp)],
                                          inter_span[static_cast<size_t>(sp)]);
                affected_inter.push_back(sp);

                // Every heterospecific species `t != sp` also has sp_n[t] distances to `pt` updated!
                for (int t = 0; t < n_species; ++t) {
                  if (t == sp) continue;
                  const int off_t = sp_offset[static_cast<size_t>(t)];
                  const int nt_s = sp_n[static_cast<size_t>(t)];
                  w1_rem.clear();
                  w1_add.clear();
                  for (int b = 0; b < nt_s; ++b) {
                    const int64_t j = static_cast<int64_t>(off_t + b);
                    w1_rem.push_back(old_row_dist[static_cast<size_t>(j)]);
                    w1_add.push_back(new_row_dist[static_cast<size_t>(j)]);
                  }
                  update_sorted_multiset(cur_inter_sorted[static_cast<size_t>(t)],
                                         w1_rem, w1_add, w1_kept, prop_inter_sorted[static_cast<size_t>(t)]);
                  prop_inter_sc[static_cast<size_t>(t)] =
                      wasserstein_1d_sorted(inter_obs_sorted[static_cast<size_t>(t)],
                                            prop_inter_sorted[static_cast<size_t>(t)],
                                            inter_span[static_cast<size_t>(t)]);
                  affected_inter.push_back(t);
                }
              } else {
                // mode_code == 2: only pairs (sp, t) for t != sp change; untouched pairs stay cached!
                for (int t = 0; t < n_species; ++t) {
                  if (t == sp) continue;
                  const int k = pair_lookup[static_cast<size_t>(sp) * static_cast<size_t>(n_species) + static_cast<size_t>(t)];
                  const int off_t = sp_offset[static_cast<size_t>(t)];
                  const int nt_s = sp_n[static_cast<size_t>(t)];
                  w1_rem.clear();
                  w1_add.clear();
                  for (int b = 0; b < nt_s; ++b) {
                    const int64_t j = static_cast<int64_t>(off_t + b);
                    w1_rem.push_back(old_row_dist[static_cast<size_t>(j)]);
                    w1_add.push_back(new_row_dist[static_cast<size_t>(j)]);
                  }
                  update_sorted_multiset(cur_inter_sorted[static_cast<size_t>(k)],
                                         w1_rem, w1_add, w1_kept, prop_inter_sorted[static_cast<size_t>(k)]);
                  prop_inter_sc[static_cast<size_t>(k)] =
                      wasserstein_1d_sorted(inter_obs_sorted[static_cast<size_t>(k)],
                                            prop_inter_sorted[static_cast<size_t>(k)],
                                            inter_span[static_cast<size_t>(k)]);
                  affected_inter.push_back(k);
                }
              }
              double sum_ex = 0.0;
              for (int k2 = 0; k2 < n_inter; ++k2) sum_ex += prop_inter_sc[static_cast<size_t>(k2)];
              prop_ex = sum_ex / static_cast<double>(n_inter);
            } else {
              prop_ex = 0.0;
            }

            prop_loss = w_intra * prop_in + w_inter * prop_ex;
            bool accept = (prop_loss < cur_loss - 1e-15);
            if (!accept && opt_code == 1) {
              double temp = T0 * std::pow(0.01, static_cast<double>(it) / static_cast<double>(max_iter));
              if (temp > 1e-12 && rng.next_u01() < std::exp(-(prop_loss - cur_loss) / temp)) accept = true;
            }
            if (accept) {
              if (dedup_cells) {
                sp_occ[static_cast<size_t>(sp) * static_cast<size_t>(N_pool) + static_cast<size_t>(old_c)] = 0U;
                sp_occ[static_cast<size_t>(sp) * static_cast<size_t>(N_pool) + static_cast<size_t>(cand_c)] = 1U;
              }
              cur_cell[static_cast<size_t>(pt)] = cand_c;
              for (int64_t j = 0; j < N_tot; ++j) {
                pair_dist_mat[row_base + static_cast<size_t>(j)] = new_row_dist[static_cast<size_t>(j)];
                pair_dist_mat[static_cast<size_t>(j) * static_cast<size_t>(N_tot) + static_cast<size_t>(pt)] =
                    new_row_dist[static_cast<size_t>(j)];
              }
              cur_intra_sc[static_cast<size_t>(sp)] = prop_sp_in;
              cur_intra_sorted[static_cast<size_t>(sp)].swap(prop_intra_sorted);
              for (int k : affected_inter) {
                cur_inter_sc[static_cast<size_t>(k)] = prop_inter_sc[static_cast<size_t>(k)];
                cur_inter_sorted[static_cast<size_t>(k)].swap(prop_inter_sorted[static_cast<size_t>(k)]);
              }
              cur_in = prop_in;
              cur_ex = prop_ex;
              cur_loss = prop_loss;
              if (cur_loss < best_loss - 1e-15) {
                best_loss = cur_loss;
                best_in = cur_in;
                best_ex = cur_ex;
                best_cell = cur_cell;
                no_improve = 0;
              } else {
                ++no_improve;
              }
            } else {
              ++no_improve;
            }
          }

          if (kl_tol > 0.0 && best_loss <= kl_tol) { stop_code = 2; break; }
          if (no_improve >= patience) { stop_code = 1; break; }
        }
      }

      // Store best state (1-based pool row indices for R) into native STL buffers
      const size_t rep_off = static_cast<size_t>(rep) * static_cast<size_t>(N_tot);
      for (int64_t i = 0; i < N_tot; ++i) {
        out_pool_idx[rep_off + static_cast<size_t>(i)] = static_cast<int>(best_cell[static_cast<size_t>(i)] + 1);
      }
      out_kl_init[static_cast<size_t>(rep)] = init_loss;
      out_kl_final[static_cast<size_t>(rep)] = best_loss;
      out_intra_loss[static_cast<size_t>(rep)] = best_in;
      out_inter_loss[static_cast<size_t>(rep)] = best_ex;
      out_n_iter[static_cast<size_t>(rep)] = iter_done;
      out_stopped_by[static_cast<size_t>(rep)] = stop_code;
    } catch (const std::bad_alloc&) {
      worker_err[static_cast<size_t>(rep)] = 1;
    } catch (...) {
      worker_err[static_cast<size_t>(rep)] = 2;
    }
  }

  for (int rep = 0; rep < n_rep; ++rep) {
    if (worker_err[static_cast<size_t>(rep)] == 1) {
      stop("fauxcurrence_sim_cpp(): memory allocation failed in replicate %d (reduce occurrence count or n_threads).", rep + 1);
    }
    if (worker_err[static_cast<size_t>(rep)] != 0) {
      stop("fauxcurrence_sim_cpp(): unexpected worker failure in replicate %d.", rep + 1);
    }
  }

  IntegerMatrix pool_mat(static_cast<int>(N_tot), n_rep);
  for (int rep = 0; rep < n_rep; ++rep) {
    const size_t rep_off = static_cast<size_t>(rep) * static_cast<size_t>(N_tot);
    for (int64_t i = 0; i < N_tot; ++i) {
      pool_mat(static_cast<int>(i), rep) = out_pool_idx[rep_off + static_cast<size_t>(i)];
    }
  }

  return List::create(
    Named("pool_idx")   = pool_mat,
    Named("kl_init")    = wrap(out_kl_init),
    Named("kl_final")   = wrap(out_kl_final),
    Named("intra_loss") = wrap(out_intra_loss),
    Named("inter_loss") = wrap(out_inter_loss),
    Named("n_iter")     = wrap(out_n_iter),
    Named("stopped_by") = wrap(out_stopped_by)
  );
}
