#ifndef FASTNULLS_SPATIAL_GRID_H
#define FASTNULLS_SPATIAL_GRID_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

namespace fnull_grid {

// Reverse index on the occupied extent only. Return false before any callback
// for a sparse/huge extent, a wide window or unsupported coordinates.
template <class Visit>
inline bool visit(const int* row, const int* col, int n, int radius, Visit fn) {
  if (n < 1 || radius < 0) return false;
  int ymin = row[0], ymax = row[0], xmin = col[0], xmax = col[0];
  for (int i = 0; i < n; ++i) {
    if (row[i] < 0 || col[i] < 0) return false;
    ymin = std::min(ymin, row[i]);
    ymax = std::max(ymax, row[i]);
    xmin = std::min(xmin, col[i]);
    xmax = std::max(xmax, col[i]);
  }
  const std::int64_t h = 1LL + ymax - ymin, w = 1LL + xmax - xmin;
  const std::int64_t span = 2LL * radius + 1;
  if (h * w > 33554432LL || h * w > std::max<std::int64_t>(4096, 32LL * n) ||
      std::min(span, h) * std::min(span, w) > std::max<std::int64_t>(64, n)) return false;
  const int width = static_cast<int>(w), height = static_cast<int>(h);
  std::vector<int> lookup(static_cast<std::size_t>(w * h), -1);
  for (int i = 0; i < n; ++i) {
    int& site = lookup[(row[i] - ymin) * width + (col[i] - xmin)];
    if (site != -1) return false;
    site = i;
  }
  const int r = std::min(radius, std::max(width, height));
  for (int i = 0; i < n; ++i) {
    const int y = row[i] - ymin, x = col[i] - xmin;
    const int ya = std::max(0, y - r), yb = std::min(height - 1, y + r);
    const int xa = std::max(0, x - r), xb = std::min(width - 1, x + r);
    for (int a = ya; a <= yb; ++a) {
      const int* line = lookup.data() + a * width;
      for (int b = xa; b <= xb; ++b) {
        const int j = line[b];
        if (j >= 0) fn(i, j);
      }
    }
  }
  return true;
}

inline void neighbours(const int* row, const int* col, int n, int radius,
                       std::vector<std::vector<int>>& out) {
  out.clear();
  out.resize(n);
  // Chebyshev adjacency is symmetric. Appending the source to the destination
  // in input order matches which(...), even for a shuffled grid. Exclude self.
  if (visit(row, col, n, radius, [&](int i, int j) {
    if (i != j) out[j].push_back(i);
  })) return;
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      const auto dy = static_cast<std::int64_t>(row[i]) - row[j];
      const auto dx = static_cast<std::int64_t>(col[i]) - col[j];
      if (i != j && -radius <= dy && dy <= radius && -radius <= dx && dx <= radius)
        out[i].push_back(j);
    }
  }
}

// Include the focal cell for dispersal. The mask is the union of presences at
// all neighbouring source sites. OR operates on the original byte layout and
// does not require alignment or conversion from little endian.
inline bool packed_mask(const int* row, const int* col, int n, int radius,
                        const unsigned char* bits, std::size_t words, unsigned char* result) {
  return visit(row, col, n, radius, [&](int i, int j) {
    const auto* src = bits + 8U * words * j;
    auto* dst = result + 8U * words * i;
    for (std::size_t k = 0; k < words; ++k) {
      std::uint64_t a, b;
      std::memcpy(&a, src + 8U * k, 8);
      std::memcpy(&b, dst + 8U * k, 8);
      b |= a;
      std::memcpy(dst + 8U * k, &b, 8);
    }
  });
}

} // namespace fnull_grid

#endif
