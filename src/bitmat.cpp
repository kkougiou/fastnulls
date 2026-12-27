#include "bitmat.h"
#include "spatial_grid.h"

using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
void fnull_validate_bitmat_cpp(SEXP input) {
  fnull_bitmat::make_view(input);
}

// [[Rcpp::export(rng = false)]]
List fnull_bitmat_sums_cpp(SEXP input) {
  const auto view = fnull_bitmat::make_view(input);
  IntegerVector sites(view.sites), species(view.species);
  for (int site = 0; site < view.sites; ++site) {
    for (int column = 0; column < view.species; ++column) {
      if (view.has(site, column)) {
        ++sites[site];
        ++species[column];
      }
    }
  }
  return List::create(_["sites"] = sites, _["species"] = species);
}

// [[Rcpp::export(rng = false)]]
List fnull_bitmat_subset_cpp(SEXP input, const IntegerVector& selected) {
  const auto view = fnull_bitmat::make_view(input);
  const int count = fnull_bitmat::dimension(wrap(selected.size()), "selected species count");
  const std::size_t stride = fnull_bitmat::words_per_site(count);
  const auto size = static_cast<R_xlen_t>(fnull_bitmat::packed_bytes(view.sites, stride));
  RawVector bits(size), eligibility(view.eligible ? size : 0);
  for (const int index : selected) {
    if (index < 1 || index > view.species) stop("Selected species are out of range.");
  }
  for (int site = 0; site < view.sites; ++site) {
    for (int column = 0; column < count; ++column) {
      const auto offset = 8U * static_cast<std::size_t>(site) * stride +
        static_cast<std::size_t>(column >> 3);
      const unsigned char bit = 1U << (column & 7);
      if (view.has(site, selected[column] - 1)) bits[offset] |= bit;
      if (view.eligible && view.can_use(site, selected[column] - 1)) eligibility[offset] |= bit;
    }
  }
  return List::create(_["bits_raw"] = bits, _["eligible_bits_raw"] = eligibility);
}

// [[Rcpp::export(rng = false)]]
RawVector fnull_bitmat_intersect_cpp(SEXP first, SEXP second) {
  const auto lhs = fnull_bitmat::make_view(first);
  const auto rhs = fnull_bitmat::make_view(second);
  if (lhs.sites != rhs.sites || lhs.species != rhs.species) {
    stop("Packed eligibility masks must have matching dimensions.");
  }
  RawVector result(fnull_bitmat::packed_bytes(lhs.sites, lhs.words));
  for (int site = 0; site < lhs.sites; ++site) {
    for (int column = 0; column < lhs.species; ++column) {
      if (lhs.has(site, column) && rhs.has(site, column)) {
        const auto offset = 8U * static_cast<std::size_t>(site) * lhs.words +
          static_cast<std::size_t>(column >> 3);
        result[offset] |= static_cast<unsigned char>(1U << (column & 7));
      }
    }
  }
  return result;
}

// [[Rcpp::export(rng = false)]]
RawVector fnull_bitmat_dispersal_mask_cpp(SEXP input, const IntegerVector& rows,
                                        const IntegerVector& columns, int radius) {
  const auto view = fnull_bitmat::make_view(input);
  if (rows.size() != view.sites || columns.size() != view.sites || radius < 0) {
    stop("Invalid packed dispersal mask grid dimensions.");
  }
  RawVector result(fnull_bitmat::packed_bytes(view.sites, view.words));
  if (view.raw && fnull_grid::packed_mask(rows.begin(), columns.begin(), view.sites, radius,
                                          view.raw, view.words, result.begin())) return result;
  for (int species = 0; species < view.species; ++species) {
    for (int source = 0; source < view.sites; ++source) {
      if (!view.has(source, species)) continue;
      for (int site = 0; site < view.sites; ++site) {
        const auto row_distance = std::abs(static_cast<std::int64_t>(rows[source]) - rows[site]);
        const auto column_distance = std::abs(static_cast<std::int64_t>(columns[source]) - columns[site]);
        if (row_distance <= radius && column_distance <= radius) {
          const auto offset = 8U * static_cast<std::size_t>(site) * view.words +
            static_cast<std::size_t>(species >> 3);
          result[offset] |= static_cast<unsigned char>(1U << (species & 7));
        }
      }
    }
  }
  return result;
}

// [[Rcpp::export(rng = false)]]
NumericMatrix fnull_bitmat_weights_cpp(SEXP observed, NumericMatrix weights,
                                      SEXP mask, bool observed_unit_weights = false) {
  const auto data = fnull_bitmat::make_view(observed);
  if (data.sites != weights.nrow() || data.species != weights.ncol()) {
    stop("Probability dimensions must match the packed incidence matrix.");
  }
  fnull_bitmat::BinaryView eligible;
  if (mask != R_NilValue) {
    eligible = fnull_bitmat::make_view(mask);
    if (eligible.sites != data.sites || eligible.species != data.species) {
      stop("Eligibility dimensions must match the packed incidence matrix.");
    }
  }
  // The R caller supplies its private probability subset.
  for (int column = 0; column < data.species; ++column) {
    for (int site = 0; site < data.sites; ++site) {
      const bool allowed = data.can_use(site, column) &&
        (mask == R_NilValue || eligible.has(site, column));
      const bool present = data.has(site, column);
      if (!allowed && present) stop("Observed presence lies outside combined eligible/admissible support.");
      if (!allowed) weights(site, column) = 0.0;
      else if (observed_unit_weights && present) weights(site, column) = 1.0;
    }
  }
  return weights;
}
