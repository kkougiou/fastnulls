#ifndef FASTNULLS_BITMAT_H
#define FASTNULLS_BITMAT_H

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace fnull_bitmat {

inline std::size_t words_per_site(int species) {
  return (static_cast<std::size_t>(species) + 63U) / 64U;
}

inline std::uint64_t reverse_bytes(std::uint64_t word) {
  word = ((word & 0x00ff00ff00ff00ffULL) << 8) | ((word >> 8) & 0x00ff00ff00ff00ffULL);
  word = ((word & 0x0000ffff0000ffffULL) << 16) | ((word >> 16) & 0x0000ffff0000ffffULL);
  return (word << 32) | (word >> 32);
}

inline bool host_little_endian() {
  const std::uint16_t one = 1U;
  unsigned char first;
  std::memcpy(&first, &one, sizeof(first));
  return first == 1;
}

inline std::uint64_t load_word(const unsigned char* bytes, std::size_t index) {
  std::uint64_t word;
  std::memcpy(&word, bytes + 8U * index, sizeof(word));
  return host_little_endian() ? word : reverse_bytes(word);
}

inline void store_word(unsigned char* bytes, std::size_t index, std::uint64_t word) {
  if (!host_little_endian()) word = reverse_bytes(word);
  std::memcpy(bytes + 8U * index, &word, sizeof(word));
}

inline std::size_t packed_bytes(int sites, std::size_t words) {
  const auto max_bytes = std::min<std::uint64_t>(
    static_cast<std::uint64_t>(R_XLEN_T_MAX), std::numeric_limits<std::size_t>::max());
  if (sites <= 0 || words == 0 || words > max_bytes / 8U / static_cast<std::uint64_t>(sites)) {
    Rcpp::stop("Packed bit matrix dimensions exceed the addressable byte length.");
  }
  return 8U * static_cast<std::size_t>(sites) * words;
}

// Check every row's padding before any native kernel consumes the payload.
inline void validate_packed_bits_strict(SEXP value, int sites, int species, std::size_t words) {
  if (TYPEOF(value) != RAWSXP ||
      static_cast<std::size_t>(Rf_xlength(value)) != packed_bytes(sites, words)) {
    Rcpp::stop("Packed bit matrix byte length does not match the declared dimensions.");
  }
  const unsigned int remainder = static_cast<unsigned int>(species) & 63U;
  if (remainder == 0U) return;
  const std::uint64_t tail_mask = ~((1ULL << remainder) - 1ULL);
  const unsigned char* bytes = RAW_RO(value);
  for (int site = 0; site < sites; ++site) {
    if (load_word(bytes, (static_cast<std::size_t>(site) + 1U) * words - 1U) & tail_mask) {
      Rcpp::stop("Packed bit matrix has nonzero species padding bits.");
    }
  }
}

inline int dimension(SEXP value, const char* name) {
  if (Rf_xlength(value) != 1 || !Rf_isNumeric(value)) {
    Rcpp::stop("Packed bit matrix '%s' must be a positive integer.", name);
  }
  const double number = Rcpp::as<double>(value);
  if (!std::isfinite(number) || number < 1.0 || number != std::floor(number) ||
      number > std::numeric_limits<int>::max()) {
    Rcpp::stop("Packed bit matrix '%s' must be a positive integer.", name);
  }
  return static_cast<int>(number);
}

struct BinaryView {
  int sites = 0;
  int species = 0;
  std::size_t words = 0;
  const int* dense = nullptr;
  const unsigned char* raw = nullptr;
  const unsigned char* eligible = nullptr;

  bool has(int site, int column) const {
    if (dense) return dense[static_cast<std::size_t>(column) * sites + site] != 0;
    return (load_word(raw, static_cast<std::size_t>(site) * words + (column >> 6)) >>
      (column & 63)) & 1ULL;
  }

  bool can_use(int site, int column) const {
    if (!eligible) return true;
    return (load_word(eligible, static_cast<std::size_t>(site) * words + (column >> 6)) >>
      (column & 63)) & 1ULL;
  }
};

// Preserve the coercion of the original Rcpp IntegerMatrix argument on ingress.
inline Rcpp::RObject observed_input(SEXP input) {
  if (Rf_isMatrix(input) && TYPEOF(input) != INTSXP) {
    return Rcpp::IntegerMatrix(input);
  }
  return Rcpp::RObject(input);
}

inline BinaryView make_view(SEXP input) {
  BinaryView view;
  if (Rf_inherits(input, "esmverse_bitmat_v1")) {
    const Rcpp::List record(input);
    for (const char* field : {"bits_raw", "n_sites", "n_species", "n_words", "layout"}) {
      if (!record.containsElementNamed(field)) Rcpp::stop("Packed bit matrix lacks '%s'.", field);
    }
    if (Rcpp::as<std::string>(record["layout"]) != "cell_major_u64_le") {
      Rcpp::stop("Packed bit matrix must use layout 'cell_major_u64_le'.");
    }
    view.sites = dimension(record["n_sites"], "n_sites");
    view.species = dimension(record["n_species"], "n_species");
    view.words = words_per_site(view.species);
    if (static_cast<std::size_t>(dimension(record["n_words"], "n_words")) != view.words) {
      Rcpp::stop("Packed bit matrix n_words does not match n_species.");
    }
    SEXP storage = record["bits_raw"];
    validate_packed_bits_strict(storage, view.sites, view.species, view.words);
    view.raw = RAW_RO(storage);
    if (record.containsElementNamed("eligible_bits_raw")) {
      SEXP eligibility = record["eligible_bits_raw"];
      if (eligibility != R_NilValue) {
        validate_packed_bits_strict(eligibility, view.sites, view.species, view.words);
        view.eligible = RAW_RO(eligibility);
        const std::size_t length = static_cast<std::size_t>(view.sites) * view.words;
        for (std::size_t i = 0; i < length; ++i) {
          if (load_word(view.raw, i) & ~load_word(view.eligible, i)) {
            Rcpp::stop("Observed presence lies outside packed eligible support.");
          }
        }
      }
    }
  } else {
    if (TYPEOF(input) != INTSXP || !Rf_isMatrix(input)) {
      Rcpp::stop("Supply an integer presence-absence matrix or an esmverse_bitmat_v1 record.");
    }
    const Rcpp::IntegerMatrix matrix(input);
    view.sites = matrix.nrow();
    view.species = matrix.ncol();
    view.words = words_per_site(view.species);
    view.dense = INTEGER(matrix);
  }
  return view;
}

} // namespace fnull_bitmat

#endif
