# fastnulls 1.2.0

* Standardised descriptive method names across spatial and community null engines: `null_distance_matched()` (S3 class `"null_distance_matched"`, crediting Osborne et al., 2022) and `null_randomize()` methods `"binned_curveball"`, `"categorical_curveball"`, and `"categorical_swap"` (clarifying that `"binned_curveball"` uses equal-width strata whereas `"strata_shuffle"` uses empirical quantile strata).
* Added `null_msr_test()` (experimental; verified up to `N <= 2,000` sites) using a scale-invariant, REML-deflated Moran eigenvector basis with multi-scale Moran's I and surrogate self-correlation diagnostics plus planned-denominator Benjamini-Hochberg adjustment.
* Curveball (`sim9`) scales omitted burn-in and thinning trade counts automatically with the effective number of presences (`n_ones`).

# fastnulls 1.1.2

- Use an inverse grid index for packed dispersal support and local spatial swaps while preserving the exact randomisation order and draws.

# fastnulls 1.1.1

- Updated citation metadata and documented spatial dependencies.

# fastnulls 1.1.0

- Binary null models accept little-endian packed communities and site/species eligibility masks, keeping draws packed in memory or streaming replicates directly to disk.
- Added indexed local spatial-hash proposals for the `rare_endemic` distance-matched variant alongside an option to keep the legacy global proposal pool.

# fastnulls 1.0.0

- Separated the compiled C++17 species-distribution and community null-model engines into a standalone package covering Moran spectral randomisation, neutral landscapes, distance-matched occurrences, binary/categorical/continuous community randomisation, co-occurrence testing, and presence-absence matrix nulls.
