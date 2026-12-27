# fastnulls <img src="man/figures/logo.png" align="right" height="138" alt="fastnulls hex logo" />

**Website:** [kkougiou.github.io/fastnulls](https://kkougiou.github.io/fastnulls/) · [Get started](https://kkougiou.github.io/fastnulls/articles/fastnulls.html) · [Reference](https://kkougiou.github.io/fastnulls/reference/index.html) · [Benchmarks](https://kkougiou.github.io/fastnulls/BENCHMARKS.html) · [ESM-verse Hub](https://kkougiou.github.io/esmverse/)

`fastnulls` provides deterministic, thread-invariant C++17 / OpenMP null-model engines for species distribution modelling (SDM / ESM) and community ecology. It runs standalone on plain matrices, `terra::SpatRaster`, and `sf` objects, and also supplies the shared null-model kernels used by `fastesm` and `fastbiodiv`.

## Key Capabilities

- **Spatial & environmental SDM nulls:** distance-matched null occurrences (`null_distance_matched()`), Moran Spectral Randomisation on regular grids and irregular islands (`null_msr()`, `null_msr_test()`), and variogram-matched neutral landscapes (`null_landscape()`).
- **Community & macroecological matrix nulls:** fixed- and free-marginal binary randomisations (`sim1` through `sim9`, bitwise Curveball, local `spatial_swap`), continuous and categorical swaps (`binned_curveball`, `categorical_curveball`, `categorical_swap`), and 64-bit bit-packed streaming (`null_randomize()`, `null_community_test()`).
- **Co-occurrence & PAM structure:** constrained C-score testing (`null_cooccurrence()`) and presence-absence matrix range-diversity diagnostics (`null_pam()`).

## Workflow Architecture

<a href="https://kkougiou.github.io/fastnulls/reference/figures/fastnulls_architecture.svg" target="_blank" rel="noopener" title="Open full-resolution vector schematic in a new tab">
<img src="man/figures/fastnulls_architecture.svg" class="esm-hero-diagram" alt="Six-stage workflow architecture of fastnulls 1.2.0 covering distance-matched occurrences, Moran spectral surrogates and REML-deflated correlation tests, neutral landscapes, binary sim1-sim9 and spatial swaps, continuous and bit-packed matrices, and co-occurrence and PAM hypothesis testing" width="100%" />
</a>

## Installation

Install from R-universe (**R >= 4.4.0**; pre-built binaries avoid local compilation):

```r
install.packages("fastnulls", repos = c(
  "https://kkougiou.r-universe.dev", "https://cloud.r-project.org"
))
```

<details>
<summary>Alternative installation (GitHub source, platform tools, and release archives)</summary>

**GitHub source (once public):**

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_github(
  "kkougiou/fastnulls@main",
  repos = "https://cloud.r-project.org",
  upgrade = "never"
)
```

**Source-build tools:** Windows requires Rtools matching your R version; macOS requires Xcode Command Line Tools and matching GNU Fortran (`gfortran`); Linux requires R development headers, `make`, a C++17 compiler, Fortran, and GDAL, GEOS, PROJ, and UDUNITS libraries for `terra`.

**Archived release tarball (`fastnulls 1.2.0`):** Download the `R CMD build` source archive from the [GitHub releases](https://github.com/kkougiou/fastnulls/releases) or Zenodo record, verify its checksum, install CRAN prerequisites first, and install locally:

```r
install.packages(c("Rcpp", "terra"), repos = "https://cloud.r-project.org")
install.packages("path/to/fastnulls_1.2.0.tar.gz", repos = NULL, type = "source")
```

**Experimental functions:** `null_msr_test()` is experimental and its interface may evolve.

</details>

## Minimal Example

Test whether a 24-site by 8-species presence-absence matrix shows stronger checkerboard segregation (C-score) than expected under fixed-marginal Curveball (`sim9`):

```r
library(fastnulls)

set.seed(42)
p_hi <- rep(c(0.85, 0.85, 0.80, 0.75, 0.15, 0.15, 0.10, 0.10), each = 12)
p_lo <- rep(c(0.10, 0.15, 0.15, 0.10, 0.85, 0.80, 0.85, 0.75), each = 12)
mat <- rbind(
  matrix(rbinom(96, 1L, p_hi), nrow = 12L),
  matrix(rbinom(96, 1L, p_lo), nrow = 12L)
)

co <- null_cooccurrence(
  mat, method = "sim9", n_rep = 199L,
  burnin_trades = 1500L, thin_trades = 150L, seed = 1L
)
co$summary[, c("metric", "observed", "SES", "p_two_sided")]
```

## Ecosystem & Benchmarks

`fastnulls` builds upon methods established across `adespatial`, `vegan`, `nullcat`, `fauxcurrence`, `NLMR`, `ENMeval`, `SDMPlay`, `bamm`, `canaper`, `SESraster`, and `phylospatial`, and is designed to interoperate smoothly with them and with `terra`, `sf`, `ecospat`, `biomod2`, and `flexsdm`. Use those established packages directly whenever their broader interfaces or specialised workflows already fit your study.

Reproducible calibration, determinism, runtime, and cross-package comparisons are documented in [BENCHMARKS.md](BENCHMARKS.md). Pass any `fastnulls` object to `esmverse::esmverse_cite()` to retrieve verified primary references and software citations.

## Documentation

- [Package website](https://kkougiou.github.io/fastnulls/) · [Get started](https://kkougiou.github.io/fastnulls/articles/fastnulls.html)
- [1. Spatial null models for SDMs, ESMs, and map correlations](https://kkougiou.github.io/fastnulls/articles/01-spatial-sdm-nulls.html)
- [2. Community, co-occurrence, PAM, and spectral null models](https://kkougiou.github.io/fastnulls/articles/02-community-and-spectral-nulls.html)
- [Function Reference](https://kkougiou.github.io/fastnulls/reference/index.html) · [Changelog](https://kkougiou.github.io/fastnulls/news/index.html) · [Benchmarks](https://kkougiou.github.io/fastnulls/BENCHMARKS.html)

## Data Attribution & Licence

Example Crete topography loaded via `esmverse::crete_load_env()` uses modified Copernicus data; all species occurrences, community matrices, and climate rasters in examples and articles are simulated teaching datasets.

produced using Copernicus WorldDEM™-90 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved.

The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability for any use of the Copernicus WorldDEM™-90.

GPL-3 covers the package code. The Copernicus licence governs the elevation data and their derivatives. If you grant others the right to distribute the original or modified data or communicate them to the public, you must bind them to Article 6(a)–(d), including the applicable source and liability notices and the prohibition on implying official endorsement.

Licensed under **GNU GPL v3.0 only** (`GPL-3` / SPDX `GPL-3.0-only`). See `inst/COPYRIGHTS` for third-party notices.
