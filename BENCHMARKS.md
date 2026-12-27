# fastnulls 1.2.0 Benchmarks & Calibration

`fastnulls` provides compiled C++17 / OpenMP (GCC 14.3.0) spatial, environmental, and community null-model engines that run standalone or power `fastesm` (multi-species SDM/ESM null suites) and `fastbiodiv` (phylogenetic endemism / CANAPE randomisation). Compiled C++17 OpenMP kernels produce bit-identical outputs across thread counts (`1T == 8T`) for a fixed seed; separately, R-level multi-worker flora orchestration (`1W` vs `8W`) preserves identical *p*-values (`max |p diff| = 0`).

**Benchmark data and scripts**

This package includes no benchmark scripts. The underlying multi-package measurements and peak memory logs are not bundled with this package.

*Shared v2.4.0 benchmark cross-link:* Parts 1 to 3 below preserve the verified dedicated `fastnulls` flora throughput, 200-dataset Type-I calibration, and archived community-swap records (binary community parity, spatial randomisation). For the **locked ESM-verse v2.4.0 equal-work 1T microbenchmarks and Peak RSS** on shared Curveball CANAPE kernels (`176.76x` at 19 draws with `242.01 MB` vs `722.06 MB` Peak RSS, `198.36x` at 19 draws and `265.43x` at 999 draws in the standalone comparison, and `38.24x` to `53.91x` on 20-tree equal-trades CANAPE), see [`fastbiodiv` Benchmarks](https://kkougiou.github.io/fastbiodiv/BENCHMARKS.html); for locked v2.4.0 native ESM fitting and exact-state parity benchmarks, see [`fastesm` Benchmarks](https://kkougiou.github.io/fastesm/BENCHMARKS.html).

## Part 1. Multi-Species SDM / ESM Null Throughput & Multi-Worker Scaling (`fastesm` + `fastnulls`)

Source: flora throughput. Multi-species flora null testing running 49 matched null ESM refits per species across 10, 50, and 100 species (`490` to `4,900` total null ESMs), comparing single-worker (`1W`) against 8-worker (`8W`) R parallel orchestration (distinct from in-kernel C++17 OpenMP threading):

| Flora size | Null reps / species | Total null ESMs | 1-worker time | 8-worker time | 1W throughput | 8W throughput | 8W vs 1W scaling | Worker determinism (`1W == 8W`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| 10 species | 49 | 490 | 113.0 s | 40.7 s | 4.34 / s | 12.04 / s | **2.78x** | `max abs p diff = 0` |
| 50 species | 49 | 2,450 | 551.2 s | 97.2 s | 4.44 / s | 25.20 / s | **5.67x** | `max abs p diff = 0` |
| 100 species | 49 | 4,900 | 1,104.5 s | 172.8 s | 4.44 / s | 28.36 / s | **6.39x** | `max abs p diff = 0` |

## Part 2. Type-I Error Calibration Across Spatial Null Families (`200` Datasets x `99` Fixed Replicates)

Each arm comprises 200 simulated datasets with 99 null replicates per dataset. Add-one probabilities occupy at most 100 levels. A continuous uniform Kolmogorov–Smirnov reference is inappropriate for these discrete ranks. We report AUC rejection rates at `alpha = 0.05` with 95% exact binomial intervals, separately for each mask.

### Regular-grid mask geometry (`regular_grid`)

| Regime & Null Generator | Mean Obs AUC | Mean Null AUC | Type-I Rate (`alpha = 0.05`, AUC) | 95% MC CI |
| :--- | ---: | ---: | ---: | :--- |
| Uniform H0 + `random` | 0.532 | 0.525 | 0.080 | [0.046, 0.127] |
| Spatial-shift H0 + `torus` | 0.848 | 0.819 | **0.175** | [0.125, 0.235] |
| Sampling-bias H0 + naive `random` | 0.898 | 0.525 | **1.000** | [0.982, 1.000] |
| Sampling-bias H0 + `bias_matched` | 0.898 | 0.901 | **0.035** | [0.014, 0.071] |

### Irregular-island mask geometry (`irregular_island`)

| Regime & Null Generator | Mean Obs AUC | Mean Null AUC | Type-I Rate (`alpha = 0.05`, AUC) | 95% MC CI |
| :--- | ---: | ---: | ---: | :--- |
| Uniform H0 + `random` | 0.522 | 0.529 | 0.040 | [0.017, 0.077] |
| Spatial-shift H0 + `shift_rotate` | 0.774 | 0.776 | **0.045** | [0.021, 0.084] |

Under `bias_only_H0` on the regular grid, `random` rejected in all 200 datasets. The rate for `bias_matched` was 0.035 [0.014, 0.071]. Under `spatial_shift`, `torus` gave 0.175 [0.125, 0.235] on the regular grid and `shift_rotate` (Ridder et al., 2024) gave 0.045 [0.021, 0.084] on the irregular island. The intervals for the regular-grid `bias_matched` and island `shift_rotate` arms are compatible with 0.05 in these simulations.

## Part 3. Archived Community Randomisation Throughput (`fastbiodiv` CANAPE Suites Backed by Shared C++17 Kernels)

The archived `canaper` comparisons divide one elapsed call at 1T (5,000 iterations) by the median of five `fastbiodiv` runs at 1T or 8T. Burn-in and thinning were unmatched. The 933x endpoint compares 8T with 1T. For matched trades at 1T see [the separate 198.36x and 265.43x comparisons](https://kkougiou.github.io/fastbiodiv/BENCHMARKS.html).

End-to-end phylogenetic endemism (`CANAPE`) tests executed through **`fastbiodiv`** using the shared C++17 bitwise Curveball and local `spatial_swap` randomisation engines (not standalone `fastnulls` calls). For `canaper` comparisons, `max abs error` reports maximum absolute differences on observed PE/PD/RPE/RPD metrics, while CANAPE classification agreement reflects independent Monte Carlo randomisations (`93.25%` to `95.0%` across the three datasets):

| `fastbiodiv` CANAPE Workload | Upstream Peer | Peer 1T | `fastbiodiv` 1T | `fastbiodiv` 8T | Speedup (1T / 8T vs Peer 1T) | Metric Parity, Class Agreement & OpenMP Determinism |
| :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| Planted community (`300 x 40`, 199 reps, Curveball) | `canaper` 1T | 5.97 s | 0.024 s | 0.006 s | **245x / 933x** | obs `max abs error <= 1.55e-15`; class agree `94.67%`; `1T == 8T` |
| Neutral community (`300 x 40`, 199 reps, Curveball) | `canaper` 1T | 5.25 s | 0.026 s | 0.006 s | **199x / 821x** | obs `max abs error <= 1.11e-15`; class agree `95.00%`; `1T == 8T` |
| Fixture community (`400 x 30`, 199 reps, Curveball) | `canaper` 1T | 4.68 s | 0.023 s | 0.006 s | **200x / 740x** | obs `max abs error <= 6.66e-16`; class agree `93.25%`; `1T == 8T` |
| Spatially tiled grid null (`50` neutral reps) | `phylospatial` 1T | 9.31 s | 0.131 s | - | **71.2x (1T)** | Neutral any-sig Type-I: `3.1%` vs `3.3%` |
| Local `spatial_swap` (`r = 6`, `50` neutral reps) | `SESraster::bootspat_str` 1T | 19.08 s | 0.049 s | - | **393x (1T)** | Different null algorithm (not algorithmic parity); neutral PE-hi Type-I: `3.0%` vs `6.0%` |

*(Rounding & comparator note: `19.0762 s / 0.04860 s = 392.51x`, rounded consistently to `393x` across this table and the README benchmark chart; this compares `fastbiodiv`/`fastnulls` local `spatial_swap` against the distinct spatially structured raster-placement algorithm `SESraster::bootspat_str`, not algorithmic parity; neutral `max_abs_err_rpd = 1.11e-15`.)*

All upstream methodological frameworks belong to their original authors (`adespatial`, `nullcat`, `vegan`, `fauxcurrence`, `NLMR`, `canaper`, `SDMPlay`, `ENMeval`); users publishing analyses must cite the primary papers and upstream software directly.
