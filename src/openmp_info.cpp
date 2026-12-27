#include <Rcpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::export(rng = false)]]
bool fastnulls_has_openmp_cpp() {
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}
