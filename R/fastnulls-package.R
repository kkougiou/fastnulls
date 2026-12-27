#' @section Reproducibility evidence:
#' The species-distribution and community null-model engines were separated
#' from 'fastesm' and 'fastbiodiv'. The extraction was verified on Windows
#' x86-64 with C++17 / OpenMP (GCC 14.3.0) against the source implementations
#' with bit-identical numerical outputs (`1T == NT`).
#' @keywords internal
"_PACKAGE"

#' @useDynLib fastnulls, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom terra terraOptions
NULL

#' Check OpenMP Support in `fastnulls`
#'
#' Reports whether the installed `fastnulls` shared library was compiled with
#' OpenMP multithreading enabled.
#'
#' @return Logical scalar indicating whether OpenMP multithreading is compiled in.
#' @examples
#' fastnulls_has_openmp()
#' @export
fastnulls_has_openmp <- function() {
  fastnulls_has_openmp_cpp()
}
