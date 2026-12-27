test_that("fastnulls exports the approved null functions, disk reader and OpenMP probe", {
  expected <- sort(c(
    "fastnulls_has_openmp",
    "null_msr",
    "null_msr_test",
    "null_landscape",
    "null_distance_matched",
    "null_randomize",
    "null_community_test",
    "null_cooccurrence",
    "null_pam",
    "null_read_bitmat"
  ))
  expect_identical(sort(getNamespaceExports("fastnulls")), expected)
  expect_type(fastnulls_has_openmp(), "logical")
  expect_length(fastnulls_has_openmp(), 1L)
  expect_false(is.na(fastnulls_has_openmp()))

  # Input contract change: esm_cube / biodiv_slice fail with message pointing to fastbiodiv::biodiv_unpack()
  expect_error(
    null_randomize(structure(list(), class = "esm_cube")),
    "fastbiodiv::biodiv_unpack"
  )
  expect_error(
    null_cooccurrence(structure(list(), class = "biodiv_slice")),
    "fastbiodiv::biodiv_unpack"
  )
  expect_error(
    null_pam(structure(list(), class = "biodiv_slice")),
    "fastbiodiv::biodiv_unpack"
  )
})
