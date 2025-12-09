test_that("margin argument validation works correctly", {
  expect_error(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_drmst",
      tau = 1,
      rho = NULL,
      gamma = NULL,
      margin = c(0, 1),
      use_z = FALSE,
      trt0 = trt0,
      time = time
    ),
    regexp = "`margin` must be a single numeric value >= 0."
  )

  expect_error(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_drmst",
      tau = 1,
      rho = NULL,
      gamma = NULL,
      margin = -1,
      use_z = FALSE,
      trt0 = trt0,
      time = time
    ),
    regexp = "`margin` must be a single numeric value >= 0."
  )
})

test_that("tau is required for dRMST-based estimators", {
  expect_error(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_drmst",
      tau = NULL,
      rho = NULL,
      gamma = NULL,
      margin = 0,
      use_z = FALSE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    regexp = "`tau` must be specified for dRMST-based estimation",
  )

  expect_error(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_drmst",
      tau = "50",
      rho = NULL,
      gamma = NULL,
      margin = 0,
      use_z = FALSE,
      trt0 = trt0,
      time = time
    ),
    regexp = "`tau` must be a single numeric value."
  )
})

test_that("tau must be numeric scalar and within observed time", {
  expect_error(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_drmst",
      tau = "5",
      rho = NULL,
      gamma = NULL,
      margin = 0,
      use_z = FALSE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    "`tau` must be a single numeric value",
  )
  expect_error(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_drmst",
      tau = 20,
      rho = NULL,
      gamma = NULL,
      margin = 0,
      use_z = FALSE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    "`tau` must be less than or equal to the maximum observed time",
  )
})

test_that("tau is ignored when not used", {
  expect_warning(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_logrank",
      tau = 10,
      rho = NULL,
      gamma = NULL,
      margin = 0,
      use_z = FALSE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    "tau"
  )
})

test_that("group check works correctly", {
  expect_error(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_drmst",
      tau = 5,
      rho = NULL,
      gamma = NULL,
      margin = 0,
      use_z = FALSE,
      trt0 = c(1, 1, 1),
      time = 1:10
    ),
    "does not contain any subjects"
  )
})

test_that("str_maxcombo defaults are applied correctly", {
  expect_message(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_maxcombo",
      tau = NULL,
      rho = NULL,
      gamma = NULL,
      margin = 0,
      use_z = TRUE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    regexp = 'Default `rho` was set to "c\\(0, 1, 1, 0\\)".'
  )
  expect_message(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_maxcombo",
      tau = NULL,
      rho = NULL,
      gamma = NULL,
      margin = 0,
      use_z = TRUE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    regexp = 'Default `gamma` was set to "c\\(0, 0, 1, 1\\)".'
  )
})

test_that("length mismatch between rho and gamma triggers error", {
  expect_error(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_maxcombo",
      tau = NULL,
      rho = c(0, 1),
      gamma = c(0, 0, 1),
      margin = 0,
      use_z = TRUE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    "Length mismatch"
  )
})


test_that("str_maxcombo enforces use_z = TRUE", {
  expect_warning(
    res <- check_args(
      rform = NULL,
      cform = NULL,
      est = "str_maxcombo",
      tau = NULL,
      rho = c(0, 0, 1),
      gamma = c(0, 0, 1),
      margin = 0,
      use_z = FALSE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    "use_z"
  )
  expect_equal(res$use_z, TRUE)
})

test_that("str_logrank forces margin = 0", {
  expect_warning(
    res <- check_args(
      rform = NULL,
      cform = NULL,
      est = "str_logrank",
      tau = NULL,
      rho = c(0),
      gamma = c(0),
      margin = 2,
      use_z = FALSE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    "does not support non-inferiority test"
  )
  expect_equal(res$margin, 0)
})

test_that("rho and gamma must be a single numeric value for str_logrank", {
  expect_error(
    check_args(
      rform = NULL,
      cform = NULL,
      est = "str_logrank",
      tau = NULL,
      rho = c(0, 1),
      gamma = c(0, 1),
      margin = 0,
      use_z = FALSE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    "`rho` and `gamma` must be a single numeric value"
  )
})

test_that("rho/gamma are ignored for non-stratified estimators", {
  expect_warning(
    res <- check_args(
      rform = NULL,
      cform = NULL,
      est = "adj_loghr",
      tau = NULL,
      rho = c(0, 1),
      gamma = c(0, 1),
      margin = 0,
      use_z = TRUE,
      trt0 = c(0, 1),
      time = 1:10
    ),
    "ignored",
  )
  expect_null(res$rho)
  expect_null(res$gamma)
})
