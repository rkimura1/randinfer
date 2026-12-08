surv_data <- function() {
  e <- new.env()
  utils::data("ex_surv", package = "randinfer", envir = e)
  e$ex_surv
}

bin_data <- function() {
  e <- new.env()
  utils::data("ex_bin", package = "randinfer", envir = e)
  e$ex_bin
}

expect_rt_result <- function(fit, class) {
  expect_s3_class(fit, class)
  expect_output(print(fit))
}
