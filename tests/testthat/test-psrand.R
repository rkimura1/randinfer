test_that("psrand() returns one assignment per participant", {
  covdf <- surv_data()[, c("c1", "c2", "c3")]
  set.seed(1)
  trt <- psrand(~ c1 + c2 + c3, data = covdf, narm = 2, p = 0.9)
  expect_length(trt, nrow(covdf))
  expect_true(all(trt %in% c(0, 1)))
})
