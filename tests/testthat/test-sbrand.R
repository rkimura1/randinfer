test_that("sbrand() returns one assignment per participant", {
  covdf <- surv_data()[, c("c1", "c2", "c3")]
  set.seed(1)
  res <- sbrand(~ c1 + c2, data = covdf, bsize = c(2, 4), narm = 2)
  expect_length(res$trt, nrow(covdf))
  expect_true(all(res$trt %in% c(0, 1)))
  expect_length(res$stratum, nrow(covdf))
})
