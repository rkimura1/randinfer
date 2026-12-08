test_that("case 0 in both arms", {
  res <- prepare_rmst(
    time = rep(c(2, 4, 11, 12), 2),
    event = rep(c(1, 1, 1, 0), 2),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(0, 0))
})

test_that("case 1 in arm 0", {
  res <- prepare_rmst(
    time = c(2, 4, 6, 8, 3, 5, 11, 12),
    event = rep(c(1, 1, 1, 0), 2),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(1, 0))
})

test_that("case 1 in arm 1", {
  res <- prepare_rmst(
    time = c(2, 4, 11, 12, 3, 5, 7, 9),
    event = rep(c(1, 1, 1, 0), 2),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(0, 1))
})

test_that("case 1 in both arms", {
  res <- prepare_rmst(
    time = c(2, 4, 6, 8, 3, 5, 7, 9),
    event = rep(c(1, 1, 1, 0), 2),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(1, 1))
})

test_that("case 2 in arm 0", {
  res <- prepare_rmst(
    time = c(2, 4, 6, 8, 3, 5, 11, 12),
    event = c(rep(0, 4), 1, 1, 1, 0),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(2, 0))
})

test_that("case 2 in arm 1", {
  res <- prepare_rmst(
    time = c(2, 4, 11, 12, 3, 5, 7, 9),
    event = c(1, 1, 1, rep(0, 5)),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(0, 2))
})

test_that("case 2 in both arms", {
  res <- prepare_rmst(
    time = c(2, 4, 6, 8, 3, 5, 7, 9),
    event = rep(0, 8),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(2, 2))
})

test_that("case 3 in arm 0", {
  res <- prepare_rmst(
    time = c(2, 4, 6, 8, 3, 5, 11, 12),
    event = rep(1, 8),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(3, 0))
})

test_that("case 3 in arm 1", {
  res <- prepare_rmst(
    time = c(2, 4, 11, 12, 3, 5, 7, 9),
    event = rep(1, 8),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(0, 3))
})

test_that("case 3 in both arms", {
  res <- prepare_rmst(
    time = c(2, 4, 6, 8, 3, 5, 7, 9),
    event = rep(1, 8),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(3, 3))
})

test_that("case 4 in arm 0", {
  res <- prepare_rmst(
    time = c(2, 4, 11, 12),
    event = c(1, 1, 1, 0),
    arm = rep(1, 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(4, 0))
})

test_that("case 4 in arm 1", {
  res <- prepare_rmst(
    time = c(2, 4, 11, 12),
    event = c(1, 1, 1, 0),
    arm = rep(0, 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(0, 4))
})

test_that("an event tied with a censoring at the largest time is case 1", {
  res <- prepare_rmst(
    time = c(2, 4, 8, 8, 3, 5, 11, 12),
    event = c(1, 1, 1, 0, 1, 1, 1, 0),
    arm = rep(0:1, each = 4),
    tau = 10, tail = c(case1 = "none", case2 = "none"),
    timefix = FALSE
  )

  expect_equal(res$case, c(1, 0))
})
