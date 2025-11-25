#' Internal function to generate treatment assignments
#'
#' @keywords internal
gentrt <- function(rand, trt0, cov, rform, bsize, p, n, m) {
  trt <- matrix(NA, n, m)
  if (rand == "simple") {
    for (i in 1:m) {
      trt[, i] <- sample(trt0, replace = FALSE)
    }
  } else if (rand == "strblock") {
    for (i in 1:m) {
      trt[, i] <- sbrand(
        formula = rform, data = cov,
        bsize = bsize, ntrt = 2
      )$trt
    }
  } else if (rand == "minimization") {
    for (i in 1:m) {
      trt[, i] <- trtps(formula = rform, data = cov, ntrt = 2, p = p)
    }
  }
  trt
}
