#' @keywords internal
gentrt <- function(rand, trt0, cov, rform, bsize, p, n, m) {
  trt <- matrix(NA, n, m)

  if (rand == "simple") {
    for (i in 1:m) {
      trt[, i] <- sample(c(0, 1), n, replace = TRUE, prob = c(0.5, 0.5))
    }
  } else if (rand == "permutation") {
    for (i in 1:m) {
      trt[, i] <- sample(trt0, replace = FALSE)
    }
  } else if (rand == "strblock") {
    for (i in 1:m) {
      trt[, i] <- sbrand(
        formula = rform, data = cov,
        bsize = bsize, narm = 2
      )$trt
    }
  } else if (rand == "minimization") {
    for (i in 1:m) {
      trt[, i] <- psrand(formula = rform, data = cov, narm = 2, p = p)
    }
  }

  trt
}
