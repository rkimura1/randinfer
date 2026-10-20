#' @keywords internal
gentrtmat <- function(rand, trt, covdf, rform, bsize, p, m,
                      maxdiff = NULL, pmaxdiff = NULL) {
  n <- length(trt)
  trtmat <- matrix(NA, n, m)
  rcov <- covdf[, all.vars(rform), drop = FALSE]

  if (rand == "simple") {
    for (i in 1:m) {
      trtmat[, i] <- sample(c(0, 1), n, replace = TRUE, prob = c(0.5, 0.5))
    }
  } else if (rand == "permutation") {
    for (i in 1:m) {
      trtmat[, i] <- sample(trt, replace = FALSE)
    }
  } else if (rand == "strblock") {
    for (i in 1:m) {
      trtmat[, i] <- sbrand(
        formula = rform, data = rcov,
        bsize = bsize, narm = 2
      )$trt
    }
  } else if (rand == "minimization") {
    for (i in 1:m) {
      trtmat[, i] <- psrand(
        formula = rform, data = rcov,
        narm = 2, p = p,
        maxdiff = maxdiff, pmaxdiff = pmaxdiff
      )
    }
  }

  trtmat
}
