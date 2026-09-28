#' Generate Treatment Assignment Based on Minimization
#'
#' This function generates covariate-adaptive treatment assignment using
#' the minimization method, following the approach of Pocock and Simon.
#' It uses biased-coin probabilities to allocate subjects to treatment arms
#' while minimizing covariate imbalance across groups.
#'
#' @param formula A formula specifying the covariates used as randomization
#'   stratification factors (e.g., `~ c1 + c2 + c3`).
#' @param data A data.frame containing the randomization stratification
#'   factors. Each factor may be supplied as a factor, character, integer,
#'   or integer-valued numeric variable. Continuous numeric variables are
#'   not allowed.
#' @param narm An integer specifying the number of treatment arms.
#' @param p A numeric value in the interval (0, 1], specifying the probability
#'   of assigning a subject to the treatment arm that minimizes covariate
#'   imbalance. Default is 0.9.
#' @param maxdiff An integer specifying the group-size imbalance threshold.
#'   If the difference between the group with the maximum size and the group
#'   with the minimum size reaches or exceeds this value, participants will be
#'   assigned to the group with the minimum size with a probability of
#'   `pmaxdiff`, and to other groups with a probability of
#'   `(1.0 - pmaxdiff) / (number of groups - 1.0)`. If 0 is specified,
#'   this process will not be performed. Default is 0.
#' @param pmaxdiff A numeric value in the interval (0, 1], specifying the
#'   probability for `maxdiff`. Default is 0.8.
#' @return An integer vector of treatment assignments of length equal to
#'   the number of rows in `data`.
#' @details
#'   The imbalance is calculated based on the marginal imbalance
#'   of each randomization stratification factor.
#' @references
#' Pocock SJ and Simon R (1975).
#' Sequential Treatment Assignment with Balancing for Prognostic Factors in
#' the Controlled Clinical Trial.
#' \emph{Biometrics.}
#' \strong{31}(1): 103-115.
#' \url{https://doi.org/10.2307/2529712}
#'
#' @examples
#' set.seed(123)
#' n <- 100
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
#'
#' trt <- psrand(
#'   ~ c1 + c2 + c3,
#'   data = data.frame(c1, c2, c3),
#'   narm = 2,
#'   p = 0.9
#' )
#'
#' table(c1, trt)
#' table(c2, trt)
#' table(c3, trt)
#' table(trt)
#'
#' @export
psrand <- function(formula, data, narm, p = 0.9, maxdiff = 0, pmaxdiff = 0.8) {
  if (!is.data.frame(data)) {
    cli::cli_abort("`data` must be a data.frame.")
  }

  mf <- stats::model.frame(formula, data = data)

  for (i in seq_along(mf)) {
    if (is.numeric(mf[[i]])) {
      if (any(mf[[i]] != as.integer(mf[[i]]))) {
        cli::cli_abort(
          "Continuous randomization stratification factors are not allowed."
        )
      }
    }

    mf[[i]] <- as.integer(factor(mf[[i]]))
  }

  covmat <- as.matrix(mf)
  trt <- psrandCpp(covmat, nrow(covmat), ncol(covmat), narm, p, maxdiff, pmaxdiff)
  return(trt)
}
