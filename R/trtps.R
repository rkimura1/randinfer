#' Generate Treatment Assignment Based on Minimization
#'
#' This function generates covariate-adaptive treatment assignment using
#' the minimization method, following the approach of Pocock and Simon.
#' It uses biased-coin probabilities to allocate subjects to treatment groups
#' while minimizing covariate imbalance across groups.
#'
#' @param formula A formula specifying the covariates used as randomization
#'   stratification factors (e.g., `~ c1 + c2 + c3`).
#' @param data A \code{data.frame} containing the covariates specified in the
#'   formula.
#' @param ntrt An integer specifying the number of treatment assignments.
#' @param p A numeric value in the interval (0, 1], specifying the probability
#'   of assigning a subject to the treatment group that minimizes covariate
#'   imbalance. Default is 0.9.
#'
#' @return An integer vector of treatment assignments of length equal to
#'   the number of rows in `data`.
#'
#' @details
#' The imbalance is calculated based on the marginal distribution
#' of each covariate.
#'
#' @references
#' Pocock SJ and Simon R, (1982).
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
#' trt0 <- trtps(~ c1 + c2 + c3,
#'   data = data.frame(c1, c2, c3), ntrt = 2,
#'   p = 0.9
#' )
#' table(c1, trt0)
#' table(c2, trt0)
#' table(c3, trt0)
#' table(trt0)
#' @export
trtps <- function(formula, data, ntrt, p = 0.9) {
  mf <- model.frame(formula, data = data)
  vars <- attributes(mf)$names
  types <- attr(attributes(mf)$terms, "dataClasses")
  for (i in seq_along(vars)) {
    if (types[i] == "double") {
      mf[, vars[i]] <- as.integer(mf[, vars[i]])
      warning("numeric covariate \"", vars[i], "\" is converted to integer.")
    }
  }
  covmat <- model.matrix(terms(mf), mf)[, -1]

  trt <- trtpsCpp(as.matrix(covmat), dim(covmat)[1], dim(covmat)[2], ntrt, p)
  return(trt)
}
