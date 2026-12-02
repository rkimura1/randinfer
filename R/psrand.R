#' Generate Treatment Assignment Based on Minimization
#'
#' This function generates covariate-adaptive treatment assignment using
#' the minimization method, following the approach of Pocock and Simon.
#' It uses biased-coin probabilities to allocate subjects to treatment arms
#' while minimizing covariate imbalance across groups.
#'
#' @param formula A formula specifying the covariates used as randomization
#'   factors (e.g., `~ c1 + c2 + c3`). At least one factor must be specified.
#'   Interaction terms are not supported.
#' @param data A data.frame containing the randomization factors.
#'   Each factor may be supplied as a factor, character, integer,
#'   or integer-valued numeric variable. Continuous numeric variables are
#'   not allowed.
#' @param narm An integer specifying the number of treatment arms.
#' @param p A numeric value in the interval (0, 1], specifying the probability
#'   of assigning a subject to the treatment arm that minimizes covariate
#'   imbalance.
#' @param maxdiff An integer specifying the group-size imbalance threshold.
#'   If the difference between the group with the maximum size and the group
#'   with the minimum size reaches or exceeds this value, participants will be
#'   assigned to the group with the minimum size with a probability of
#'   `pmaxdiff`, and to other groups with a probability of
#'   `(1.0 - pmaxdiff) / (number of groups - 1.0)`.
#'   If `NULL` (default), group-size imbalance control is not applied.
#' @param pmaxdiff A numeric value in the interval (0, 1], specifying the
#'   probability for `maxdiff`. This argument must be specified
#'   when `maxdiff` is specified.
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
#' data(ex_surv)
#' covdf <- ex_surv[, c("c1", "c2", "c3")]
#'
#' set.seed(123)
#' trt1 <- psrand(
#'   ~ c1 + c2 + c3,
#'   data = covdf,
#'   narm = 2,
#'   p = 0.9
#' )
#'
#' # Check the balance
#' table(trt1)
#' lapply(covdf, table, trt1)
#' max(abs(cumsum(2 * trt1 - 1))) # max difference during enrollment
#'
#' # When the difference in group sizes reaches 2,
#' # the next subject is assigned to the smaller arm with probability 1.
#' set.seed(123)
#' trt2 <- psrand(
#'   ~ c1 + c2 + c3,
#'   data = covdf,
#'   narm = 2,
#'   p = 0.9,
#'   maxdiff = 2,
#'   pmaxdiff = 1
#' )
#'
#' # Check the balance
#' table(trt2)
#' lapply(covdf, table, trt2)
#' max(abs(cumsum(2 * trt2 - 1))) # max difference during enrollment
#'
#' @export
psrand <- function(formula, data, narm, p, maxdiff = NULL, pmaxdiff = NULL) {
  if (!is.data.frame(data)) {
    cli::cli_abort("`data` must be a data.frame.")
  }

  if (!is.null(maxdiff) && is.null(pmaxdiff)) {
    cli::cli_abort(
      "`pmaxdiff` must be specified when `maxdiff` is specified."
    )
  }

  if (is.null(maxdiff) && !is.null(pmaxdiff)) {
    cli::cli_abort(
      "`maxdiff` must be specified when `pmaxdiff` is specified."
    )
  }

  if (any(attr(stats::terms(formula), "order") > 1)) {
    cli::cli_abort(
      "Interaction terms are not supported in `formula`."
    )
  }

  if (length(attr(stats::terms(formula), "term.labels")) == 0) {
    cli::cli_abort(
      "At least one randomization factor is required."
    )
  }

  covmf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)

  if (anyNA(covmf)) {
    cli::cli_abort("Missing values are not allowed in randomization factors.")
  }

  for (i in seq_along(covmf)) {
    if (is.numeric(covmf[[i]])) {
      if (any(covmf[[i]] != as.integer(covmf[[i]]))) {
        cli::cli_abort(
          "Continuous randomization stratification factors are not allowed."
        )
      }
    }

    covmf[[i]] <- as.integer(factor(covmf[[i]]))
  }

  covmat <- as.matrix(covmf)
  if (is.null(maxdiff)) {
    trt <- psrandCpp(
      covmat, nrow(covmat), ncol(covmat), narm, p, 0, p
    )
  } else {
    trt <- psrandCpp(
      covmat, nrow(covmat), ncol(covmat), narm, p, maxdiff, pmaxdiff
    )
  }

  return(trt)
}
