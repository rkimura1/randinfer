#' Re-randomization Tests for Survival Outcome
#'
#' @description
#' Performs superiority and non-inferiority tests for survival outcomes
#' in randomized controlled trials using the minimization method.
#' Test statistics include RMST differences, log-rank scores, and hazard ratios.
#'
#' This package provides the following functions:
#' * [trtps()]: generates assignments based on Pocock-Simon's covariate-adaptive
#'   randomization.
#' * [sbrand()]: generates treatment assignments based on stratified block
#'   randomization.
#' * [rerandtest()]: performs a randomization test for a survival outcome.
#' * [rt_cate()]: performs a randomization test for a categorical outcome.
#' * [rbci()]: provides a randomization-based confidence interval for
#'   a survival outcome.
#'
#' @author
#' Ryusei Kimura, Kengo Nagashima, Shogo Nomura
#'
#' @name rerand-package
#' @rdname rerand-package
#' @docType package
#' @keywords package
#' @useDynLib rerand, .registration = TRUE
#' @references
#' Kimura R, et al. (2024).
#' *BMC Medical Research Methodology*, **24**(1).
#' <https://doi.org/10.1186/s12874-024-02295-2>.
#'
#' @seealso
#' \code{\link[nph]{logrank.test}},
#' \code{\link{survival}},
#' \code{\link[survRM2]{rmst2}},
#' \code{\link[rqlm]{rqlm}}
#'
#' @importFrom nph logrank.test
#' @importFrom survival Surv survfit coxph strata coxph.control coxph.fit
#' @importFrom survRM2 rmst2
#' @importFrom Rcpp evalCpp
#' @importFrom stats model.frame model.matrix terms glm as.formula reformulate
#' @import rqlm

"_PACKAGE"
