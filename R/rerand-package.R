#' @title Re-randomization Tests for Survival Outcome
#'
#' @description
#' The `rerand` package provides functions for conducting superiority and non-inferiority
#' tests for survival outcomes in randomized controlled trials using the minimization method.
#' Test statistics include RMST differences, log-rank scores, and hazard ratios.
#'
#' This package provides following functions:
#' \itemize{
#'   \item \code{\link{trtps}}: generates assignments based on Pocock-Simon covariate-adaptive randomization.
#'   \item \code{\link{sbrand}} : generates treatment assignments based on stratified block randomization.
#'   \item \code{\link{rerandtest}}: performs randomization test for survival outcome.
#'   \item \code{\link{rt_cate}}: performs randomization test for categorical outcome.
#'   \item \code{\link{rbci}}: provides randomization-based confidence interval for survival outcome.
#' }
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
#' \emph{BMC Med Res Methodol.}
#' \strong{24}(1)
#' \url{https://bmcmedresmethodol.biomedcentral.com/articles/10.1186/s12874-024-02295-2}
#'
#' @seealso
#' \code{\link[nph]{logrank.test}},
#' \code{\link{survival}},
#' \code{\link[survRM2]{rmst2}},
#' \code{\link[rqlm]{rqlm}}
#'
#' @importFrom nph logrank.test
#' @importFrom survival Surv survfit coxph strata
#' @importFrom survRM2 rmst2
#' @importFrom Rcpp evalCpp
#' @importFrom stats model.frame model.matrix terms glm as.formula reformulate
#' @import rqlm

"_PACKAGE"
