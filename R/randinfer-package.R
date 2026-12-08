#' @details
#' Main functions include:
#' * [rtloghr()]: randomization test for the log hazard ratio.
#' * [rtrmst()]: randomization test for the difference or log ratio of RMST.
#' * [rtrmst_str()]: randomization test for the stratified pooled difference
#'   in RMST.
#' * [rtrisk()]: randomization test for binary outcomes (risk difference,
#'   log risk ratio, and log odds ratio).
#' * [rbci()]: constructs randomization-based confidence intervals.
#' * [psrand()]: generates treatment assignments using the Pocock-Simon
#'   minimization method.
#' * [sbrand()]: generates treatment assignments using stratified permuted
#'   block randomization.
#'
#' @importFrom survival Surv strata
#' @importFrom stats offset
#' @importFrom Rcpp evalCpp
#' @useDynLib randinfer, .registration = TRUE
"_PACKAGE"

utils::globalVariables(".weight")

ignore_unused_imports <- function() {
  rlang::abort
}
