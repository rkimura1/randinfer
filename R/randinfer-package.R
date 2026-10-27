#' Randomization-Based Inference for Randomized Controlled Trials
#'
#' @description
#' The \code{randinfer} package provides randomization-based inference for
#' randomized controlled trials. It performs randomization tests for
#' the log hazard ratio, restricted mean survival time difference (dRMST),
#' stratified pooled dRMST, risk difference (RD), log risk ratio (log-RR),
#' and log odds ratio (log-OR). It also constructs randomization-based
#' confidence intervals.
#'
#' Re-randomized treatment assignments can be generated according to simple
#' randomization, stratified block randomization, or minimization. Permutation
#' tests are also supported. Parallel processing using multiple CPU cores is
#' supported for randomization tests.
#'
#' Main functions include:
#' * [rtloghr()]: randomization test for the log hazard ratio.
#' * [rtrmst()]: randomization test for the dRMST.
#' * [rtrmst_str()]: randomization test for the stratified pooled dRMST.
#' * [rtrisk()]: randomization test for binary outcomes.
#' * [rbci()]: constructs randomization-based confidence intervals.
#' * [psrand()]: generates treatment assignments using the Pocock-Simon
#'   minimization method with a fast C++ implementation.
#'
#' @author
#' Ryusei Kimura, Kengo Nagashima, Shogo Nomura
#'
#' @name randinfer-package
#' @rdname randinfer-package
#' @docType package
#' @keywords package
#'
#' @importFrom survival Surv strata
#' @importFrom stats offset
#' @importFrom Rcpp evalCpp
#' @useDynLib randinfer, .registration = TRUE
"_PACKAGE"

ignore_unused_imports <- function() {
  rlang::abort
}
