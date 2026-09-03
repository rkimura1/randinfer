#' Randomization-Based Inference for Randomized Controlled Trials
#'
#' @description
#' The \code{rerand} package provides randomization-based inference for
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
#' @name rerand-package
#' @rdname rerand-package
#' @docType package
#' @keywords package
#'
#' @references
#' Kimura R, Nomura S, Nagashima K, and Sato Y (2024).
#' Comparison between asymptotic and re-randomisation tests under
#' non-proportional hazards in a randomised controlled trial using the
#' minimisation method.
#' \emph{BMC Medical Research Methodology.}
#' \strong{24}: 166.
#' \url{https://doi.org/10.1186/s12874-024-02295-2}
#'
#' @importFrom survival Surv strata
#' @importFrom stats offset
#' @importFrom Rcpp evalCpp
#' @useDynLib rerand, .registration = TRUE
"_PACKAGE"
