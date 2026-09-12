#' Simulated survival dataset
#'
#' A simulated randomized controlled trial dataset for illustrating
#' randomization-based inference for survival outcomes.
#'
#' @format A data frame with 100 rows and 6 variables:
#' \describe{
#'   \item{time}{Observed survival or censoring time.}
#'   \item{event}{Event indicator; 1 for an event and 0 for censoring.}
#'   \item{trt0}{Treatment indicator.}
#'   \item{c1}{Binary baseline covariate.}
#'   \item{c2}{Binary baseline covariate.}
#'   \item{c3}{Binary baseline covariate.}
#' }
#'
#' @source Simulated data.
"ex_surv"

#' Simulated binary dataset
#'
#' A simulated randomized controlled trial dataset for illustrating
#' randomization-based inference for binary outcomes.
#'
#' @format A data frame with 100 rows and 5 variables:
#' \describe{
#'   \item{response}{Binary outcome; 1 for an event and 0 for no event.}
#'   \item{trt0}{Treatment indicator.}
#'   \item{c1}{Binary baseline covariate.}
#'   \item{c2}{Binary baseline covariate.}
#'   \item{c3}{Binary baseline covariate.}
#' }
#'
#' @source Simulated data.
"ex_bin"
