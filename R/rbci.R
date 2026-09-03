#' Randomization-based confidence interval (RBCI)
#'
#' This function constructs confidence intervals by inverting randomization
#' tests. Score-based RBCIs provide a unified framework applicable to
#' a broad range of outcome types and estimands,
#' as proposed by Kimura et al. (in preparation).
#' The function can be applied to objects returned by \code{rtloghr},
#' \code{rtrmst}, \code{rtrmst_str}, and \code{rtrisk}.
#'
#' @param data An object returned by \code{rtloghr}, \code{rtrmst},
#'   \code{rtrmst_str}, or \code{rtrisk}.
#' @param tech A character string specifying the method used to construct
#'   the confidence interval. Options include:
#'   * `"grid"`: invert the randomization test over a grid of hypothesized
#'     values (default).
#'   * `"bisection"`: search for the confidence limits using the bisection
#'     method, following Luo et al. (2021). This method assumes monotonicity
#'     of the one-sided p-value functions within the search range.
#'   * `"quantile"`: construct the confidence interval using a quantile of the
#'     studentized re-randomization distribution, extending the permutation-based
#'     RMST confidence interval of Ditzhaus et al. (2023) to the estimands
#'     supported by this package. This option is available only for Wald-based
#'     inference.
#' @param range A numeric vector of length two specifying the lower and upper
#'   limits of the search range. This argument is used for
#'   `tech = "grid"` and `tech = "bisection"` (default is `c(-2, 2)`).
#' @param ngrid An integer specifying the number of grid points used when
#'   `tech = "grid"` (default is `501`).
#' @param conf_level A numeric value specifying the confidence level
#'   (default is `0.95`).
#' @param tol A positive numeric value specifying the convergence tolerance
#'   for the bisection method (default is `0.001`).
#'
#' @return An object of class \code{rbci} containing the point estimate,
#'   confidence limits, confidence level, test and search methods, and
#'   information from the confidence interval search.
#'
#' @references
#' Luo X, Dasgupta T, Xie M, and Liu RY (2021).
#' Leveraging the Fisher randomization test using confidence distributions:
#' Inference, combination and fusion learning.
#' \emph{Journal of the Royal Statistical Society: Series B.}
#' \strong{83}: 777-797.
#' \url{https://doi.org/10.1111/rssb.12429}
#'
#' Ditzhaus M, Yu M, and Xu J (2023).
#' Studentized permutation method for comparing two restricted mean survival
#' times with small sample from randomized trials.
#' \emph{Statistics in Medicine.}
#' \strong{42}(13): 2226-2240.
#' \url{https://doi.org/10.1002/sim.9720}
#'
#' @examples
#' set.seed(12345)
#' n <- 100
#'
#' # Generate covariates and treatment assignment
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
#' covdf <- data.frame(c1, c2, c3)
#'
#' trt0 <- psrand(
#'   ~ c1 + c2 + c3,
#'   data = covdf,
#'   narm = 2,
#'   p = 0.7
#' )
#'
#' # Simulate survival time
#' beta <- -0.5
#' r <- -0.5
#' rate <- 0.4 * exp(beta * trt0 + r * c1 + r * c2 + r * c3)
#' etime <- rexp(n, rate = rate)
#' ctime <- runif(n, min = 20, max = 40)
#' time <- pmin(etime, ctime)
#' event <- as.integer(etime <= ctime)
#'
#' # Randomization test for log-HR
#' fit <- rtloghr(
#'   time = time,
#'   event = event,
#'   trt0 = trt0,
#'   covdf = covdf,
#'   rform = ~ c1 + c2 + c3,
#'   rand = "minimization",
#'   p = 0.7,
#'   m = 100,
#'   test = "wald"
#' )
#'
#' # Randomization-based confidence interval using grid search
#' ci <- rbci(
#'   fit,
#'   tech = "grid",
#'   range = c(-2, 2),
#'   ngrid = 101,
#'   conf_level = 0.95
#' )
#'
#' print(ci)
#'
#' @export
rbci <- function(data, tech = c("grid", "bisection", "quantile"),
                 range = c(-2, 2), ngrid = 501, conf_level = 0.95,
                 tol = 0.001) {
  tech <- match.arg(tech)

  if (tech == "grid") {
    tmp <- rbci_grid(
      x = data,
      range = range,
      ngrid = ngrid,
      conf_level = conf_level
    )

  } else if (tech == "bisection") {
    tmp <- rbci_bisection(x = data,
                          range = range,
                          conf_level = conf_level,
                          tol = tol)
  } else if (tech == "quantile") {
    tmp <- rbci_quantile(x = data, conf_level = conf_level)
  } else {
    cli::cli_abort("Unsupported tech.")
  }

  out <- list(
    estimand = data$estimand,
    conf_level = conf_level,
    m = data$config$m,
    estimate = data$res0$est,
    ci = tmp$ci,
    range = range,
    tol = tol,
    tech = tech,
    test = data$config$test,
    search = tmp,
    call = match.call()
  )

  class(out) <- "rbci"
  out
}
