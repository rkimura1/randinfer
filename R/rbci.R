#' Randomization-based confidence interval (RBCI)
#'
#' This function constructs randomization-based confidence intervals by
#' inverting randomization tests over candidate values (`tech = "grid"` or
#' `tech = "bisection"`) or, for `test = "wald"`, directly from a quantile
#' of the studentized randomization distribution (`tech = "quantile"`).
#' Confidence intervals obtained with `test = "score"` are described in a
#' manuscript in preparation.
#' The function can be applied to objects returned by [rtloghr()],
#' [rtrmst()], [rtrmst_str()], and [rtrisk()].
#'
#' @param data An object returned by [rtloghr()], [rtrmst()],
#'   [rtrmst_str()], or [rtrisk()].
#' @param tech A character string specifying the method used to construct
#'   the confidence interval. Options include:
#'   * `"grid"`: invert the randomization test over a grid of hypothesized
#'     values (default).
#'   * `"bisection"`: search for the confidence limits using the bisection
#'     method, following Luo et al. (2021). This method assumes monotonicity
#'     of the one-sided p-value functions within the search range.
#'   * `"quantile"`: construct the confidence interval using a quantile of the
#'     studentized randomization distribution, extending
#'     the permutation-based RMST confidence interval of Ditzhaus et al.
#'     (2023) to other effect measures supported by this package.
#'     This option is available only for Wald-based inference.
#' @param range A numeric vector of length two specifying the lower and upper
#'   limits of the search range. This argument must be specified for
#'   `tech = "grid"` and `tech = "bisection"`, and the point estimate must
#'   lie strictly within `range`.
#' @param ngrid An integer specifying the number of grid points used when
#'   `tech = "grid"` (default is `501`).
#' @param conf_level A numeric value specifying the confidence level
#'   (default is `0.95`).
#' @param tol A positive numeric value specifying the convergence tolerance
#'   for the bisection method (default is `0.001`).
#' @param warn_only If `TRUE`, warn and return `NA` for confidence limits
#'   instead of stopping when the search fails. Defaults to `FALSE`.
#'   Ignored for `tech = "quantile"`.
#'
#' @return An object of class `rbci` containing the point estimate,
#'   confidence limits, confidence level, test, standard error type,
#'   search methods, and information from the confidence interval search.
#'   For `tech = "grid"`, `conf_set` is a list of `lower` and `upper`
#'   endpoint pairs, one per run of consecutive accepted grid points.
#'   For other methods, `conf_set` is `NULL`.
#'
#' @references
#' Luo X, Dasgupta T, Xie M, and Liu RY (2021).
#' Leveraging the Fisher randomization test using confidence distributions:
#' Inference, combination and fusion learning.
#' \emph{Journal of the Royal Statistical Society. Series B, Statistical
#' Methodology.}
#' \strong{83}(4): 777-797.
#' \doi{10.1111/rssb.12429}
#'
#' Ditzhaus M, Yu M, and Xu J (2023).
#' Studentized permutation method for comparing two restricted mean survival
#' times with small sample from randomized trials.
#' \emph{Statistics in Medicine.}
#' \strong{42}(13): 2226-2240.
#' \doi{10.1002/sim.9720}
#'
#' @examples
#' data(ex_surv)
#' covdf <- ex_surv[, c("c1", "c2", "c3")]
#'
#' # Randomization test for log-HR.
#' set.seed(123)
#' fit <- rtloghr(
#'   time = ex_surv$time,
#'   event = ex_surv$event,
#'   trt = ex_surv$trt,
#'   covdf = covdf,
#'   rform = ~ c1 + c2 + c3,
#'   cform = ~ c1 + c2 + c3,
#'   rand = "minimization",
#'   p = 0.7,
#'   m = 100
#' )
#' print(fit)
#'
#' # Randomization-based confidence interval
#' rbci(fit, range = c(-5, 5))
#' @export
rbci <- function(data,
                 tech = c("grid", "bisection", "quantile"),
                 range = NULL, ngrid = 501,
                 conf_level = 0.95,
                 tol = 0.001,
                 warn_only = FALSE) {
  tech <- match.arg(tech)
  estimate <- data$res0$est

  if (tech == "bisection" &&
      (!is.numeric(tol) || length(tol) != 1 || !is.finite(tol) || tol <= 0)) {
    cli::cli_abort("`tol` must be a single positive finite number.")
  }

  if (tech %in% c("grid", "bisection")) {
    if (is.null(range)) {
      cli::cli_abort(
        paste0(
          '`range` must be specified for `tech = "grid"` and ',
          '`tech = "bisection"`.'
        )
      )
    }

    if (estimate <= range[1] || estimate >= range[2]) {
      cli::cli_abort(
        paste0(
          "The point estimate ({sprintf('%.3f', estimate)}) must lie ",
          "strictly within `range`."
        )
      )
    }
  }

  if (tech %in% c("grid", "bisection")) {
    tmp <- tryCatch({
      if (tech == "grid") {
        tmp <- rbci_grid(
          x = data,
          range = range,
          ngrid = ngrid,
          conf_level = conf_level,
          warn_only = warn_only
        )
      } else if (tech == "bisection") {
        tmp <- rbci_bisection(
          x = data,
          range = range,
          conf_level = conf_level,
          tol = tol,
          warn_only = warn_only
        )
      }
    }, error = function(e) {
      if (!warn_only) stop(e)
      cli::cli_warn("CI search failed: {conditionMessage(e)}")
      ci <- c(lower = NA_real_, upper = NA_real_)

      if (tech == "grid") {
        grid <- seq(range[1], range[2], length.out = ngrid)
        search <- list(grid = grid,
                       stat = rep(NA_real_, length(grid)),
                       pval = rep(NA_real_, length(grid)),
                       conf_set = list(ci))
      } else {
        search <- list(iter_upper = NA_integer_, iter_lower = NA_integer_,
                       trace_upper = list(), trace_lower = list())
      }

      c(list(ci = ci), search)
    })
  } else if (tech == "quantile") {
    tmp <- rbci_quantile(x = data, conf_level = conf_level)
  }

  out <- list(
    effect = data$effect,
    conf_level = conf_level,
    m = data$config$m,
    estimate = estimate,
    ci = tmp$ci,
    conf_set = tmp$conf_set,
    range = range,
    tol = tol,
    warn_only = warn_only,
    tech = tech,
    test = data$config$test,
    se_type = data$config$se_type,
    search = tmp,
    call = match.call()
  )

  if (length(out$conf_set) > 1) {
    cli::cli_warn(c(
      "The grid-based confidence set is disconnected."
    ))
  }

  class(out) <- "rbci"
  out
}
