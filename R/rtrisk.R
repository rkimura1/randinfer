#' Randomization test for binary outcomes
#'
#' This function performs randomization tests for binary outcomes
#' in randomized controlled trials. It supports the risk difference,
#' log risk ratio, and log odds ratio.
#'
#' @inheritParams rtrmst
#' @param response A numeric vector indicating the binary outcome
#'   (`1` = event, `0` = no event).
#' @param family A character string specifying the regression model and
#'   estimand. Options include:
#'   * `"gaussian"`: risk difference using modified least-squares regression.
#'   * `"poisson"`: log risk ratio using modified Poisson regression.
#'   * `"binomial"`: log odds ratio using logistic regression.
#'
#' @return An object of class \code{rtrisk} containing the observed analysis
#'   results, randomization test results, analysis configuration, and input
#'   data.
#'
#' @examples
#' data(ex_bin)
#' covdf <- ex_bin[, c("c1", "c2", "c3")]
#'
#' # Randomization test for log risk ratio.
#' fit <- rtrisk(
#'   response = ex_bin$response,
#'   trt = ex_bin$trt,
#'   covdf = covdf,
#'   rform = ~ c1 + c2 + c3,
#'   cform = ~ c1 + c2 + c3,
#'   family = "poisson",
#'   rand = "strblock",
#'   bsize = 2,
#'   m = 100
#' )
#' print(fit)
#'
#' @export
rtrisk <- function(response, trt, covdf,
                   rform, cform = NULL,
                   family = c("gaussian", "poisson", "binomial"),
                   rand = c(
                     "simple", "permutation", "strblock", "minimization"
                   ),
                   p = NULL, bsize = NULL,
                   m = 10000,
                   test = c("score", "wald", "naive"),
                   beta0 = 0,
                   alternative = c("two_sided", "greater", "less"),
                   trtmat = NULL,
                   seed = 123,
                   cores = 1) {
  rand <- match.arg(rand)
  family <- match.arg(family)
  test <- match.arg(test)
  alternative <- match.arg(alternative)

  if (sum(trt == 1) == 0 || sum(trt == 0) == 0) {
    cli::cli_abort("at least one group does not contain any subjects.")
  }
  if (length(cores) != 1L ||
      is.na(cores) ||
      cores < 1 ||
      cores != as.integer(cores)) {
    cli::cli_abort("{.arg cores} must be a positive integer.")
  }
  cores <- as.integer(cores)

  if (is.null(cform)) {
    cform <- rform
  }

  if (is.null(trtmat)) {
    set.seed(seed)
  }

  rcov <- covdf[, all.vars(rform), drop = FALSE]
  n <- length(response)

  if (!is.null(trtmat)) {
    if (!is.matrix(trtmat)) {
      cli::cli_abort("`trtmat` must be a matrix.")
    }
    if (nrow(trtmat) != n) {
      cli::cli_abort(
        "`trtmat` must have the same number of rows as subjects."
      )
    }

    m <- ncol(trtmat)
  }

  config <- list(
    rand = rand,
    p = if (!is.null(p)) p else NA_real_,
    bsize = if (!is.null(bsize)) bsize else NA_real_,
    rform = rform,
    cform = cform,
    family = family,
    m = m,
    test = test,
    alternative = alternative,
    beta0 = beta0,
    seed = seed,
    cores = cores
  )

  input <- list(
    response = response,
    trt = trt,
    covdf = covdf
  )

  if (is.null(trtmat)) {
    trtmat <- gentrt(
      rand = rand, trt = trt, cov = rcov, rform = rform,
      bsize = bsize, p = p, m = m
    )
  }

  fit0 <- risk(
    arm = trt,
    family = family,
    beta0 = NULL,
    response = response,
    covdf = covdf,
    cform = cform
  )

  if (test == "score") {
    fit0_nc <- risk(arm = trt, family = family,
                    beta0 = beta0, response = response,
                    covdf = covdf, cform = cform)
    stat <- robust_score(fit0_nc)$zscore

  } else if (test == "wald") {
    stat <- (fit0$est - beta0) / fit0$se

  } else if (test == "naive") {
    stat <- fit0$est - beta0
  }

  res0 <- list(est = fit0$est, se = fit0$se, stat = stat)

  if (cores == 1) {
    res1 <- apply(
      trtmat,
      2,
      stat_rtrisk,
      beta0 = 0,
      input = input,
      config = config
    )

  } else {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    res1 <- parallel::parApply(
      cl = cl,
      X = trtmat,
      MARGIN = 2,
      FUN = stat_rtrisk,
      beta0 = 0,
      input = input,
      config = config
    )
  }

  rt <- calcpval(
    stat_obs = res0$stat,
    stat_rdist = res1
  )

  estimand <- if (family == "gaussian") {
    "RD"
  } else if (family == "poisson") {
    "log-RR"
  } else if (family == "binomial") {
    "log-OR"
  }

  out <- list(
    estimand = estimand,
    res0 = res0,
    rt = rt,
    config = config,
    input = input
  )

  class(out) <- "rtrisk"
  out
}
