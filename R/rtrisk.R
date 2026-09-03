#' Randomization test for binary outcomes
#'
#' This function performs randomization tests for binary outcomes
#' in randomized controlled trials. It supports the risk difference,
#' log risk ratio, and log odds ratio.
#'
#' @inheritParams rtrmst
#' @param response A numeric vector indicating the binary outcome
#'   (`1` = event, `0` = no event).
#' @param cform A formula specifying covariates to be adjusted for in the
#'   analysis (e.g., `~ c1 + c2 + c3`).
#'   If unspecified, `cform` defaults to `rform`.
#' @param family A character string specifying the regression model and
#'   estimand. Options include:
#'   * `"gaussian"`: risk difference using linear regression.
#'   * `"poisson"`: log risk ratio using modified Poisson regression.
#'   * `"binomial"`: log odds ratio using logistic regression.
#'
#' @return An object of class \code{rtrisk} containing the observed analysis
#'   results, re-randomization test results, analysis configuration, and input
#'   data.
#'
#' @examples
#' set.seed(12345)
#' n <- 50
#'
#' # Generate covariates and treatment assignment
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
#' covdf <- data.frame(c1, c2, c3)
#'
#' trt0 <- sbrand(
#'   ~ c1 + c2 + c3,
#'   data = covdf,
#'   narm = 2,
#'   bsize = 2
#' )$trt
#'
#' # Generate binary outcome
#' h0 <- 0.3
#' beta <- 0.1
#' r <- 0.1
#' prob <- h0 + beta * trt0 + r * c1 + r * c2 + r * c3
#' outcome <- rbinom(n = n, size = 1, prob = prob)
#'
#' # Randomization test for the log risk ratio
#' a1 <- rtrisk(
#'   response = outcome,
#'   trt0 = trt0,
#'   covdf = covdf,
#'   rand = "strblock",
#'   rform = ~ c1 + c2 + c3,
#'   family = "poisson",
#'   bsize = 2,
#'   alternative = "greater",
#'   m = 100
#' )
#' print(a1)
#'
#' @export
rtrisk <- function(response, trt0, covdf, rform, cform = NULL, m = 10000,
                   rand = c(
                     "simple", "permutation", "strblock", "minimization"
                   ),
                   test = c("score", "wald", "naive"),
                   p = NULL, bsize = NULL,
                   family = c("gaussian", "poisson", "binomial"),
                   alternative = c("greater", "less", "two_sided"),
                   beta0 = 0,
                   seed = 123,
                   cores = 1) {
  rand <- match.arg(rand)
  alternative <- match.arg(alternative)
  family <- match.arg(family)
  test <- match.arg(test)

  if (sum(trt0 == 1) == 0 || sum(trt0 == 0) == 0) {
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

  set.seed(seed)
  rcov <- covdf[, all.vars(rform), drop = FALSE]
  n <- length(response)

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
    trt0 = trt0,
    covdf = covdf
  )

  trt1 <- gentrt(
    rand = rand, trt0 = trt0, cov = rcov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )

  fit0 <- risk(
    arm = trt0,
    family = family,
    beta0 = NULL,
    response = response,
    covdf = covdf,
    cform = cform
  )

  if (test == "score") {
    fit0_nc <- risk(arm = trt0, family = family,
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
      trt1,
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
      X = trt1,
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
