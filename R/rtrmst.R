#' Randomization test for restricted mean survival time difference (dRMST)
#'
#' This function performs randomization tests for the difference in restricted
#' mean survival time (dRMST) in randomized controlled trials.
#' The dRMST is estimated using inverse probability of censoring weighting
#' (IPCW) regression based on Tian et al. (2014), with optional covariate
#' adjustment.
#'
#' @param time A numeric vector indicating survival time.
#' @param event A numeric vector indicating event status
#'   (`1` = event, `0` = censored).
#' @param trt0 A numeric vector indicating the treatment assignment
#'   (`1` = test group, `0` = control group).
#' @param covdf A data.frame containing variables used for randomization
#'   and/or analysis.
#' @param rform A formula specifying the randomization factors
#'   (e.g., `~ c1 + c2 + c3`).
#' @param cform A formula specifying variables used in the regression model
#'   (e.g., `~ c1 + c2 + c3`). If unspecified, `cform` defaults to `rform`.
#' @param m An integer specifying the number of re-randomizations to perform
#'   (default is `10000`).
#' @param rand A character string specifying the randomization method used to
#'   generate re-randomized treatment assignments. Options include:
#'   `"simple"` (default), `"permutation"`, `"strblock"`, and `"minimization"`.
#' @param test A character string specifying the test statistic. Options include:
#'   `"score"`, `"wald"`, and `"naive"`.
#' @param p A numeric value in the interval (0, 1] specifying the allocation
#'   probability for reducing total imbalance under minimization.
#'   This argument is used only when `rand = "minimization"`.
#' @param bsize A positive integer or a vector of positive integers specifying
#'   the block size(s). If a vector is provided, the block size for each block
#'   is randomly chosen from the vector. The actual block size is calculated as
#'   `2 * bsize`. This argument is used only when `rand = "strblock"`.
#' @param alternative A character string specifying the alternative hypothesis.
#'   Options include:
#'   * `"greater"`: upper one-sided test.
#'   * `"less"`: lower one-sided test.
#'   * `"two_sided"`: two-sided test.
#' @param beta0 A numeric value specifying the hypothesized value of the
#'   estimand under the null hypothesis (default is `0`).
#' @param tau A numeric value specifying the truncation time for RMST
#'   calculation.
#' @param handling_rerand A character string specifying how to handle cases
#'   where RMST cannot be computed in re-randomized datasets. Options include:
#'   * `"extend_to_tau"`: extend the right tail of the Kaplan-Meier curve
#'     horizontally to `tau`.
#'   * `"switch_to_event"`: switch the last censored observation to an event.
#' @param handling_obs A character string specifying how to handle cases
#'   where RMST cannot be computed in the observed dataset. Options include:
#'   * `"none"`: do not apply any special handling and return an error if
#'     RMST cannot be computed.
#'   * `"extend_to_tau"`: extend the right tail of the Kaplan-Meier curve
#'     horizontally to `tau`.
#'   * `"switch_to_event"`: switch the last censored observation to an event.
#' @param seed An integer seed for reproducibility (default is `123`).
#' @param cores Number of CPU cores used for re-randomization analyses.
#'   The default is `1`, corresponding to sequential computation.
#' @param by_arm Logical; if `TRUE`, the censoring distribution is estimated
#'   separately within each treatment arm. If `FALSE`, a common censoring
#'   distribution is estimated using both treatment arms.
#' @param timefix Logical; if `TRUE`, `survival::survfit()` adjudicates near
#'   ties caused by floating-point roundoff. Use `FALSE` for continuously
#'   generated simulation times that should remain distinct.
#'
#' @return An object of class \code{rtrmst} containing the observed analysis
#'   results, re-randomization test results, analysis configuration, and input
#'   data.
#'
#' @references
#' Tian L, Zhao L, and Wei LJ (2014).
#' Predicting the restricted mean event time with the subject's baseline
#' covariates in survival analysis.
#' \emph{Biostatistics.}
#' \strong{15}(2): 222-233.
#' \url{https://doi.org/10.1093/biostatistics/kxt050}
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
#' beta0 <- -0.5
#' beta1 <- -0.5
#' r <- -0.5
#' eps <- 0
#' lam0 <- 0.4 * exp(beta0 * trt0 + r * c1 + r * c2 + r * c3)
#' lam1 <- 0.4 * exp(beta1 * trt0 + r * c1 + r * c2 + r * c3)
#' x <- rexp(n, rate = 1)
#' etime <- numeric(n)
#'
#' for (j in 1:n) {
#'   if (x[j] <= lam0[j] * eps) {
#'     etime[j] <- x[j] / lam0[j]
#'   } else {
#'     etime[j] <- eps + (x[j] - lam0[j] * eps) / lam1[j]
#'   }
#' }
#'
#' ctime <- runif(n, min = 20, max = 40)
#' outcome <- ifelse(ctime < etime, ctime, etime)
#' event <- ifelse(ctime < etime, 0, 1)
#'
#' a1 <- rtrmst(
#'   time = outcome,
#'   event = event,
#'   trt0 = trt0,
#'   covdf = covdf,
#'   rand = "minimization",
#'   p = 0.7,
#'   m = 100,
#'   rform = ~ c1 + c2 + c3,
#'   tau = 30
#' )
#'
#' print(a1)
#'
#' @export
rtrmst <- function(time, event, trt0, covdf,
                   rform, cform = NULL, m = 10000,
                   rand = c(
                     "simple", "permutation", "strblock", "minimization"
                   ),
                   test = c("score", "wald", "naive"),
                   p = NULL, bsize = NULL,
                   alternative = c("greater", "less", "two_sided"),
                   beta0 = 0,
                   tau,
                   handling_rerand = c(
                     "extend_to_tau", "switch_to_event"
                   ),
                   handling_obs = c(
                     "none", "extend_to_tau", "switch_to_event"
                   ),
                   seed = 123,
                   cores = 1,
                   by_arm = TRUE, timefix = TRUE) {
  rand <- match.arg(rand)
  alternative <- match.arg(alternative)
  handling_obs <- match.arg(handling_obs)
  handling_rerand <- match.arg(handling_rerand)
  test <- match.arg(test)

  if (!is.logical(timefix) || length(timefix) != 1 || is.na(timefix)) {
    cli::cli_abort("`timefix` must be a single `TRUE` or `FALSE` value.")
  }
  if (!is.numeric(tau) || length(tau) != 1) {
    cli::cli_abort("`tau` must be a single numeric value.")
  }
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
  n <- length(time)

  config <- list(
    rand = rand,
    p = if (!is.null(p)) p else NA_real_,
    bsize = if (!is.null(bsize)) bsize else NA_real_,
    rform = rform,
    cform = cform,
    tau = tau,
    handling_obs = handling_obs,
    handling_rerand = handling_rerand,
    m = m,
    test = test,
    by_arm = by_arm,
    timefix = timefix,
    alternative = alternative,
    beta0 = beta0,
    seed = seed,
    cores = cores
  )

  input <- list(
    time = time,
    event = event,
    trt0 = trt0,
    covdf = covdf
  )

  trt1 <- gentrt(
    rand = rand, trt0 = trt0, cov = rcov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )

  check0 <- check_rmst(
    time = time, event = event, arm = trt0, tau = tau,
    handling = handling_obs
  )
  tmp_time0 <- check0$time
  tmp_event0 <- check0$event
  tmp_tau0 <- check0$tau

  fit0 <- ipcw(
    time = tmp_time0, event = tmp_event0, arm = trt0,
    beta0 = NULL, covdf = covdf, tau = tmp_tau0,
    by_arm = by_arm, cform = cform, timefix = timefix
  )

  if (test == "score") {
    fit0_nc <- ipcw(
      time = tmp_time0, event = tmp_event0, arm = trt0,
      beta0 = beta0, covdf = covdf, tau = tmp_tau0,
      by_arm = by_arm, cform = cform, timefix = timefix
    )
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
      stat_rtrmst,
      beta0 = 0,
      input = input,
      config = config,
      handling = handling_rerand
    )

  } else {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    res1 <- parallel::parApply(
      cl = cl,
      X = trt1,
      MARGIN = 2,
      FUN = stat_rtrmst,
      beta0 = 0,
      input = input,
      config = config,
      handling = handling_rerand
    )
  }

  rt <- calcpval(
    stat_obs = res0$stat,
    stat_rdist = res1
  )

  out <- list(
    estimand = "dRMST",
    res0 = res0,
    rt = rt,
    config = config,
    input = input
  )

  class(out) <- "rtrmst"
  out
}
