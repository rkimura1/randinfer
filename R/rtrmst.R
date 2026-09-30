#' Randomization test for restricted mean survival time (RMST)
#'
#' This function performs randomization tests for the difference or ratio
#' of RMSTs in randomized controlled trials.
#' The RMST is estimated using inverse probability of censoring weighting
#' (IPCW) regression based on Tian et al. (2014), with optional covariate
#' adjustment.
#'
#' @param time A numeric vector indicating survival time.
#' @param event A numeric vector indicating event status
#'   (`1` = event, `0` = censored).
#' @param trt A numeric vector indicating the treatment assignment
#'   (`1` = test group, `0` = control group).
#' @param covdf A data.frame containing variables used for randomization
#'   and/or analysis. Randomization stratification factors specified in
#'   `rform` may be supplied as a factor, character, integer, or
#'   integer-valued numeric variable.
#' @param tau A numeric value specifying the truncation time for RMST
#'   calculation.
#' @param estimand A character string specifying the RMST estimand.
#'   Options include:
#'   * `"dRMST"`: difference in RMSTs (test group minus control group).
#'   * `"log-rRMST"`: ratio of RMSTs (test group divided by control group).
#'     Inference is performed on the log-ratio scale.
#' @param rform A formula specifying the randomization factors
#'   (e.g., `~ c1 + c2 + c3`).
#' @param cform A formula specifying variables used in the regression model
#'   (e.g., `~ c1 + c2 + c3`). If unspecified, `cform` defaults to `rform`.
#' @param rand A character string specifying the randomization method used to
#'   generate treatment assingments for the randomization distribution.
#'   Options include:
#'   `"simple"` (default), `"permutation"`, `"strblock"`, and `"minimization"`.
#' @param p A numeric value in the interval (0, 1] specifying the allocation
#'   probability for reducing total imbalance under minimization.
#'   This argument is used only when `rand = "minimization"`.
#' @param maxdiff An integer specifying the group-size imbalance threshold
#'   under minimization. If `NULL` (default), group-size imbalance control
#'   is not applied. This argument is used only when
#'   `rand = "minimization"`.
#' @param pmaxdiff A numeric value in the interval (0, 1], specifying the
#'   allocation probability used when the group-size imbalance reaches or
#'   exceeds `maxdiff`. This argument must be specified when `maxdiff` is
#'   specified and is used only when `rand = "minimization"`.
#' @param bsize A positive integer or a vector of positive integers specifying
#'   the block size(s). If a vector is provided, the block size for each block
#'   is randomly chosen from the vector. The actual block size is calculated as
#'   `2 * bsize`. This argument is used only when `rand = "strblock"`.
#' @param m An integer specifying the number of treatment assignments generated
#'   to construct the randomization distribution (default is `10000`).
#'   If `trtmat` is passed, `m` is set to `ncol(trtmat)`.
#' @param test A character string specifying the test statistic. Options include:
#'   `"score"`, `"wald"`, and `"naive"`.
#' @param beta0 A numeric value specifying the hypothesized value of the
#'   estimand under the null hypothesis (default is `0`).
#' @param alternative A character string specifying the alternative hypothesis.
#'   Options include:
#'   * `"two_sided"`: two-sided test (default).
#'   * `"greater"`: upper one-sided test.
#'   * `"less"`: lower one-sided test.
#' @param handling_obs A character string specifying how to handle cases
#'   where RMST cannot be computed in the observed dataset. Options include:
#'   * `"none"`: do not apply any special handling and return an error if
#'     RMST cannot be computed.
#'   * `"extend_to_tau"`: extend the right tail of the Kaplan-Meier curve
#'     horizontally to `tau`.
#'   * `"switch_to_event"`: switch the last censored observation to an event.
#' @param handling_rerand A character string specifying how to handle cases
#'   where RMST cannot be computed in the randomization distribution.
#'   Options include:
#'   * `"extend_to_tau"`: extend the right tail of the Kaplan-Meier curve
#'     horizontally to `tau`.
#'   * `"switch_to_event"`: switch the last censored observation to an event.
#' @param by_arm Logical; if `TRUE`, the censoring distribution is estimated
#'   separately within each treatment arm. If `FALSE`, a common censoring
#'   distribution is estimated using both treatment arms.
#' @param timefix Logical; if `TRUE`, `survival::survfit()` adjudicates near
#'   ties caused by floating-point roundoff. Use `FALSE` for continuously
#'   generated simulation times that should remain distinct.
#' @param trtmat An optional \eqn{n \times m} numeric matrix of treatment
#'   assignments, with one row per subject and one column per
#'   re-randomization. If passed, treatment assignments for the randomization
#'   distribution are not generated internally, and `m` is set to
#'   `ncol(trtmat)`.
#' @param seed An integer seed for reproducibility (default is `123`).
#' @param cores Number of CPU cores used to compute the `m` test statistics
#'   that form the randomization distribution. The default is `1`, for which
#'   parallel computation is not used.
#'
#' @return An object of class \code{rtrmst} containing the observed analysis
#'   results, randomization test results, analysis configuration, and input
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
#' data(ex_surv)
#' covdf <- ex_surv[, c("c1", "c2", "c3")]
#'
#' # Randomization test for dRMST.
#' fit <- rtrmst(
#'   time = ex_surv$time,
#'   event = ex_surv$event,
#'   trt = ex_surv$trt,
#'   covdf = covdf,
#'   tau = 24,
#'   estimand = "dRMST",
#'   rform = ~ c1 + c2 + c3,
#'   cform = ~ c1 + c2 + c3,
#'   rand = "minimization",
#'   p = 0.7,
#'   m = 100
#' )
#' print(fit)
#'
#' @export
rtrmst <- function(time, event, trt, covdf,
                   tau,
                   estimand = c("dRMST", "log-rRMST"),
                   rform, cform = NULL,
                   rand = c(
                     "simple", "permutation", "strblock", "minimization"
                   ),
                   p = NULL,
                   maxdiff = NULL, pmaxdiff = NULL,
                   bsize = NULL,
                   m = 10000,
                   test = c("score", "wald", "naive"),
                   beta0 = 0,
                   alternative = c("two_sided", "greater", "less"),
                   handling_obs = c(
                     "none", "extend_to_tau", "switch_to_event"
                   ),
                   handling_rerand = c(
                     "extend_to_tau", "switch_to_event"
                   ),
                   by_arm = TRUE, timefix = TRUE,
                   trtmat = NULL,
                   seed = 123,
                   cores = 1) {
  estimand <- match.arg(estimand)
  rand <- match.arg(rand)
  test <- match.arg(test)
  alternative <- match.arg(alternative)
  handling_obs <- match.arg(handling_obs)
  handling_rerand <- match.arg(handling_rerand)

  if (!is.logical(timefix) || length(timefix) != 1 || is.na(timefix)) {
    cli::cli_abort("`timefix` must be a single `TRUE` or `FALSE` value.")
  }
  if (!is.numeric(tau) || length(tau) != 1) {
    cli::cli_abort("`tau` must be a single numeric value.")
  }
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
  n <- length(time)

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
    estimand = estimand,
    rand = rand,
    p = if (!is.null(p)) p else NA_real_,
    maxdiff = if (!is.null(maxdiff)) maxdiff else NA_real_,
    pmaxdiff = if (!is.null(pmaxdiff)) pmaxdiff else NA_real_,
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
    trt = trt,
    covdf = covdf
  )

  if (is.null(trtmat)) {
    trtmat <- gentrtmat(
      rand = rand, trt = trt, cov = rcov, rform = rform,
      bsize = bsize, p = p,
      maxdiff = maxdiff, pmaxdiff = pmaxdiff,
      m = m
    )
  }

  check0 <- check_rmst(
    time = time, event = event, arm = trt, tau = tau,
    handling = handling_obs
  )
  tmp_time0 <- check0$time
  tmp_event0 <- check0$event
  tmp_tau0 <- check0$tau

  fit0 <- ipcw(
    time = tmp_time0, event = tmp_event0, arm = trt,
    beta0 = NULL, covdf = covdf, tau = tmp_tau0,
    estimand = estimand,
    by_arm = by_arm, cform = cform, timefix = timefix
  )

  if (test == "score") {
    fit0_nc <- ipcw(
      time = tmp_time0, event = tmp_event0, arm = trt,
      beta0 = beta0, covdf = covdf, tau = tmp_tau0,
      estimand = estimand,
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
      trtmat,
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
      X = trtmat,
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
    estimand = estimand,
    res0 = res0,
    rt = rt,
    config = config,
    input = input
  )

  class(out) <- "rtrmst"
  out
}
