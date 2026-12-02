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
#' @param effect A character string specifying the RMST effect measure.
#'   Options include:
#'   * `"dRMST"`: difference in RMSTs (test group minus control group).
#'   * `"log-rRMST"`: log ratio of RMSTs (test group divided by control group).
#' @param rform A formula specifying the randomization factors
#'   (e.g., `~ c1 + c2`). This argument is not used for
#'   `rand = "simple"` or `"permutation"` and defaults to `NULL`.
#'   For `rand = "strblock"`, `~ 1` specifies unstratified
#'   permuted block randomization, whereas `NULL` is not allowed.
#'   For `rand = "minimization"`, at least one factor is required;
#'   neither `NULL` nor `~ 1` is allowed.
#'   Interaction terms are not supported.
#' @param cform A formula specifying variables used in the regression model
#'   (e.g., `~ c1 + c2 + c3`). Use `~ 1` for no covariate adjustment.
#' @param rand A character string specifying the randomization method used to
#'   generate treatment assignments for the randomization distribution.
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
#' @param beta0 A numeric value specifying the null value of the
#'   effect measure (default is `0`).
#' @param alternative A character string specifying the alternative hypothesis.
#'   Options include:
#'   * `"two_sided"`: two-sided test (default).
#'   * `"greater"`: upper one-sided test.
#'   * `"less"`: lower one-sided test.
#' @param tail_obs Tail-handling rules for the observed dataset
#'   (default is `"none"`).
#'   A single rule applies to both case 1 and case 2. Alternatively,
#'   a named vector `c(case1 = ..., case2 = ...)` can specify separate rules.
#'   The cases are defined separately for each arm:
#'   * Case 1: the largest observed time in an arm is censored before `tau`,
#'     with at least one observed event. RMST estimation using IPCW
#'     regression is possible without tail handling.
#'   * Case 2: all observations in an arm are censored before `tau`.
#'     RMST estimation using IPCW regression is not possible without
#'     tail handling.
#'
#'   The handling methods are adapted from Horiguchi and Uno (2020).
#'   * `"none"`: do not modify the data (an error is returned
#'     for case 2).
#'   * `"extend_to_tau"`: extend the last censored observation to `tau`.
#'   * `"switch_to_event"`: change the last censored observation to an event.
#' @param tail_rerand Tail-handling rules used when constructing the
#'   randomization distribution (default is `"none"`).
#'   The format and available rules are the same as for `tail_obs`.
#'   If case 2 occurs without tail handling, an error is returned.
#' @param by_arm Logical; if `TRUE`, the censoring distribution is estimated
#'   separately within each treatment arm. If `FALSE`, a common censoring
#'   distribution is estimated using both treatment arms.
#' @param timefix Logical; if `TRUE`, near ties caused by floating-point
#'   roundoff are adjusted using `survival::aeqSurv()` before case
#'   classification and tail handling. The resulting times are used
#'   throughout the analysis. Use `FALSE` for continuously generated
#'   simulation times that should remain distinct.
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
#' @section Missing data:
#'   Missing values are not allowed in `trt`, `trtmat`, or randomization
#'   factors used to generate treatment assignments internally.
#'   Subjects with missing outcomes (`response`, or either `time` or `event`)
#'   or analysis variables specified by `cform` (`sform` for [rtrmst_str()])
#'   are excluded from the calculation of test statistics.
#'
#'   Treatment assignments used to construct the randomization distribution
#'   are generated for all subjects, including those excluded from the analysis.
#'   Test statistics are then calculated using only complete cases.
#'   If `trtmat` is supplied, it must include all subjects.
#'
#' @return An object of class \code{rtrmst} containing the observed analysis
#'   results, randomization test results, analysis configuration, and input
#'   data restricted to complete cases, and a complete-case indicator.
#'
#' @references
#' Tian L, Zhao L, and Wei LJ (2014).
#' Predicting the restricted mean event time with the subject's baseline
#' covariates in survival analysis.
#' \emph{Biostatistics.}
#' \strong{15}(2): 222-233.
#' \url{https://doi.org/10.1093/biostatistics/kxt050}
#'
#' Horiguchi M and Uno H (2020).
#' On permutation tests for comparing restricted mean survival time
#' with small sample from randomized trials.
#' \emph{Statistics in Medicine.}
#' \strong{39}(20): 2655-2670.
#' \url{https://doi.org/10.1002/sim.8565}
#'
#' @examples
#' data(ex_surv)
#' covdf <- ex_surv[, c("c1", "c2", "c3")]
#'
#' # Randomization test for IPCW-based dRMST.
#' fit <- rtrmst(
#'   time = ex_surv$time,
#'   event = ex_surv$event,
#'   trt = ex_surv$trt,
#'   covdf = covdf,
#'   tau = 24,
#'   effect = "dRMST",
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
                   effect = c("dRMST", "log-rRMST"),
                   rform = NULL, cform,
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
                   tail_obs = c(
                     "none", "extend_to_tau", "switch_to_event"
                   ),
                   tail_rerand = c(
                     "none", "extend_to_tau", "switch_to_event"
                   ),
                   by_arm = TRUE, timefix = TRUE,
                   trtmat = NULL,
                   seed = 123,
                   cores = 1) {
  effect <- match.arg(effect)
  rand <- match.arg(rand)
  test <- match.arg(test)
  alternative <- match.arg(alternative)

  check_missing(trt = trt, trtmat = trtmat)

  if (!is.numeric(tau) || length(tau) != 1) {
    cli::cli_abort("`tau` must be a single numeric value.")
  }

  if (length(cores) != 1L ||
      is.na(cores) ||
      cores < 1 ||
      cores != as.integer(cores)) {
    cli::cli_abort("{.arg cores} must be a positive integer.")
  }
  cores <- as.integer(cores)

  rform <- check_rform(rform, rand)

  tail_obs <- check_tail_args(tail_obs, "tail_obs")
  tail_rerand <- check_tail_args(tail_rerand, "tail_rerand")

  input <- list(
    time = time,
    event = event,
    trt = trt,
    covdf = covdf
  )

  prep_cc <- prepare_cc(input, cform)
  ccdata <- prep_cc$ccdata
  ccflag <- prep_cc$ccflag

  check0 <- prepare_rmst(
    time = ccdata$time, event = ccdata$event, arm = ccdata$trt,
    tau = tau, tail = tail_obs, timefix = timefix
  )

  if (check0$case[1] == 4) {
    cli::cli_abort("No subjects are included in arm=0.")
  } else if (check0$case[2] == 4) {
    cli::cli_abort("No subjects are included in arm=1.")
  }
  if (tail_obs["case2"] == "none" && any(check0$case == 2)) {
    arm_txt <- if (all(check0$case == 2)) {
      "both arms"
    } else if (check0$case[1] == 2) {
      "arm=0"
    } else {
      "arm=1"
    }

    cli::cli_abort(c(
      paste("All subjects in", arm_txt, "are censored before `tau`."),
      "i" = "Consider using a smaller `tau` or specifying `tail_obs`."
    ))
  }

  if (all(check0$case %in% 1:3)) {
    cli::cli_warn(c(
      "The largest observed time in both arms is smaller than `tau`.",
      "i" = "Consider using a smaller `tau`."
    ))
  } else if (any(check0$case == 1) && tail_obs["case1"] == "none") {
    arm_txt <- if (check0$case[1] == 1) "arm=0" else "arm=1"

    cli::cli_warn(c(
      paste(
        "The largest observed time in", arm_txt,
        "is censored and smaller than `tau`."
      ),
      "i" = "Consider using a smaller `tau` or specifying `tail_obs`."
    ))
  }

  if (is.null(trtmat)) {
    set.seed(seed)
  }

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
    effect = effect,
    rand = if (is.null(trtmat)) rand else "trtmat",
    p = if (!is.null(p)) p else NA_real_,
    maxdiff = if (!is.null(maxdiff)) maxdiff else NA_real_,
    pmaxdiff = if (!is.null(pmaxdiff)) pmaxdiff else NA_real_,
    bsize = if (!is.null(bsize)) bsize else NA_real_,
    rform = rform,
    cform = cform,
    tau = tau,
    tail_obs = tail_obs,
    tail_rerand = tail_rerand,
    m = m,
    test = test,
    by_arm = by_arm,
    timefix = timefix,
    alternative = alternative,
    beta0 = beta0,
    seed = seed,
    cores = cores
  )

  if (is.null(trtmat)) {
    trtmat <- gentrtmat(
      rand = rand, trt = trt, covdf = covdf, rform = rform,
      bsize = bsize, p = p,
      maxdiff = maxdiff, pmaxdiff = pmaxdiff,
      m = m
    )
  }

  trtmat <- trtmat[ccflag, , drop = FALSE]

  tmp_time0 <- check0$time
  tmp_event0 <- check0$event
  tmp_tau0 <- check0$tau

  fit0 <- ipcw(
    time = tmp_time0, event = tmp_event0, arm = ccdata$trt,
    beta0 = NULL, covdf = ccdata$covdf, tau = tmp_tau0,
    effect = effect,
    by_arm = by_arm, cform = cform
  )

  if (test == "score") {
    fit0_nc <- ipcw(
      time = tmp_time0, event = tmp_event0, arm = ccdata$trt,
      beta0 = beta0, covdf = ccdata$covdf, tau = tmp_tau0,
      effect = effect,
      by_arm = by_arm, cform = cform
    )
    stat <- robust_score(fit0_nc)$zscore
  } else if (test == "wald") {
    stat <- (fit0$est - beta0) / fit0$se_robust
  } else if (test == "naive") {
    stat <- fit0$est - beta0
  }

  if (!is.finite(stat)) {
    cli::cli_abort(
      "The observed test statistic is not finite."
    )
  }

  res0 <- list(est = fit0$est, se_robust = fit0$se_robust, stat = stat)

  if (cores == 1) {
    res1 <- apply(
      trtmat,
      2,
      stat_rtrmst,
      beta0 = 0,
      input = ccdata,
      config = config,
      tail = tail_rerand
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
      input = ccdata,
      config = config,
      tail = tail_rerand
    )
  }

  rt <- calcpval(
    stat_obs = res0$stat,
    stat_rdist = res1
  )

  out <- list(
    effect = effect,
    res0 = res0,
    rt = rt,
    rmst_case = check0$case,
    config = config,
    input = ccdata,
    ccflag = ccflag
  )

  class(out) <- "rtrmst"
  out
}
