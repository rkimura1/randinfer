#' Randomization test for pooled difference in restricted mean
#' survival time (dRMST)
#'
#' This function performs randomization tests for the pooled dRMST across
#' strata in randomized controlled trials.
#' Stratum-specific dRMSTs are estimated by IPCW regression or by direct
#' integration of the Kaplan--Meier curve, and combined
#' using the specified weighting method.
#'
#' @inheritParams rtrmst
#' @param method A character string specifying the method used to estimate
#'   the stratum-specific dRMST. Options include:
#'   * `"ipcw"`: IPCW regression with an identity link based on
#'     Tian et al. (2014), with the censoring distribution estimated
#'     separately within each treatment arm (default).
#'   * `"km"`: direct integration of the Kaplan--Meier estimator from 0 to `tau`
#'     in each treatment arm, with the Greenwood-type variance estimator.
#'     Only `test = "wald"` and `test = "naive"` are available.
#' @param weight A character string specifying the weighting method used to
#'   combine stratum-specific dRMST estimates. Options include:
#'   * `"n"`: stratum-size weights (default).
#'   * `"invvar"`: inverse-variance weights.
#'   * `"equal"`: equal weights.
#'   * `"mh"`: weights proportional to \eqn{n_{1s} n_{0s} / n_s}, analogous
#'     to the weighting used in Mantel-Haenszel-type stratified analyses.
#' @param sform A formula specifying the variables used to define strata
#'   for the stratified analysis. Strata are formed by combinations of the
#'   variables specified in \code{sform} (e.g., \code{~ c1 + c2}).
#'   Interaction terms and `~ 1` are not supported.
#' @param tail_obs Tail-handling rules for the observed dataset
#'   (default is `"none"`).
#'   See [rtrmst()] for the available rules.
#' @param tail_rerand Tail-handling rules for the randomization distribution
#'   (default is `"none"`).
#'   See [rtrmst()] for the available rules.
#'
#' @inheritSection rtrmst Missing data
#'
#' @return An object of class \code{rtrmst_str} containing the observed
#'   analysis results, randomization test results, stratum-specific results,
#'   analysis configuration, and input data.
#'
#' @details
#' The following five cases are distinguished for each treatment arm
#' within each stratum, based on the relationship between `tau`
#' and the largest observed time, as well as the censoring pattern:
#'
#' * Case 0: the largest observed time is greater than or equal to `tau`.
#' * Case 1: the largest observed time is censored before `tau`,
#'   with at least one observed event.
#' * Case 2: all observations are censored before `tau`.
#' * Case 3: the largest observed time is an event before `tau`.
#' * Case 4: no subjects in the treatment arm.
#'
#' Data modifications specified by `tail_obs` and `tail_rerand` are performed
#' only for cases 1 and 2.
#'
#' For the observed dataset, case 2 without tail handling results in an
#' error, whereas strata with case 4 are excluded from the pooled calculation.
#' When constructing the randomization distribution, strata with case 2
#' without tail handling or case 4 are excluded from the pooled calculation.
#' The corresponding stratum weights are set to zero.
#'
#' @examples
#' data(ex_surv)
#' covdf <- ex_surv[, c("c1", "c2", "c3")]
#'
#' # Randomization test for pooled dRMST (IPCW regression).
#' fit_ipcw <- rtrmst_str(
#'   time = ex_surv$time,
#'   event = ex_surv$event,
#'   trt = ex_surv$trt,
#'   covdf = covdf,
#'   tau = 12,
#'   rform = ~ c1 + c2 + c3,
#'   sform = ~ c1 + c2,
#'   method = "ipcw",
#'   weight = "n",
#'   rand = "minimization",
#'   p = 0.7,
#'   m = 100,
#'   test = "wald"
#' )
#' print(fit_ipcw)
#'
#' # Randomization test for pooled dRMST (Kaplan--Meier integration).
#' fit_km <- rtrmst_str(
#'   time = ex_surv$time,
#'   event = ex_surv$event,
#'   trt = ex_surv$trt,
#'   covdf = covdf,
#'   tau = 12,
#'   rform = ~ c1 + c2 + c3,
#'   sform = ~ c1 + c2,
#'   method = "km",
#'   weight = "n",
#'   rand = "minimization",
#'   p = 0.7,
#'   m = 100,
#'   test = "wald"
#' )
#' print(fit_km)
#'
#' @export
rtrmst_str <- function(time, event, trt, covdf,
                       tau,
                       rform = NULL, sform,
                       method = c("ipcw", "km"),
                       weight = c("n", "invvar", "equal", "mh"),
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
                       timefix = TRUE,
                       trtmat = NULL,
                       seed = 123,
                       cores = 1) {
  method <- match.arg(method)
  weight <- match.arg(weight)
  rand <- match.arg(rand)
  test <- match.arg(test)
  alternative <- match.arg(alternative)
  tail_obs <- check_tail_args(tail_obs, "tail_obs")
  tail_rerand <- check_tail_args(tail_rerand, "tail_rerand")

  if (method == "km" && test == "score") {
    cli::cli_abort(c(
      "`test = \"score\"` is not available for `method = \"km\"`.",
      "i" = "Use `test = \"wald\"` or `test = \"naive\"`."
    ))
  }

  check_missing(trt = trt, trtmat = trtmat)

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

  rform <- check_rform(rform, rand)

  if (any(attr(stats::terms(sform), "order") > 1)) {
    cli::cli_abort(
      "Interaction terms are not supported in `sform`."
    )
  }

  if (length(attr(stats::terms(sform), "term.labels")) == 0) {
    cli::cli_abort(
      "At least one stratification factor must be specified in `sform`."
    )
  }

  input <- list(
    time = time,
    event = event,
    trt = trt,
    covdf = covdf
  )

  prep_cc <- prepare_cc(input, sform)
  ccdata <- prep_cc$ccdata
  ccflag <- prep_cc$ccflag

  if (is.null(trtmat)) {
    set.seed(seed)
  }

  scov <- stats::model.frame(
    sform, data = ccdata$covdf, na.action = stats::na.fail
  )
  strata <- as.numeric(survival::strata(scov))
  nstrata <- max(strata)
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
    rand = if (is.null(trtmat)) rand else "trtmat",
    p = if (!is.null(p)) p else NA_real_,
    maxdiff = if (!is.null(maxdiff)) maxdiff else NA_real_,
    pmaxdiff = if (!is.null(pmaxdiff)) pmaxdiff else NA_real_,
    bsize = if (!is.null(bsize)) bsize else NA_real_,
    rform = rform,
    sform = sform,
    method = method,
    tau = tau,
    weight = weight,
    tail_obs = tail_obs,
    tail_rerand = tail_rerand,
    m = m,
    test = test,
    alternative = alternative,
    beta0 = beta0,
    timefix = timefix,
    strata = strata,
    nstrata = nstrata,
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

  fit0 <- rmst_str(
    time = ccdata$time, event = ccdata$event, arm = ccdata$trt,
    beta0 = NULL, strata = strata, ns = nstrata, tau = tau, weight = weight,
    tail = tail_obs, timefix = timefix, method = method
  )

  case_obs <- fit0$case
  nlos_obs <- fit0$nlos
  sub_estimate <- fit0$sub_est
  sub_se <- fit0$sub_se
  ws_obs <- fit0$ws

  if (tail_obs["case2"] == "none" && any(case_obs == 2)) {
    cli::cli_abort(c(
      paste(
        "All subjects in at least one arm of a stratum are censored before",
        "`tau`."
      ),
      "i" = paste(
        "Consider using a smaller `tau`, specifying `tail_obs`,",
        "or changing the stratum definitions."
      )
    ))
  }
  if (method == "km" && tail_obs["case1"] == "none" && any(case_obs == 1)) {
    cli::cli_abort(c(
      paste(
        "The largest observed time in an arm is censored before `tau`",
        "in at least one stratum."
      ),
      "i" = paste(
        "Consider using a smaller `tau`, specifying `tail_obs`,",
        "or using `method = \"ipcw\"`."
      )
    ))
  }
  if (all(nlos_obs > 0)) {
    cli::cli_abort("No strata are available for analysis.")
  }
  if (any(case_obs == 4)) {
    cli::cli_warn(
      "Strata with an empty treatment arm were excluded from the analysis."
    )
  }
  if (any(rowSums(case_obs == 1 | case_obs == 2 | case_obs == 3) == 2)) {
    cli::cli_warn(c(
      paste("The largest observed time in both arms is smaller than `tau`",
            "in at least one stratum."
      ),
      "i" = paste(
        "Consider using a smaller `tau`",
        "or changing the stratum definitions."
      )
    ))
  } else if (tail_obs["case1"] == "none" && any(case_obs == 1)) {
    cli::cli_warn(c(
      paste(
        "The largest observed time in an arm is censored before `tau`",
        "in at least one stratum."
      ),
      "i" = paste(
        "Consider using a smaller `tau`, specifying `tail_obs`,",
        "or changing the stratum definitions."
      )
    ))
  }

  if (test == "score") {
    fit0_nc <- rmst_str(
      time = ccdata$time, event = ccdata$event, arm = ccdata$trt,
      beta0 = beta0, strata = strata, ns = nstrata, tau = tau, weight = weight,
      tail = tail_obs, timefix = timefix, method = method
    )
    stat <- fit0_nc$zscore
  } else if (test == "wald") {
    stat <- (fit0$est - beta0) / fit0$se
  } else if (test == "naive") {
    stat <- fit0$est - beta0
  }

  if (!is.finite(stat)) {
    cli::cli_abort(
      "The observed test statistic is not finite."
    )
  }

  res0 <- list(
    est = fit0$est,
    se_robust = if (method == "ipcw") fit0$se else NA_real_,
    se_greenwood = if (method == "km") fit0$se else NA_real_,
    stat = stat
  )

  if (cores == 1) {
    res1 <- apply(
      trtmat,
      2,
      stat_rtrmst_str,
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
      FUN = stat_rtrmst_str,
      beta0 = 0,
      input = ccdata,
      config = config,
      tail = tail_rerand
    )
  }

  stat_rdist <- sapply(res1, function(x) x$stat)
  ws_rdist <- sapply(res1, function(x) x$ws)
  case_rdist <- sapply(res1, function(x) x$case)
  nlos_rdist <- sapply(res1, function(x) x$nlos)

  rt <- calcpval(
    stat_obs = res0$stat,
    stat_rdist = stat_rdist
  )

  fit_by_stratum <- list(
    sub_estimate = sub_estimate,
    sub_se = sub_se,
    ws_obs = ws_obs,
    ws_rdist = ws_rdist,
    nlos_obs = nlos_obs,
    nlos_rdist = nlos_rdist,
    case_obs = case_obs,
    case_rdist = case_rdist
  )

  overall_time <- ccdata$time

  if (timefix) {
    for (k in unique(strata)) {
      index <- strata == k
      overall_time[index] <- survival::aeqSurv(
        Surv(ccdata$time[index], ccdata$event[index])
      )[, 1]
    }
  }

  overall_case <- prepare_rmst(
    time = overall_time, event = ccdata$event, arm = ccdata$trt,
    tau = tau, tail = tail_obs, timefix = FALSE
  )$case

  out <- list(
    effect = "pooled dRMST",
    res0 = res0,
    rt = rt,
    overall_case = overall_case,
    fit_by_stratum = fit_by_stratum,
    config = config,
    input = ccdata,
    ccflag = ccflag
  )

  class(out) <- "rtrmst_str"
  out
}
