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
#' @param weight A character string specifying the weighting method used to
#'   combine stratum-specific dRMST estimates. Options include:
#'   * `"n"`: stratum-size weights (default; Tian et al., 2019).
#'   * `"invvar"`: inverse-variance weights.
#'   * `"equal"`: equal weights.
#'   * `"mh"`: weights proportional to \eqn{n_{1s} n_{0s} / n_s}, analogous
#'     to the weighting used in Mantel-Haenszel-type stratified analyses.
#' @param sform A formula specifying the variables used to define strata
#'   for the stratified analysis. Strata are formed by combinations of the
#'   variables specified in `sform` (e.g., `~ c1 + c2`).
#'   Interaction terms and `~ 1` are not supported.
#' @param test A character string specifying the test statistic:
#'   `"wald"` (default) or `"naive"`.
#'   See `vignette("randinfer")` for details.
#' @param tail_obs Tail-handling rules for the observed dataset
#'   (default is `"none"`).
#'   See [rtrmst()] for the available rules.
#' @param tail_rerand Tail-handling rules for the randomization distribution
#'   (default is `"none"`).
#'   See [rtrmst()] for the available rules.
#'
#' @inheritSection rtrmst Missing data
#'
#' @return An object of class `rtrmst_str` containing the observed
#'   analysis results, randomization test results, stratum-specific results
#'   (`fit_by_stratum`), analysis configuration, and input data.
#'   For each re-randomization, `fit_by_stratum` records the stratum weights
#'   (`ws_rdist`), the numbers of participants in excluded strata
#'   (`nlos_rdist`), and the cases (`case_rdist`).
#'
#' @details
#' The following five cases are distinguished for each treatment arm
#' within each stratum, based on the relationship between `tau`
#' and the largest observed time, as well as the censoring pattern:
#'
#' * Case 0: the largest observed time is greater than or equal to `tau`.
#' * Case 1: the largest observed time is censored before `tau`,
#'   with at least one event.
#' * Case 2: all observations are censored before `tau`.
#' * Case 3: the largest observed time is an event before `tau`.
#' * Case 4: no observations in the arm.
#'
#' Data modifications specified by `tail_obs` and `tail_rerand` are performed
#' only for cases 1 and 2.
#'
#' For the observed dataset, case 2 without tail handling results in an
#' error, whereas strata with case 4 are excluded from the pooled calculation.
#' When constructing the randomization distribution, strata with case 2
#' without tail handling or case 4 are excluded from the pooled calculation.
#' With `weight = "invvar"`, strata with a zero variance estimate are also
#' excluded, for both the observed dataset and the randomization distribution.
#' The corresponding stratum weights are set to zero.
#' For `method = "km"`, case 1 without tail handling is treated in the same
#' way as case 2.
#'
#' @references
#' Tian L, Zhao L, and Wei LJ (2014).
#' Predicting the restricted mean event time with the subject's baseline
#' covariates in survival analysis.
#' \emph{Biostatistics.}
#' \strong{15}(2): 222-233.
#' \doi{10.1093/biostatistics/kxt050}
#'
#' Tian L, Jiang F, Hasegawa T, Uno H, Pfeffer M, and Wei LJ (2019).
#' Moving beyond the conventional stratified analysis to estimate an overall
#' treatment efficacy with the data from a comparative randomized clinical
#' study.
#' \emph{Statistics in Medicine.}
#' \strong{38}(6): 917-932.
#' \doi{10.1002/sim.8015}
#'
#' @examples
#' data(ex_surv)
#' covdf <- ex_surv[, c("c1", "c2", "c3")]
#'
#' # Randomization test for pooled dRMST (IPCW regression).
#' set.seed(123)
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
#' set.seed(123)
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
                       test = c("wald", "naive"),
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
                       cores = 1) {
  method <- match.arg(method)
  weight <- match.arg(weight)
  rand <- match.arg(rand)
  test <- match.arg(test)
  alternative <- match.arg(alternative)

  check_missing(trt = trt, trtmat = trtmat)
  check_args(
    trt = trt, covdf = covdf, time = time, event = event,
    trtmat = trtmat, rand = rand, p = p, bsize = bsize,
    tau = tau, m = m, beta0 = beta0, cores = cores
  )
  rform <- check_formula(
    rform = rform, sform = sform, covdf = covdf, rand = rand, trtmat = trtmat
  )

  tail_obs <- check_tail_args(tail_obs, "tail_obs")
  tail_rerand <- check_tail_args(tail_rerand, "tail_rerand")

  input <- list(
    time = time,
    event = event,
    trt = trt,
    covdf = covdf
  )

  prep_cc <- prepare_cc(input, sform)
  ccdata <- prep_cc$ccdata
  ccflag <- prep_cc$ccflag

  if (!any(ccdata$event == 1 & ccdata$time < tau)) {
    cli::cli_abort(c(
      "No events occurred before `tau`.",
      "i" = "Consider using a larger `tau`."
    ))
  }

  if (!is.null(trtmat)) {
    m <- ncol(trtmat)
  }

  scov <- stats::model.frame(
    sform, data = ccdata$covdf, na.action = stats::na.fail
  )
  strata <- as.numeric(survival::strata(scov))
  nstrata <- max(strata)

  fit0 <- rmst_str(
    time = ccdata$time, event = ccdata$event, arm = ccdata$trt,
    strata = strata, ns = nstrata, tau = tau, weight = weight,
    tail = tail_obs, timefix = timefix, method = method
  )

  case_obs <- fit0$case
  sub_estimate <- fit0$sub_est
  sub_se <- fit0$sub_se
  ws_obs <- fit0$ws

  if (tail_obs["case2"] == "none" && any(case_obs == 2)) {
    cli::cli_abort(c(
      paste(
        "All observations in at least one arm of a stratum are censored",
        "before `tau`."
      ),
      "i" = paste(
        "Consider using a smaller `tau` or changing the stratum definitions."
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
        'Consider using a smaller `tau` or using `method = "ipcw"`.'
      )
    ))
  }
  if (all(fit0$nlos > 0)) {
    cli::cli_abort("No strata are available for analysis.")
  }
  if (any(case_obs == 4)) {
    cli::cli_warn(
      "Strata with an empty arm were excluded from the analysis."
    )
  }
  if (any(fit0$zerovar)) {
    cli::cli_warn(
      "Strata with a zero variance estimate were excluded from the analysis."
    )
  }
  if (!any(case_obs == 0)) {
    cli::cli_warn(c(
      "The largest observed time in both arms is smaller than `tau`.",
      "i" = "Consider using a smaller `tau`."
    ))
  } else if (any(rowSums(case_obs == 1 | case_obs == 2 |
                         case_obs == 3) == 2)) {
    cli::cli_warn(c(
      paste("The largest observed time in both arms is smaller than `tau`",
            "in at least one stratum."
      ),
      "i" = paste(
        "Consider using a smaller `tau` or changing the stratum definitions."
      )
    ))
  } else if (tail_obs["case1"] == "none" && any(case_obs == 1)) {
    cli::cli_warn(c(
      paste(
        "The largest observed time in an arm is censored before `tau`",
        "in at least one stratum."
      ),
      "i" = paste(
        "Consider using a smaller `tau` or changing the stratum definitions."
      )
    ))
  }

  effect <- "pooled_dRMST"

  config <- list(
    effect = effect,
    rand = if (is.null(trtmat)) rand else "trtmat",
    rform = rform,
    sform = sform,
    method = method,
    tau = tau,
    weight = weight,
    tail_obs = tail_obs,
    tail_rerand = tail_rerand,
    m = m,
    test = test,
    se_type = if (method == "km") "greenwood" else "robust",
    alternative = alternative,
    beta0 = beta0,
    timefix = timefix,
    strata = strata,
    nstrata = nstrata,
    cores = cores
  )

  if (is.null(trtmat) && rand == "minimization") {
    config$p <- p
    config$maxdiff <- maxdiff
    config$pmaxdiff <- pmaxdiff
  }
  if (is.null(trtmat) && rand == "strblock") {
    config$bsize <- bsize
  }
  if (is.null(trtmat)) {
    trtmat <- gentrtmat(
      rand = rand, trt = trt, covdf = covdf, rform = rform,
      bsize = bsize, p = p,
      maxdiff = maxdiff, pmaxdiff = pmaxdiff,
      m = m
    )
  }

  trtmat <- trtmat[ccflag, , drop = FALSE]

  if (test == "wald") {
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

  p_excl <- mean(sapply(res1, function(x) any(x$nlos > 0)))
  if (p_excl > 0) {
    pct <- format(100 * p_excl, digits = 2)
    cli::cli_warn(c(
      paste(
        "At least one stratum was excluded in {pct}% of the randomization",
        "distribution."
      ),
      "i" = "See `fit_by_stratum` in the returned object for details."
    ))
  }

  rt <- calcpval(
    stat_obs = res0$stat,
    stat_rdist = stat_rdist,
    test = test,
    effect = effect,
    tau = tau
  )

  fit_by_stratum <- list(
    sub_estimate = sub_estimate,
    sub_se = sub_se,
    ws_obs = ws_obs,
    ws_rdist = ws_rdist,
    nlos_rdist = nlos_rdist,
    case_obs = case_obs,
    case_rdist = case_rdist
  )

  out <- list(
    effect = effect,
    res0 = res0,
    rt = rt,
    fit_by_stratum = fit_by_stratum,
    config = config,
    input = ccdata,
    ccflag = ccflag
  )

  class(out) <- "rtrmst_str"
  out
}
