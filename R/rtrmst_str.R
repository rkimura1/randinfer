#' Randomization test for pooled difference in restricted mean
#' survival time (dRMST)
#'
#' This function performs randomization tests for the pooled dRMST across
#' strata in randomized controlled trials.
#' Stratum-specific dRMSTs are estimated and combined
#' using the specified weighting method.
#'
#' @inheritParams rtrmst
#' @param weight A character string specifying the weighting method used to
#'   combine stratum-specific dRMST estimates. Options include:
#'   * `"n"`: stratum-size weights (default).
#'   * `"invvar"`: inverse-variance weights.
#'   * `"equal"`: equal weights.
#'   * `"mh"`: weights proportional to \eqn{n_{1s} n_{0s} / n_s}, analogous
#'     to the weighting used in Mantel-Haenszel-type stratified analyses.
#' @param cform A formula specifying the variables used to define strata
#'   for the stratified analysis. Strata are formed by combinations of the
#'   variables specified in \code{cform} (e.g., \code{~ c1 + c2}).
#'   If unspecified, \code{cform} defaults to \code{rform}.
#' @return An object of class \code{rtrmst_str} containing the observed
#'   analysis results, randomization test results, stratum-specific results,
#'   analysis configuration, and input data.
#'
#' @examples
#' data(ex_surv)
#' covdf <- ex_surv[, c("c1", "c2", "c3")]
#'
#' # Randomization test for pooled dRMST.
#' fit <- rtrmst_str(
#'   time = ex_surv$time,
#'   event = ex_surv$event,
#'   trt = ex_surv$trt,
#'   covdf = covdf,
#'   tau = 12,
#'   rform = ~ c1 + c2 + c3,
#'   cform = ~ c1 + c2 + c3,
#'   weight = "n",
#'   rand = "minimization",
#'   p = 0.7,
#'   m = 100
#' )
#' print(fit)
#'
#' @export
rtrmst_str <- function(time, event, trt, covdf,
                       tau,
                       rform, cform = NULL,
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
                       handling_obs = c(
                         "none", "extend_to_tau", "switch_to_event"
                       ),
                       handling_rerand = c(
                         "extend_to_tau", "switch_to_event"
                       ),
                       timefix = TRUE,
                       trtmat = NULL,
                       seed = 123,
                       cores = 1) {
  weight <- match.arg(weight)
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

  ccov <- covdf[, all.vars(cform), drop = FALSE]
  rcov <- covdf[, all.vars(rform), drop = FALSE]
  strata <- as.numeric(survival::strata(ccov))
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
    rand = rand,
    p = if (!is.null(p)) p else NA_real_,
    maxdiff = if (!is.null(maxdiff)) maxdiff else NA_real_,
    pmaxdiff = if (!is.null(pmaxdiff)) pmaxdiff else NA_real_,
    bsize = if (!is.null(bsize)) bsize else NA_real_,
    rform = rform,
    cform = cform,
    tau = tau,
    weight = weight,
    handling_obs = handling_obs,
    handling_rerand = handling_rerand,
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

  fit0 <- sipcw(
    time = time, event = event, arm = trt, beta0 = NULL,
    strata = strata, ns = nstrata, tau = tau, weight = weight,
    handling = handling_obs, timefix = timefix
  )

  sub_estimate <- fit0$sub_est
  sub_se <- fit0$sub_se
  ws_obs <- fit0$ws
  case_obs <- fit0$case
  note_obs <- fit0$note
  nlos_obs <- fit0$nlos

  if (test == "score") {
    fit0_nc <- sipcw(
      time = time, event = event, arm = trt, beta0 = beta0,
      strata = strata, ns = nstrata, tau = tau, weight = weight,
      handling = handling_obs, timefix = timefix
    )
    stat <- fit0_nc$zscore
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
      stat_rtrmst_str,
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
      FUN = stat_rtrmst_str,
      beta0 = 0,
      input = input,
      config = config,
      handling = handling_rerand
    )
  }

  stat_rdist <- sapply(res1, function(x) x$stat)
  ws_rdist <- sapply(res1, function(x) x$ws)
  case_rdist <- sapply(res1, function(x) x$case)
  note_rdist <- sapply(res1, function(x) x$note)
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
    note_obs = note_obs,
    note_rdist = note_rdist,
    case_obs = case_obs,
    case_rdist = case_rdist
  )

  out <- list(
    estimand = "pooled dRMST",
    res0 = res0,
    rt = rt,
    fit_by_stratum = fit_by_stratum,
    config = config,
    input = input
  )

  class(out) <- "rtrmst_str"
  out
}
