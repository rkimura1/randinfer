#' Randomization test for stratified restricted mean survival time difference
#'
#' This function performs randomization tests for a pooled difference in
#' restricted mean survival time (dRMST) across strata in randomized
#' controlled trials. Stratum-specific dRMSTs are estimated and combined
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
#'   analysis results, re-randomization test results, stratum-specific results,
#'   analysis configuration, and input data.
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
#' a1 <- rtrmst_str(
#'   time = outcome,
#'   event = event,
#'   trt0 = trt0,
#'   covdf = covdf,
#'   rand = "minimization",
#'   p = 0.7,
#'   m = 100,
#'   rform = ~ c1 + c2 + c3,
#'   cform = ~ c1,
#'   tau = 30,
#'   weight = "n",
#'   handling_obs = "extend_to_tau"
#' )
#'
#' print(a1)
#'
#' @export
rtrmst_str <- function(time, event, trt0, covdf,
                       rform, cform = NULL, m = 10000,
                       rand = c(
                         "simple", "permutation", "strblock", "minimization"
                       ),
                       test = c("score", "wald", "naive"),
                       p = NULL, bsize = NULL,
                       weight = c("n", "invvar", "equal", "mh"),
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
                       timefix = TRUE) {
  rand <- match.arg(rand)
  weight <- match.arg(weight)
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
  ccov <- covdf[, all.vars(cform), drop = FALSE]
  rcov <- covdf[, all.vars(rform), drop = FALSE]
  strata <- as.numeric(survival::strata(ccov))
  nstrata <- max(strata)
  n <- length(time)

  config <- list(
    rand = rand,
    p = if (!is.null(p)) p else NA_real_,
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
    trt0 = trt0,
    covdf = covdf
  )

  trt1 <- gentrt(
    rand = rand, trt0 = trt0, cov = rcov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )

  fit0 <- sipcw(
    time = time, event = event, arm = trt0, beta0 = NULL,
    strata = strata, ns = nstrata, tau = tau, weight = weight,
    handling = handling_obs, timefix = timefix
  )

  sub_estimate <- fit0$sub_est
  sub_se <- fit0$sub_se
  case_trt0 <- fit0$case
  note_trt0 <- fit0$note
  nlos_trt0 <- fit0$nlos

  if (test == "score") {
    fit0_nc <- sipcw(
      time = time, event = event, arm = trt0, beta0 = beta0,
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
      trt1,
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
      X = trt1,
      MARGIN = 2,
      FUN = stat_rtrmst_str,
      beta0 = 0,
      input = input,
      config = config,
      handling = handling_rerand
    )
  }

  stat_rdist <- sapply(res1, function(x) x$stat)
  case_trt1 <- sapply(res1, function(x) x$case)
  note_trt1 <- sapply(res1, function(x) x$note)
  nlos_trt1 <- sapply(res1, function(x) x$nlos)

  rt <- calcpval(
    stat_obs = res0$stat,
    stat_rdist = stat_rdist
  )

  fit_by_stratum <- list(
    sub_estimate = sub_estimate,
    sub_se = sub_se,
    nlos_trt0 = nlos_trt0,
    nlos_trt1 = nlos_trt1,
    note_trt0 = note_trt0,
    note_trt1 = note_trt1,
    case_trt0 = case_trt0,
    case_trt1 = case_trt1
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
