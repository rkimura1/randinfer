#' Randomization test for log hazard ratio (log-HR).
#'
#' This function performs randomization tests for the log-HR
#' in randomized controlled trials.
#' The log-HR is estimated using a Cox model,
#' with optional covariate adjustment or stratification.
#' @inheritParams rtrmst
#' @param cform A formula specifying variables used in the Cox model
#'   (e.g., `~ c1 + c2 + c3`). If `strat = FALSE`, the variables are included
#'   as covariates; if `strat = TRUE`, they define strata.
#' @param strat A logical indicating whether to use a stratified Cox model.
#'   If `TRUE`, fit a stratified Cox model; otherwise, fit a standard Cox model.
#' @param ties A character string specifying the method for handling tied
#'   event times, passed to `survival::coxph()`.
#'   Options are `"efron"` (default) and `"breslow"`.
#'
#' @inheritSection rtrmst Missing data
#'
#' @return An object of class \code{rtloghr} containing the observed analysis
#'   results, randomization test results, analysis configuration, and input
#'   data.
#'
#' @examples
#' data(ex_surv)
#' covdf <- ex_surv[, c("c1", "c2", "c3")]
#'
#' # Randomization test for log-HR.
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
#' @export
rtloghr <- function(time, event, trt, covdf,
                    rform = NULL, cform,
                    strat = FALSE,
                    ties = c("efron", "breslow"),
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
                    trtmat = NULL,
                    seed = 123,
                    cores = 1) {
  rand <- match.arg(rand)
  test <- match.arg(test)
  alternative <- match.arg(alternative)
  ties <- match.arg(ties)

  check_missing(trt = trt, trtmat = trtmat)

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

  input <- list(
    time = time,
    event = event,
    trt = trt,
    covdf = covdf
  )
  prep_cc <- prepare_cc(input, cform)
  ccdata <- prep_cc$ccdata
  ccflag <- prep_cc$ccflag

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

  if (strat) {
    ccov <- ccdata$covdf[, all.vars(cform), drop = FALSE]
    strata <- as.numeric(survival::strata(ccov))
    nstrata <- max(strata)
  } else {
    strata <- NULL
    nstrata <- NULL
  }

  config <- list(
    rand = rand,
    p = if (!is.null(p)) p else NA_real_,
    maxdiff = if (!is.null(maxdiff)) maxdiff else NA_real_,
    pmaxdiff = if (!is.null(pmaxdiff)) pmaxdiff else NA_real_,
    bsize = if (!is.null(bsize)) bsize else NA_real_,
    rform = rform,
    cform = cform,
    strat = strat,
    ties = ties,
    m = m,
    test = test,
    alternative = alternative,
    beta0 = beta0,
    seed = seed,
    cores = cores,
    strata = strata,
    nstrata = nstrata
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

  fit0 <- cox(arm = ccdata$trt, beta0 = NULL,
              time = ccdata$time, event = ccdata$event,
              covdf = ccdata$covdf, cform = cform,
              strat = strat, strata = strata, ties = ties)

  if (test == "score") {
    fit0_nc <- cox(arm = ccdata$trt, beta0 = beta0,
                   time = ccdata$time, event = ccdata$event,
                   covdf = ccdata$covdf, cform = cform,
                   strat = strat, strata = strata, ties = ties)

    stat <- robust_score(fit0_nc)$zscore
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

  res0 <- list(est = fit0$est, se = fit0$se, stat = stat)

  if (cores == 1) {
    res1 <- apply(
      trtmat,
      2,
      stat_rtloghr,
      beta0 = 0,
      input = ccdata,
      config = config
    )

  } else {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    res1 <- parallel::parApply(
      cl = cl,
      X = trtmat,
      MARGIN = 2,
      FUN = stat_rtloghr,
      beta0 = 0,
      input = ccdata,
      config = config
    )
  }

  rt <- calcpval(
    stat_obs = res0$stat,
    stat_rdist = res1
  )

  out <- list(
    effect = "log-HR",
    res0 = res0,
    rt = rt,
    config = config,
    input = ccdata,
    ccflag = ccflag
  )

  class(out) <- "rtloghr"
  out
}
