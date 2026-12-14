#' Randomization test for log hazard ratio (log-HR)
#'
#' This function performs randomization tests for the log-HR
#' in randomized controlled trials.
#' The log-HR is estimated using a Cox model,
#' with optional covariate adjustment and stratification.
#' @inheritParams rtrmst
#' @param cform A formula specifying variables used in the Cox model,
#'   excluding treatment. Specify covariates and `strata()` terms as in
#'   `survival::coxph()` (e.g., `~ c3 + strata(c1, c2)`).
#'   Use `~ 1` for neither covariate adjustment nor stratification.
#' @param ties A character string specifying the method for handling tied
#'   event times, passed to `survival::coxph()`.
#'   Options are `"efron"` (default) and `"breslow"`.
#' @param se_type A character string specifying the type of standard error
#'   used for the Wald and score statistics: `"robust"` (sandwich; default)
#'   or `"model"` (model-based).
#'   Ignored for `test = "naive"`. See `vignette("randinfer")` for details.
#' @param timefix A logical value indicating whether to correct for
#'   near ties in survival times due to floating-point rounding errors
#'   in `survival::coxph()`. Defaults to `TRUE`.
#'
#' @inheritSection rtrmst Missing data
#'
#' @return An object of class `rtloghr` containing the observed analysis
#'   results, randomization test results, analysis configuration, and input
#'   data.
#'
#' @examples
#' data(ex_surv)
#' covdf <- ex_surv[, c("c1", "c2", "c3")]
#'
#' # Randomization test for log-HR.
#' set.seed(123)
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
                    ties = c("efron", "breslow"),
                    rand = c(
                      "simple", "permutation", "strblock", "minimization"
                    ),
                    p = NULL,
                    maxdiff = NULL, pmaxdiff = NULL,
                    bsize = NULL,
                    m = 10000,
                    test = c("score", "wald", "naive"),
                    se_type = c("robust", "model"),
                    beta0 = 0,
                    alternative = c("two_sided", "greater", "less"),
                    timefix = TRUE,
                    trtmat = NULL,
                    cores = 1) {
  rand <- match.arg(rand)
  test <- match.arg(test)
  se_type <- match.arg(se_type)
  alternative <- match.arg(alternative)
  ties <- match.arg(ties)

  check_missing(trt = trt, trtmat = trtmat)
  check_args(
    trt = trt, covdf = covdf, time = time, event = event,
    trtmat = trtmat, rand = rand, p = p, bsize = bsize,
    m = m, beta0 = beta0, cores = cores
  )
  rform <- check_formula(
    rform = rform, cform = cform, covdf = covdf, rand = rand, trtmat = trtmat
  )

  input <- list(
    time = time,
    event = event,
    trt = trt,
    covdf = covdf
  )
  prep_cc <- prepare_cc(input, cform)
  ccdata <- prep_cc$ccdata
  ccflag <- prep_cc$ccflag

  if (!is.null(trtmat)) {
    m <- ncol(trtmat)
  }

  effect <- "log-HR"

  config <- list(
    effect = effect,
    rand = if (is.null(trtmat)) rand else "trtmat",
    rform = rform,
    cform = cform,
    ties = ties,
    m = m,
    test = test,
    se_type = se_type,
    alternative = alternative,
    timefix = timefix,
    beta0 = beta0,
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

  fit0 <- cox(arm = ccdata$trt, beta0 = NULL,
              time = ccdata$time, event = ccdata$event,
              covdf = ccdata$covdf, cform = cform,
              ties = ties, timefix = timefix)

  if (test == "score") {
    fit0_nc <- cox(arm = ccdata$trt, beta0 = beta0,
                   time = ccdata$time, event = ccdata$event,
                   covdf = ccdata$covdf, cform = cform,
                   ties = ties, timefix = timefix)

    s <- score(fit0_nc)
    stat <- s$score / s[[paste0("se_", se_type)]]
  } else if (test == "wald") {
    stat <- (fit0$est - beta0) / fit0[[paste0("se_", se_type)]]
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
    se_robust = fit0$se_robust,
    se_model = fit0$se_model,
    stat = stat
  )

  coef_nc <- NULL
  if (test == "score") {
    coef_nc <- cox(arm = ccdata$trt, beta0 = 0,
                   time = ccdata$time, event = ccdata$event,
                   covdf = ccdata$covdf, cform = cform,
                   ties = ties, timefix = timefix)$coef_nc
  }

  if (cores == 1) {
    res1 <- apply(
      trtmat,
      2,
      stat_rtloghr,
      beta0 = 0,
      input = ccdata,
      config = config,
      coef_nc = coef_nc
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
      config = config,
      coef_nc = coef_nc
    )
  }

  rt <- calcpval(
    stat_obs = res0$stat,
    stat_rdist = res1,
    test = test,
    effect = effect
  )

  out <- list(
    effect = effect,
    res0 = res0,
    rt = rt,
    config = config,
    input = ccdata,
    ccflag = ccflag
  )

  class(out) <- "rtloghr"
  out
}
