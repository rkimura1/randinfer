#' Randomization test for binary outcomes
#'
#' This function performs randomization tests for binary outcomes
#' in randomized controlled trials.
#' It supports the risk difference, log risk ratio, and log odds ratio.
#' The effect measures are estimated using generalized linear models with
#' identity, log, and logit links, respectively.
#'
#' @inheritParams rtrmst
#' @inheritParams rtloghr se_type
#' @param response A numeric vector indicating the binary outcome
#'   (`1` = event, `0` = no event).
#' @param effect A character string specifying the effect measure.
#'   Options include:
#'   * `"RD"`: risk difference.
#'   * `"log-RR"`: log risk ratio.
#'   * `"log-OR"`: log odds ratio.
#'
#' @inheritSection rtrmst Missing data
#'
#' @return An object of class `rtrisk` containing the observed analysis
#'   results, randomization test results, analysis configuration, and input
#'   data.
#'
#' @examples
#' data(ex_bin)
#' covdf <- ex_bin[, c("c1", "c2", "c3")]
#'
#' # Randomization test for log risk ratio.
#' set.seed(123)
#' fit <- rtrisk(
#'   response = ex_bin$response,
#'   trt = ex_bin$trt,
#'   covdf = covdf,
#'   effect = "log-RR",
#'   rform = ~ c1 + c2 + c3,
#'   cform = ~ c1 + c2 + c3,
#'   rand = "strblock",
#'   bsize = 2,
#'   m = 100
#' )
#' print(fit)
#'
#' @export
rtrisk <- function(response, trt, covdf,
                   rform = NULL, cform,
                   effect = c("RD", "log-RR", "log-OR"),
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
                   trtmat = NULL,
                   cores = 1) {
  rand <- match.arg(rand)
  effect <- match.arg(effect)
  test <- match.arg(test)
  se_type <- match.arg(se_type)
  alternative <- match.arg(alternative)

  check_missing(trt = trt, trtmat = trtmat)
  check_args(
    trt = trt, covdf = covdf, response = response,
    trtmat = trtmat, rand = rand, p = p, bsize = bsize,
    m = m, beta0 = beta0, cores = cores
  )
  rform <- check_formula(
    rform = rform, cform = cform, covdf = covdf, rand = rand, trtmat = trtmat
  )

  input <- list(
    response = response,
    trt = trt,
    covdf = covdf
  )

  prep_cc <- prepare_cc(input, cform)
  ccdata <- prep_cc$ccdata
  ccflag <- prep_cc$ccflag

  if (!is.null(trtmat)) {
    m <- ncol(trtmat)
  }

  config <- list(
    effect = effect,
    rand = if (is.null(trtmat)) rand else "trtmat",
    rform = rform,
    cform = cform,
    m = m,
    test = test,
    se_type = se_type,
    alternative = alternative,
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

  fit0 <- risk(
    arm = ccdata$trt,
    effect = effect,
    beta0 = NULL,
    response = ccdata$response,
    covdf = ccdata$covdf,
    cform = cform
  )

  if (test == "score") {
    fit0_nc <- risk(
      arm = ccdata$trt,
      effect = effect,
      beta0 = beta0,
      response = ccdata$response,
      covdf = ccdata$covdf,
      cform = cform
    )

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

  pred_nc <- NULL
  if (test == "score") {
    pred_nc <- risk(
      arm = ccdata$trt,
      effect = effect,
      beta0 = 0,
      response = ccdata$response,
      covdf = ccdata$covdf,
      cform = cform
    )$pred
  }

  if (cores == 1) {
    res1 <- apply(
      trtmat,
      2,
      stat_rtrisk,
      beta0 = 0,
      input = ccdata,
      config = config,
      pred_nc = pred_nc
    )

  } else {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    res1 <- parallel::parApply(
      cl = cl,
      X = trtmat,
      MARGIN = 2,
      FUN = stat_rtrisk,
      beta0 = 0,
      input = ccdata,
      config = config,
      pred_nc = pred_nc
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

  class(out) <- "rtrisk"
  out
}
