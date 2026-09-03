#' Randomization test for log hazard ratio (log-HR)
#'
#' This function performs randomization tests for log hazard ratio
#' in randomized controlled trials.
#' The log hazard ratio is estimated using a Cox model,
#' with optional covariate adjustment or stratification.
#' @inheritParams rtrmst
#' @param cform A formula specifying variables used in the Cox model
#'   (e.g., `~ c1 + c2 + c3`). If `strat = FALSE`, the variables are included
#'   as covariates; if `strat = TRUE`, they define strata.
#'   If unspecified, `cform` defaults to `rform`.
#' @param strat A logical indicating whether to use a stratified Cox model.
#'   If `TRUE`, fit a stratified Cox model; otherwise, fit a standard Cox model.
#'
#' @examples
#' set.seed(12345)
#' n <- 100
#' # Generate covariates and treatment assignment
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
#' covdf <- data.frame(c1, c2, c3)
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
#' ctime <- runif(n, min = 20, max = 40)
#' outcome <- ifelse(ctime < etime, ctime, etime)
#' event <- ifelse(ctime < etime, 0, 1)
#'
#' # superiority test based on log-HR estimated by Cox model.
#' a1 <- rtloghr(
#'   time = outcome, event = event, trt0 = trt0, covdf = covdf,
#'   rand = "minimization", p = 0.7, m = 100,
#'   rform = ~ c1 + c2 + c3
#' )
#' print(a1)
#' @export
rtloghr <- function(time, event, trt0, covdf,
                    rform, cform = NULL, m = 10000,
                    rand = c(
                      "simple", "permutation", "strblock", "minimization"
                    ),
                    test = c("score", "wald", "naive"),
                    strat = FALSE,
                    p = NULL, bsize = NULL,
                    alternative = c("greater", "less", "two_sided"),
                    beta0 = 0,
                    seed = 123,
                    cores = 1) {
  rand <- match.arg(rand)
  alternative <- match.arg(alternative)
  test <- match.arg(test)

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

  if (strat) {
    ccov <- covdf[, all.vars(cform), drop = FALSE]
    strata <- as.numeric(survival::strata(ccov))
    nstrata <- max(strata)
  } else {
    strata <- NULL
    nstrata <- NULL
  }

  config <- list(
    rand = rand,
    p = if (!is.null(p)) p else NA_real_,
    bsize = if (!is.null(bsize)) bsize else NA_real_,
    rform = rform,
    cform = cform,
    strat = strat,
    m = m,
    test = test,
    alternative = alternative,
    beta0 = beta0,
    seed = seed,
    cores = cores,
    strata = strata,
    nstrata = nstrata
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

  fit0 <- cox(arm = trt0, beta0 = NULL, time = time, event = event,
              covdf = covdf, cform = cform,
              strat = strat, strata = strata)

  if (test == "score") {
    fit0_nc <- cox(arm = trt0, beta0 = beta0, time = time, event = event,
                   covdf = covdf, cform = cform,
                   strat = strat, strata = strata)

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
      stat_rtloghr,
      beta0 = 0,
      input = input,
      config = config
    )

  } else {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)

    res1 <- parallel::parApply(
      cl = cl,
      X = trt1,
      MARGIN = 2,
      FUN = stat_rtloghr,
      beta0 = 0,
      input = input,
      config = config
    )
  }

  rt <- calcpval(
    stat_obs = res0$stat,
    stat_rdist = res1
  )

  out <- list(
    estimand = "log-HR",
    res0 = res0,
    rt = rt,
    config = config,
    input = input
  )

  class(out) <- "rtloghr"
  out
}
