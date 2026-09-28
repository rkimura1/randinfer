#' Re-randomization test for log hazard ratio (log-HR)
#'
#' This function performs one-sided superiority or non-inferiority testing
#' based on re-randomization tests for survival outcomes
#' in randomized controlled trials using minimization method.
#' It supports the difference in restricted mean survival time (dRMST),
#' log-rank test, and hazard ratio.
#' @inheritParams rtrmst
#' @param strat A logical indicating whether to use a stratified
#'   Cox model. If TRUE, fit a stratified Cox model;
#'   otherwise, fit a standard Cox model.
#'
#' @examples
#' set.seed(12345)
#' n <- 100
#' # Generate covariates and treatment assignment
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
#' covdf <- data.frame(c1, c2, c3)
#' trt0 <- trtps(
#'   ~ c1 + c2 + c3,
#'   data = covdf,
#'   ntrt = 2,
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
                    rand = c("simple", "strblock", "minimization"),
                    p = NULL, bsize = NULL,
                    strat = FALSE,
                    alternative = c("greater", "less", "two_sided"),
                    use_z = TRUE, margin = 0,
                    seed = 123) {
  rand <- match.arg(rand)
  alternative <- match.arg(alternative)

  if (sum(trt0 == 1) == 0 || sum(trt0 == 0) == 0) {
    cli::cli_abort("at least one group does not contain any subjects.")
  }
  if (is.null(cform)) {
    cform <- rform
  }
  if (length(margin) != 1 || margin < 0) {
    cli::cli_abort("`margin` must be a single numeric value >= 0.")
  }

  set.seed(seed)
  ccov <- covdf[, all.vars(cform), drop = FALSE]
  rcov <- covdf[, all.vars(rform), drop = FALSE]
  strata <- as.numeric(strata(ccov))
  nstrata <- max(strata)
  n <- length(time)
  trt1 <- gentrtmat(
    rand = rand, trt0 = trt0, cov = rcov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )
  data <- cbind(time, event, trt0, ccov)

  if (strat == FALSE) {

    form0 <- as.formula(
      bquote(Surv(time, event) ~ trt0 + .(cform[[2]]))
    )

    fit0 <- coxph(
      form0, data = data, x = TRUE, y = TRUE, model = TRUE
    )

    tmp <- summary(fit0)$coefficients

    v <- vcov(fit0)["trt0", "trt0"]
    score <- colSums(residuals(fit0, type = "score"))

    res0 <- list(
      z = tmp["trt0", "z"],
      stat = tmp["trt0", "coef"],
      stats = tmp[, "coef"],
      se = tmp["trt0", "se(coef)"],
      zscore = score["trt0"] * sqrt(v)
    )

    form1 <- as.formula(
      bquote(Surv(time, event) ~ x + .(cform[[2]]))
    )

    res1 <- apply(trt1, 2, function(x) {
      tmpdat <- cbind(data, x = x)

      fit1 <- coxph(
        form1, data = tmpdat, x = TRUE, y = TRUE, model = TRUE
      )

      tmp <- summary(fit1)$coefficients

      v <- vcov(fit1)["x", "x"]
      score <- colSums(residuals(fit1, type = "score"))

      list(
        z = tmp["x", "z"],
        stat = tmp["x", "coef"],
        se = tmp["x", "se(coef)"],
        zscore = score["x"] * sqrt(v)
      )
    })
  }

  if (strat == TRUE) {
    sform <- call("strata", cform[[2]])
    form0 <- as.formula(bquote(Surv(time, event) ~ trt0 + .(sform)))
    tmp <- summary(coxph(form0, data = data))$coefficients
    res0 <- list(
      z = tmp["trt0", "z"],
      stat = tmp["trt0", "coef"],
      se = tmp["trt0", "se(coef)"]
    )

    form1 <- as.formula(bquote(Surv(time, event) ~ x + .(sform)))
    res1 <- apply(trt1, 2, function(x) {
      tmpdat <- cbind(data, x = x)
      tmp <- summary(coxph(form1, data = tmpdat))$coefficients
      list(
        z = tmp["x", "z"],
        stat = tmp["x", "coef"],
        se = tmp["x", "se(coef)"]
      )
    })
  }

  rt <- calcpval(
    trt1 = trt1, trt0 = trt0,
    res0 = res0, res1 = res1,
    margin = margin,
    alternative = alternative
  )
  rt$zscore_trt1 <- sapply(res1, function(x) x$zscore)

  out <- list()

  out$res0 <- res0
  out$rand <- rand
  out$p <- if (!is.null(p)) p else NA_character_
  out$bsize <- if (!is.null(bsize)) bsize else NA_real_
  out$rform <- rform
  out$cform <- cform
  out$use_z <- use_z
  out$strat <- strat
  out$m <- m
  out$alternative <- alternative
  out$margin <- margin
  out$rt <- rt
  out$strata <- strata
  out$nstrata <- nstrata

  class(out) <- "rtloghr"
  out
}
