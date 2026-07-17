#' Re-randomization test for log hazard ratio (log-HR)
#'
#' This function performs one-sided superiority or non-inferiority testing
#' based on re-randomization tests for survival outcomes
#' in randomized controlled trials using minimization method.
#' It supports the difference in restricted mean survival time (dRMST),
#' log-rank test, and hazard ratio.
#' @inheritParams rtrmst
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
sfun <- function(time, event, trt0, covdf,
                    rform, cform = NULL, m = 10000,
                    rand = c("simple", "strblock", "minimization"),
                    p = NULL, bsize = NULL,
                    alternative = c("greater", "less", "two_sided"),
                    margin = 0,
                    seed = 123) {
  rand <- match.arg(rand)
  alternative <- match.arg(alternative)

  if (sum(trt0 == 1) == 0 || sum(trt0 == 0) == 0) {
    cli::cli_abort("at least one group does not contain any subjects.")
  }
  if (is.null(cform)) {
    cform <- rform
  }
  if (length(margin) != 1) {
    cli::cli_abort("`margin` must be a single numeric value")
  }

  set.seed(seed)

  ccov <- covdf[, all.vars(cform), drop = FALSE]
  rcov <- covdf[, all.vars(rform), drop = FALSE]
  n <- length(time)
  trt1 <- gentrt(
    rand = rand, trt0 = trt0, cov = rcov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )
  data <- cbind(time, event, trt0, ccov)
  data$off <- margin * data$trt0

  form0 <- as.formula(
    bquote(Surv(time, event) ~ trt0 + .(cform[[2]]))
  )
  form_restricted <- as.formula(
    bquote(Surv(time, event) ~ .(cform[[2]]) + offset(off))
    )

  fit0_init <- coxph(form_restricted, data = data)

  fit0 <- coxph(
    form0,
    data = data, x = TRUE, y = TRUE,
    init = c(margin, coef(fit0_init)),
    iter.max = 0
  )

  vcoef0  <- fit0$var[1, 1]
  sres0 <- residuals(fit0, type = "score")
  score0 <- colSums(sres0)["trt0"]
  dfb0 <- drop(sres0 %*% fit0$var[, 1])
  vscore0 <- sum(dfb0^2) / vcoef0^2
  zscore0 <- score0 / sqrt(vscore0)

  fit00 <- coxph(
    form0, data = data, x = TRUE, y = TRUE
  )

  tmp <- summary(fit00)$coefficients

  res0 <- list(
    zscore = zscore0,
    score = score0,
    vscore = vscore0,
    z = tmp["trt0", "z"],
    stats = tmp[, "coef"],
    se = tmp["trt0", "se(coef)"]
  )

  form1 <- as.formula(
    bquote(Surv(time, event) ~ x + .(cform[[2]]))
  )

  fit1_init <- coxph(
    as.formula(bquote(Surv(time, event) ~ .(cform[[2]]))),
    data = data
  )

  res1 <- apply(trt1, 2, function(x) {
    tmpdat <- cbind(data, x = x)

    fit1 <- coxph(
      form1, data = tmpdat, x = TRUE, y = TRUE,
      init = c(0, coef(fit1_init)),
      iter.max = 0
    )

    vcoef1  <- fit1$var[1, 1]
    sres1 <- residuals(fit1, type = "score")
    score1 <- colSums(sres1)["x"]
    dfb1 <- drop(sres1 %*% fit1$var[, 1])
    vscore1 <- sum(dfb1^2) / vcoef1^2
    zscore1 <- score1 / sqrt(vscore1)

    list(
      zscore = zscore1,
      score = score1,
      vscore = vscore1
    )
  })

  rt <- calcpval(
    res0 = res0,
    res1 = res1,
    alternative = alternative
  )

  out <- list()

  out$res0 <- res0
  out$rand <- rand
  out$p <- if (!is.null(p)) p else NA_real_
  out$bsize <- if (!is.null(bsize)) bsize else NA_real_
  out$rform <- rform
  out$cform <- cform
  out$m <- m
  out$alternative <- alternative
  out$margin <- margin
  out$rt <- rt

  class(out) <- "sfun"
  out
}
