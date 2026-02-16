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
#' set.seed(1234)
#' n <- 100
#' # Generate covariates and treatment assignment
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
#' trt0 <- trtps(~ c1 + c2 + c3,
#'   data = data.frame(c1, c2, c3),
#'   ntrt = 2, p = 0.7
#' )
#'
#' # Simulate survival time
#' beta0 <- 0.5
#' beta1 <- 0.5
#' r <- -1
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
#' covmat <- data.frame(c1, c2, c3)
#' df <- data.frame(trt0, c1, c2, c3, event, outcome)
#'
#' # superiority test based on adjusted dRMST
#' a1 <- rerandtest(
#'   data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
#'   rand = "minimization", p = 0.7, rform = ~ c1 + c2 + c3,
#'   est = "adj_drmst", m = 500, tau = 30
#' )
#' print(a1)
#' # randomization-based 95% confidence interval
#' rbci(
#'   trt0 = trt0, trt1 = a1$rerand_trt1, rdist = a1$rdist, sobs = a1$estimate,
#'   l_init = -30, u_init = 30
#' )
#'
#' # non-inferiority test with margin = 2 based on adjusted dRMST
#' a2 <- rerandtest(
#'   data = df, time = outcome, event = event, trt0 = trt0, cov = covmat,
#'   margin = 2,
#'   rand = "minimization", p = 0.7, rform = ~ c1 + c2 + c3,
#'   est = "adj_drmst", m = 500, tau = 30
#' )
#' print(a2)
#'
#' # check the re-randomization distributions
#' hist(a1$rdist)
#' hist(a2$ninf_rdist1) # modified GW method
#' hist(a2$ninf_rdist2, add = TRUE) # simple method
#' @export
rtloghr <- function(time, event, trt0, covdf,
                       rform, cform = NULL, m = 10000,
                       rand = c("simple", "strblock", "minimization"),
                       p = NULL, bsize = NULL,
                       strat = FALSE,
                       alternative = c("greater", "less", "two_sided"),
                       use_z = FALSE,
                       margin = 0,
                       seed = 123) {
  rand <- match.arg(rand)
  alternative <- match.arg(alternative)

  if (is.null(cform)) {
    cform <- rform
  }
  if (length(margin) != 1 || margin < 0) {
    cli::cli_abort("`margin` must be a single numeric value >= 0.")
  }

  set.seed(seed)
  subcov <- covdf[, all.vars(cform), drop = FALSE]
  strata <- as.numeric(strata(subcov))
  nstrata <- max(strata)
  n <- length(time)
  trt1 <- gentrt(
    rand = rand, trt0 = trt0, cov = cov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )

  if (strat == FALSE) {
    form0 <- reformulate(
      c("trt0", all.vars(cform)),
      response = "Surv(time, event)"
    )
    tmp <- summary(coxph(form0, data = data))$coefficients
    res0 <- list(
      z = tmp["trt0", "z"],
      stat = tmp["trt0", "coef"],
      se = tmp["trt0", "se(coef)"]
    )

    form1 <- reformulate(
      c("x", all.vars(cform)),
      response = "Surv(time, event)"
    )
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

  chg_ratio <- apply(
    trt1,
    2,
    function(x) {
      sumx <- sum(x)
      sum(x - trt0 == 1) / sumx + sum(x - trt0 == -1) / (n - sumx)
    }
  )

  calc <- calcpval(
    res0 = res0,
    res1 = res1,
    use_z = use_z,
    margin = margin,
    alternative = alternative,
    chg_ratio = chg_ratio
  )

  result <- list()
  result$strat <- strat
  result$rand <- rand
  result$p <- if (!is.null(p)) p else NA_character_
  result$bsize <- if (!is.null(bsize)) bsize else NA_real_
  result$rform <- rform
  result$cform <- cform
  result$use_z <- use_z
  result$m <- m
  result$estimate <- res0$stat
  result$zstat <- res0$z
  result$se <- res0$se
  result$rerand_trt1 <- trt1
  result$alternative <- alternative
  result$pval <- calc$pval
  result$margin <- margin
  result$chg_ratio <- chg_ratio
  result$rdist <- calc$stat_trt1
  result$se_rdist <- sapply(res1, function(x) x$se)
  result$ninf_rdist1 <- calc$stat_trt1_shift1
  result$ninf_rdist2 <- calc$stat_trt1_shift2
  result$strata <- strata
  result$nstrata <- nstrata

  class(result) <- "rtloghr"
  result
}
