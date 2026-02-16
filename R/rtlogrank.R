#' Re-randomization test for the log-rank test.
#'
#' This function performs one-sided superiority or non-inferiority testing
#' based on re-randomization tests for survival outcomes
#' in randomized controlled trials using minimization method.
#' It supports the difference in restricted mean survival time (dRMST),
#' log-rank test, and hazard ratio.
#' @inheritParams rtrmst
#' @param rho,gamma Numeric vectors specifying the Fleming–Harrington-type
#'   weights used in the stratified log-rank test.
#'   Both default to `0`, corresponding to the standard log-rank test.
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
rtlogrank <- function(time, event, trt0, cov,
                       rform, cform = NULL, m = 10000,
                       rand = c("simple", "strblock", "minimization"),
                       p = NULL, bsize = NULL,
                       alternative = c("greater", "less", "two_sided"),
                       use_z = FALSE, rho = NULL, gamma = NULL,
                       seed = 123) {
  rand <- match.arg(rand)
  est <- match.arg(est)
  alternative <- match.arg(alternative)

  if (is.null(rho)) {
    rho <- 0
  }
  if (is.null(gamma)) {
    gamma <- 0
  }
  if (length(rho) != 1 || length(gamma) != 1) {
    cli::cli_abort(
      "`rho` and  `gamma` must be a single numeric value"
    )
  }
  if (is.null(cform)) {
    cform <- rform
  }

  set.seed(seed)
  subcov <- cov[, all.vars(cform), drop = FALSE]
  strata <- as.numeric(strata(subcov))
  nstrata <- max(strata)
  n <- length(time)
  trt1 <- gentrt(
    rand = rand, trt0 = trt0, cov = cov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )

  tmp <- swlrtest(
    time = time, event = event, group = trt0,
    strata = strata, ns = nstrata, rho = rho, gamma = gamma
  )
  res0 <- list(z = tmp$z, stat = tmp$score, se = NA_real_)
  res1 <- apply(trt1, 2, function(x) {
    tmp <- swlrtest(
      time = time, event = event, group = x,
      strata = strata, ns = nstrata, rho = rho, gamma = gamma
    )
    list(z = tmp$z, stat = tmp$score, se = NA_real_)
  })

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
  result$estimand <- est
  result$rand <- rand
  result$p <- if (!is.null(p)) p else NA_character_
  result$bsize <- if (!is.null(bsize)) bsize else NA_real_
  result$rform <- rform
  result$cform <- cform
  result$use_z <- use_z
  result$m <- m
  result$rho <- if (!is.null(rho)) rho else NA_real_
  result$gamma <- if (!is.null(gamma)) gamma else NA_real_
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

  class(result) <- "rtlogrank"
  result
}
