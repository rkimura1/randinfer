#' Re-randomization test for the categorical outcome
#'
#' This function performs re-randomization tests for categorical outcomes
#' in randomized controlled trials. It supports the risk difference,
#' risk ratio, and odds ratio.
#' @inheritParams rtrmst
#' @param response A numeric vector indicating the binary outcome
#' @param family Character string specifying the family of distribution.
#'   in the \code{rqlm} function.
#'   Options include:
#'   * `"gaussian"`: adjusted risk difference using modified OLS (default)
#'   * `"poisson"`: adjusted risk ratio using modified Poisson regression
#'
#' @examples
#' set.seed(12345)
#' n <- 50
#'
#' # Generate covariates and treatment assignment
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
#' covdf <- data.frame(c1, c2, c3)
#' trt0 <- sbrand(~ c1 + c2 + c3, data = covmat, ntrt = 2, bsize = 2)$trt
#'
#' # Generate binary outcome
#' h0 <- 0.3
#' beta0 <- 0.1
#' r <- 0.1
#' p <- h0 + beta0 * trt0 + r * c1 + r * c2 + r * c3
#' outcome <- rbinom(n = n, size = 1, prob = p)
#' mean(outcome)
#'
#' # superiority test based on log-RR via a modified poisson regression model
#' a1 <- rtrisk(
#'   response = outcome, trt0 = trt0, covdf = covdf, rand = "strblock",
#'   rform = ~ c1 + c2 + c3, family = "poisson", margin = 0, bsize = 2,
#'   alternative = "greater", m = 100, use_z = TRUE
#' )
#' a1
#'
#' # superiority test based on RD via a modified least-squares regression:
#' a2 <- rtrisk(
#'   response = outcome, trt0 = trt0, covdf = covdf, rand = "strblock",
#'   rform = ~ c1 + c2 + c3, family = "gaussian", margin = 0, bsize = 2,
#'   alternative = "greater", m = 100, use_z = TRUE
#' )
#' a2
#' @export
rtrisk <- function(response, trt0, covdf, rform, cform = NULL, m = 10000,
                   rand = c("simple", "strblock", "minimization"),
                   p = NULL, bsize = NULL,
                   family = c("gaussian", "poisson"),
                   alternative = c("greater", "less", "two_sided"),
                   use_z = TRUE, margin = 0, seed = 123) {
  rand <- match.arg(rand)
  alternative <- match.arg(alternative)
  family <- match.arg(family)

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
  n <- length(response)
  trt1 <- gentrt(
    rand = rand, trt0 = trt0, cov = rcov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )
  data <- cbind(response, trt0, ccov)

  form0 <- as.formula(bquote(response ~ trt0 + .(cform[[2]])))
  tmp <- rqlm(form0, family = family, data = data)
  res0 <- list(
    z = tmp["trt0", "coef"] / tmp["trt0", "SE"],
    stat = tmp["trt0", "coef"], se = tmp["trt0", "SE"]
  )

  form1 <- as.formula(bquote(response ~ x + .(cform[[2]])))
  res1 <- apply(trt1, 2, function(x) {
    tmpdat <- cbind(data, x = x)
    tmp <- rqlm(form1, family = family, data = tmpdat)
    list(
      z = tmp["x", "coef"] / tmp["x", "SE"],
      stat = tmp["x", "coef"], se = tmp["x", "SE"]
    )
  })

  rt <- calcpval(
    trt1 = trt1, trt0 = trt0,
    res0 = res0, res1 = res1,
    margin = margin,
    alternative = alternative
  )

  out <- list()

  out$res0 <- res0
  out$family <- family
  out$rand <- rand
  out$p <- if (!is.null(p)) p else NA_character_
  out$bsize <- if (!is.null(bsize)) bsize else NA_real_
  out$rform <- rform
  out$cform <- cform
  out$use_z <- use_z
  out$m <- m
  out$alternative <- alternative
  out$margin <- margin
  out$rt <- rt
  out$strata <- strata
  out$nstrata <- nstrata

  class(out) <- "rtcate"
  out
}
