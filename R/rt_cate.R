#' Re-randomization test for the categorical outcome.
#'
#' This function performs re-randomization tests for categorical outcomes
#'   in randomized controlled trials.
#'   It supports the risk difference, risk ratio, and odds ratio.
#'
#' @param data A data frame containing all relevant variables.
#' @param response A numeric vector indicating the binary outcome
#'   (1 = event, 0 = non-event) in \code{data}.
#' @param trt0 A numeric vector indicating the treatment assignment (test:\code{1} vs cont:\code{0}) in \code{data}.
#' @param cov A data.frame containing covariate vectors to be adjusted by randomization and/or anaylyses.
#' @param rform A formula specifying the stratification factors used in \code{trtps} (e.g., \code{~ c1 + c2 + c3}).
#' @param cform A formula specifying the covariates to be adjusted for in the analysis
#'   (e.g., \code{~ c1 + c2 + c3}).
#'   If unspecified, \code{cform} defaults to \code{rform}.
#' @param m An integer specifying the number of re-randomization to perform (default is 10000).
#' @param rand A character string specifying which randomization method to use.
#'  Options include: \code{"simple"} (default), \code{"strblock"}, and \code{"minimization"}.
#' @param p A numeric value between 0 and 1 specifying the allocation probability for
#'   reducing the total imbalance under minimization (default is \code{0.9}).
#'   This argument is used only when \code{rand = "ps"}.
#' @param bsize A positive integer or a vector of positive integers specifying
#'   the block size(s). If a vector is provided, the block size for each block
#'   is randomly chosen from the vector. The actual block size is calculated as
#'   \code{ntrt * bsize}. Default is \code{4}. This argument is used only when
#'   \code{rand = "strblock"}.
#' @param family Character string specifying the family of distribution.
#'   When \code{family = "binomial"}, the family is specified in the \code{glm} function.
#'   Otherwise, the family is specified in the \code{rqlm} function.
#'   Options include:
#'   \itemize{
#'     \item \code{"gaussian"}: adjusted risk difference using modified OLS (default).
#'     \item \code{"poisson"}: adjusted risk ratio using modified Poisson regression.
#'     \item \code{"binomial"}: adjusted odds ratio using logistic regression.
#'   }
#' @param alternative Character string specifying the alternative hypothesis.
#'   Options include:
#'   \itemize{
#'     \item \code{"greater"}: upper one-sided test.
#'     \item \code{"less"}: lower one-sided test.
#'     \item \code{"two.sided"}: two-sided test.
#'     \item \code{"all"}: returns all three p-values (upper, lower, and two-sided).
#'   }
#' @param zstat Logical; if \code{TRUE}, Z statistics are used for re-randomization test and
#'  returned instead of estimates (default is \code{FALSE}).
#' @param margin A non-negative numeric value specifying the margin for the chosen estimand.
#'   Applicable only when \code{est} is one of \code{"adj_drmst"}, \code{"str_drmst"},
#'   \code{"adj_loghr"}, or \code{"str_loghr"}.
#'   The scale of the margin must match the scale of the selected estimand.
#'   For example, if \code{est = "adj_loghr"}, the margin should be on the log-hazard
#'   ratio scale. If \code{zstat = TRUE}, the margin must be on the Z-statistic scale.
#'   When \code{margin = 0}, the procedure corresponds to a superiority test;
#'   when \code{margin > 0}, it corresponds to a non-inferiority test.
#' @param seed An integer seed for reproducibility (default is \code{123}).
#'
#' @examples
#' set.seed(1234)
#' n <- 50
#'
#' # Generate covariates and treatment assignment
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2/3, 1/3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2/3, 1/3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1/3, 2/3))
#' covmat <- data.frame(c1, c2, c3)
#' trt0 <- sbrand(cov = covmat, ntrt = 2, bsize = 2)$trt
#'
#' # Generate binary outcome
#' h0 <- 0.3
#' beta0 <- 0.1
#' r <- 0.1
#' p <- h0 + beta0*trt0 + r*c1 + r*c2 + r*c3
#' outcome <- rbinom(n = n, size = 1, prob = p)
#'
#' df <- data.frame(trt0, c1, c2, c3, outcome)
#' mean(outcome)
#'
#' # superiority test based on adjusted risk diff
#' rt_cate(data=df, response=outcome, trt0=trt0, cov=covmat, rand = "strblock",
#'         rform=~c1+c2+c3, family="gaussian", margin = 0,
#'         alternative="greater", m=500)
#' @export
rt_cate <- function(data, response, trt0, cov, rform, cform=NULL, m=10000,
                       rand=c("simple", "strblock", "minimization"),
                       p=0.7, bsize=4,
                       family=c("gaussian", "poisson", "binomial"),
                       alternative = c("greater", "less", "two.sided", "all"),
                       zstat=FALSE, margin=0, seed=123){
  rand <- match.arg(rand)
  alternative <- match.arg(alternative)
  family <- match.arg(family)

  if (is.null(cform)) {
    cform <- rform
  }

  if (length(margin) != 1 | margin < 0) {
    stop("`margin` must be a single numeric value >= 0.")
  }

  set.seed(seed)

  strata <- as.numeric(strata(cov))
  nstrata <- max(strata)
  n <- length(response)
  trt1 <- matrix(NA, n, m)

  if (rand == "simple"){
    for (i in 1:m) {
      trt1[, i] <- sample(trt0, replace = FALSE)
    }
  } else if (rand == "strblock"){
    for (i in 1:m) {
      trt1[, i] <- sbrand(cov=cov, bsize=bsize, ntrt=2)$trt
    }
  } else if (rand == "minimization"){
    for (i in 1:m) {
      trt1[, i] <- trtps(rform, data=cov, ntrt=2, p=p)
    }
  }

  form0  <- reformulate(c("trt0", all.vars(cform)), response="response")
  form1 <- as.formula(bquote(response ~ x + .(as.formula(cform)[[2]])))
  if (family == "binomial"){
    tmp <- summary(glm(form0, family = family, data=data))$coefficients
    res0 <- list(z=tmp["trt0", "z value"], stat=tmp["trt0", "Estimate"],
                 se=tmp["trt0", "Std. Error"])
    res1 <- apply(trt1, 2, function(x){
      tmpdat <- cbind(data, x = x)
      tmp <- summary(glm(form1, family = family, data = tmpdat))$coefficients
      list(z=tmp["x", "z value"], stat=tmp["x", "Estimate"], se=tmp["x", "Std. Error"])
    })
  } else{
    tmp <- rqlm(form0, family=family, data=data)
    res0 <- list(z=tmp["trt0", "coef"]/tmp["trt0", "SE"],
                 stat=tmp["trt0", "coef"], se=tmp["trt0", "SE"])
    res1 <- apply(trt1, 2, function(x){
      tmpdat <- cbind(data, x = x)
      tmp <- rqlm(form1, family=family, data=tmpdat)
      list(z=tmp["x","coef"]/tmp["x","SE"],
           stat=tmp["x","coef"], se=tmp["x","SE"])
    })
  }

  if (isTRUE(zstat)){
    stat_trt0 <- res0$z
    stat_trt1 <- sapply(res1, function(x) x$z)
    se_trt1 <- sapply(res1, function(x) x$se) # for margin
  } else{
    stat_trt0 <- res0$stat
    stat_trt1 <- sapply(res1, function(x) x$stat)
  }

  chg_ratio <- apply(trt1, 2, function(x){
    sumx <- sum(x)
    sum(x - trt0 == 1)/sumx + sum(x - trt0 == -1)/(n - sumx)
  })

  if (isTRUE(zstat)){
    stat_trt1_shift1 <- stat_trt1 - chg_ratio*margin/se_trt1
    stat_trt1_shift2 <- stat_trt1 - margin/se_trt1
  } else{
    stat_trt1_shift1 <- stat_trt1 - chg_ratio*margin
    stat_trt1_shift2 <- stat_trt1 - margin
  }

  if (margin != 0){
    p.gre1 <- sum(stat_trt1_shift1 - stat_trt0 >= 0, na.rm = TRUE) / m
    p.gre2 <- sum(stat_trt1_shift2 - stat_trt0 >= 0, na.rm = TRUE) / m
    pval <- c(p.gre1, p.gre2)
  } else {
    p.gre <- sum(stat_trt1 - stat_trt0 >= 0, na.rm = TRUE) / m
    p.les <- sum(stat_trt0 - stat_trt1 >= 0, na.rm = TRUE) / m
    p.two <- sum(stat_trt1 - abs(stat_trt0) >= 0, na.rm = TRUE) / m +
      sum(-abs(stat_trt0) - stat_trt1 >= 0, na.rm = TRUE) / m

    if (alternative == "greater") {
      pval <- p.gre
    }
    if (alternative == "less") {
      pval <- p.les
    }
    if (alternative == "two.sided") {
      pval <- p.two
    }
    if (alternative == "all") {
      pval <- c(greater = p.gre, less = p.les, two.sided = p.two)
    }
  }

  result <- list()
  result$family <- family
  result$rform <- rform
  result$cform <- cform
  result$zstat <- zstat
  result$m <- m
  result$estimate <- stat_trt0
  result$rerand_trt1 <- trt1
  result$alternative <- alternative
  result$pval <- pval
  result$margin <- margin
  result$chg_ratio <- chg_ratio
  result$rdist <- stat_trt1
  result$ninf_rdist1 <- stat_trt1_shift1
  result$ninf_rdist2 <- stat_trt1_shift2
  result$strata <- strata
  result$nstrata <- nstrata

  class(result) <- "rt_cate"
  result
}
