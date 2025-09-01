#' Re-randomization test for the survival outcome.
#'
#' This function performs one-sided superiority or non-inferiority testing based on re-randomization tests
#' for survival outcomes in randomized controlled trials using minimization method.
#' It supports the difference in restricted mean survival time (dRMST), log-rank test, and hazard ratio.
#'
#' @param data A data frame containing all relevant variables.
#' @param time A numeric vector indicating survival time in \code{data}.
#' @param event A numeric vector indicating event status (1 = event, 0 = censored) in \code{data}.
#' @param trt0 A numeric vector indicating the treatment assignment (test:\code{1} vs cont:\code{0}) in \code{data}.
#' @param cov A data.frame containing covariates used for randomization and/or adjustment in the analysis.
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
#' @param est Character string specifying which test statistic to compute.
#'   Options include:
#'   \itemize{
#'     \item \code{"adj_drmst"}: adjusted difference in RMST using IPCW (default).
#'     \item \code{"str_drmst"}: stratified difference in RMST.
#'     \item \code{"str_logrank"}: stratified log-rank score.
#'     \item \code{"adj_loghr"}: adjusted log-hazard ratio.
#'     \item \code{"str_loghr"}: stratified log-hazard ratio.
#'     \item \code{"str_maxcombo"}: stratified max-combo test statistic.
#'   }
#' @param w Character string specifying the weight for calculating the stratified dRMST.
#'   Options include:
#'   \itemize{
#'     \item \code{"n"}: standardization (default).
#'     \item \code{"invvar"}: inverse of variance weighting.
#'     \item \code{"equal"}: equal weights (see Hasegawa et al. 2020).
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
#' @param tau A numeric value specifying the truncation time for RMST calculation.
#'  Required only when \code{est} is \code{"adj_drmst"} or \code{"str_drmst"}.
#' @param rho,gamma Numeric vectors specifying the Fleming-Harrington-type weights
#'   used in the stratified MaxCombo test. Required only when \code{est = "str_maxcombo"}.
#'   If unspecified, the default values are \code{rho = c(0, 1, 1, 0)} and
#'   \code{gamma = c(0, 0, 1, 1)}.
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
#' n <- 100
#' # Generate covariates and treatment assignment
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2/3, 1/3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2/3, 1/3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1/3, 2/3))
#' trt0 <- trtps(~ c1 + c2 + c3, data = data.frame(c1, c2, c3), ntrt = 2, p = 0.7)
#'
#' # Simulate survival time
#' beta0 <- 0.5
#' beta1 <- 0.5
#' r <- -1
#' eps <- 0
#' lam0 <- 0.4*exp(beta0*trt0 + r*c1 + r*c2 + r*c3)
#' lam1 <- 0.4*exp(beta1*trt0 + r*c1 + r*c2 + r*c3)
#' x <- rexp(n, rate=1)
#' etime <- numeric(n)
#'
#' for (j in 1:n) {
#'   if(x[j] <= lam0[j]*eps) {
#'     etime[j] <- x[j]/lam0[j]
#'   } else {
#'     etime[j] <- eps + (x[j] - lam0[j]*eps)/lam1[j]
#'   }
#' }
#' ctime <- runif(n, min=20, max=40)
#' outcome <- ifelse(ctime < etime, ctime, etime)
#' event <- ifelse(ctime < etime, 0, 1)
#' covmat <- data.frame(c1, c2, c3)
#' df <- data.frame(trt0, c1, c2, c3, event, outcome)
#'
#' # superiority test based on adjusted dRMST
#' a1 <- rerandtest(data=df, time=outcome, event=event, trt0=trt0, cov=covmat,
#'                  rand="minimization", rform=~c1+c2+c3,
#'                  est="adj_drmst", m=500, tau=30)
#' print(a1)
#' # randomization-based 95% confidence interval
#' rbci(trt0=trt0, trt1=a1$rerand_trt1, rdist=a1$rdist, sobs=a1$estimate,
#'      l.init=-30, u.init=30)
#'
#' # non-inferiority test with margin = 2 based on adjusted dRMST
#' a2 <- rerandtest(data=df, time=outcome, event=event, trt0=trt0, cov=covmat, margin=2,
#'                  rand="minimization", rform=~c1+c2+c3,
#'                  est="adj_drmst", m=500, tau=30)
#' print(a2)
#'
#' # check the re-randomization distributions
#' hist(a1$rdist)
#' hist(a2$ninf_rdist1) # modified GW method
#' hist(a2$ninf_rdist2, add=TRUE) # simple method
#' @export
rerandtest <- function(data, time, event, trt0, cov, rform, cform=NULL, m=10000,
                       rand=c("simple", "strblock", "minimization"),
                       p=0.7, bsize=4,
                       est=c("adj_drmst", "str_drmst", "adj_loghr", "str_loghr", "str_maxcombo", "str_logrank"),
                       w=c("n", "invvar", "equal"),
                       alternative = c("greater", "less", "two.sided", "all"),
                       zstat=FALSE, tau = NULL, rho = NULL, gamma = NULL, margin=0, seed=123){
  rand <- match.arg(rand)
  est <- match.arg(est)
  w <- match.arg(w)
  alternative <- match.arg(alternative)

  if (is.null(cform)) {
    cform <- rform
  }

  if (length(margin) != 1 | margin < 0) {
    stop("`margin` must be a single numeric value >= 0.")
  }

  if (est %in% c("str_drmst", "adj_drmst")) {
    if (max(time) < tau){
      stop(sprintf("tau exceeds the maximum observed time: %.1f", max(time)))
    }
    if (sum(trt0 == 1) == 0 | sum(trt0 == 0) == 0) {
      stop(sprintf("at least one group does not contain any subjects."))
    }
  } else{
    if (!is.null(tau)) {
      warning(sprintf("tau is ignored since est = '%s' is selected.", est))
    }
    tau <- NULL
  }

  if (est == "str_maxcombo") {
    if (is.null(rho)) {
      rho <- c(0, 1, 1, 0)
    }
    if (is.null(gamma)) {
      gamma <- c(0, 0, 1, 1)
    }
    if (length(rho) != length(gamma)) {
      stop(sprintf("length mismatch: length(rho) = %d, length(gamma) = %d", length(rho), length(gamma)))
    }
  } else{
    if (!is.null(rho) || !is.null(gamma)) {
      warning(sprintf("rho and gamma are ignored since est = '%s' is selected.", est))
    }
    rho <- NULL
    gamma <- NULL
  }

  if (est %in% c("str_maxcombo", "str_logrank")) {
    if (margin != 0) {
      warning(sprintf("`margin` was set to 0 because est = '%s'.", est))
      margin <- 0
    }
  }

  set.seed(seed)

  subcov <- cov[, all.vars(cform), drop = FALSE]
  strata <- as.numeric(strata(subcov))
  nstrata <- max(strata)
  n <- length(time)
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

  if (est == "adj_drmst"){
    res0 <- rmst2(time=time, status=event, arm=trt0,
                  tau=tau, covariates=subcov)$RMST.difference.adjusted
    res1 <- apply(trt1, 2, function(x){
      check <- check_rmst(time=time, event=event, arm=x, tau=tau)
      tmp.time <- check$time
      drmst <- rmst2(time=tmp.time, status=event, arm=x,
                     tau=tau, covariates=subcov)$RMST.difference.adjusted
      list(z=drmst["arm", "z"], drmst=drmst["arm", "coef"], se=drmst["arm", "se(coef)"])
    })

    if (isTRUE(zstat)){
      stat_trt0 <- res0["arm", "z"]
      stat_trt1 <- sapply(res1, function(x) x$z)
      se_trt1 <- sapply(res1, function(x) x$se) # for margin
    } else{
      stat_trt0 <- res0["arm", "coef"]
      stat_trt1 <- sapply(res1, function(x) x$drmst)
    }
  }

  if (est == "str_drmst"){
    res0 <- sdrmst(time=time, event=event, group=trt0,
                   strata=strata, ns=nstrata, tau=tau, w=w)
    case_trt0 <- res0$case
    note_trt0 <- res0$note
    nlos_trt0 <- res0$nlos
    if (sum(nlos_trt0) != 0){
      warning(sprintf("In the observed dataset, dRMST could not be calculated in some strata, resulting in data exclusion (total %d subjects).",
                      sum(nlos_trt0)))
    }

    res1 <- apply(trt1, 2, function(x){
      drmst <- sdrmst(time=time, event=event, group=x,
                      strata=strata, ns=nstrata, tau=tau, w=w)
      list(z=drmst$z, drmst=drmst$sdrmst, se=drmst$se, nlos=drmst$nlos,
           case=drmst$case, note=drmst$note)
    })

    case_trt1 <- sapply(res1, function(x) x$case)
    note_trt1 <- sapply(res1, function(x) x$note)
    nlos_trt1 <- sapply(res1, function(x) x$nlos)

    if (isTRUE(zstat)){
      stat_trt0 <- res0$z
      stat_trt1 <- sapply(res1, function(x) x$z)
      se_trt1 <- sapply(res1, function(x) x$se) # for margin
    } else{
      stat_trt0 <- res0$sdrmst
      stat_trt1 <- sapply(res1, function(x) x$drmst)
    }
  }

  if (est == "adj_loghr"){
    form0  <- reformulate(c("trt0", all.vars(cform)), response="Surv(time, event)")
    res0 <- summary(coxph(form0, data=data))$coefficients

    form1 <- reformulate(c("x", all.vars(cform)), response="Surv(time, event)")
    res1 <- apply(trt1, 2, function(x){
      loghr <- summary(coxph(form1, data=data))$coefficients
      list(z=loghr["x", "z"], loghr=loghr["x", "coef"], se=loghr["x", "se(coef)"])
    })

    if(isTRUE(zstat)){
      stat_trt0 <- res0["trt0", "z"]
      stat_trt1 <- sapply(res1, function(x) x$z)
      se_trt1 <- sapply(res1, function(x) x$se) # for margin
    } else{
      stat_trt0 <- res0["trt0", "coef"]
      stat_trt1 <- sapply(res1, function(x) x$loghr)
    }
  }

  if (est == "str_loghr"){
    sform <- call("strata", cform[[2]])
    form0 <- as.formula(bquote(Surv(time, event) ~ trt0 + .(sform)))
    res0 <- summary(coxph(form0, data=data))$coefficients

    form1 <- as.formula(bquote(Surv(time, event) ~ x + .(sform)))
    res1 <- apply(trt1, 2, function(x){
      loghr <- summary(coxph(form1, data=data))$coefficients
      list(z=loghr["x", "z"], loghr=loghr["x", "coef"], se=loghr["x", "se(coef)"])
    })

    if(isTRUE(zstat)){
      stat_trt0 <- res0["trt0", "z"]
      stat_trt1 <- sapply(res1, function(x) x$z)
      se_trt1 <- sapply(res1, function(x) x$se) # for margin
    } else{
      stat_trt0 <- res0["trt0", "coef"]
      stat_trt1 <- sapply(res1, function(x) x$loghr)
    }
  }

  if (est == "str_maxcombo"){
    stat_trt0 <- MCtest(time=time, event=event, group=trt0, rho = c(0, 1, 1, 0),
                        gamma = c(0, 0, 1, 1), strata=strata, ns=nstrata)$maxz1

    stat_trt1 <- apply(trt1, 2, function(x){
      stat_trt1 <- MCtest(time=time, event=event, group=x, rho = c(0, 1, 1, 0),
                          gamma = c(0, 0, 1, 1), strata=strata, ns=nstrata)$maxz1
      stat_trt1
    })
  }

  if (est == "str_logrank"){
    if (isTRUE(zstat)){
      stat_trt0 <- swlrtest(time = time, event = event, group = trt0,
                            strata=strata, ns=nstrata, rho = rho, gamma = gamma)$z
      stat_trt1 <- apply(trt1, 2, function(x){
        stat_trt1 <- swlrtest(time = time, event = event, group = x,
                              strata=strata, ns=nstrata, rho = rho, gamma = gamma)$z
        stat_trt1
      })
    } else{
      stat_trt0 <- swlrtest(time = time, event = event, group = trt0,
                            strata=strata, ns=nstrata, rho = rho, gamma = gamma)$score
      stat_trt1 <- apply(trt1, 2, function(x){
        stat_trt1 <- swlrtest(time = time, event = event, group = x,
                              strata=strata, ns=nstrata, rho = rho, gamma = gamma)$score
        stat_trt1
      })
    }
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
  result$estimand <- est
  result$rform <- rform
  result$cform <- cform
  result$tau <- if (!is.null(tau)) tau else NA_real_
  result$zstat <- zstat
  result$w <- if (est == "str_drmst") w else NA_character_
  result$m <- m
  result$rho <- if (!is.null(rho)) rho else NA_real_
  result$gamma <- if (!is.null(gamma)) gamma else NA_real_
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

  if (est == "str_drmst"){
    result$nlos_trt0 <- nlos_trt0
    result$nlos_trt1 <- nlos_trt1
    result$note_trt0 <- note_trt0
    result$note_trt1 <- note_trt1
    result$case_trt0 <- case_trt0
    result$case_trt1 <- case_trt1
  } else{
    result$nlos_trt0 <- NA
    result$nlos_trt1 <- NA
    result$note_trt0 <- NA
    result$note_trt1 <- NA
    result$case_trt0 <- NA_real_
    result$case_trt1 <- NA_real_
  }

  class(result) <- "rerandtest"
  result
}
