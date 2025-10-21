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
#'     \item \code{"mh"}: Mantel–Haenszel type weights.
#'   }
#' @param alternative Character string specifying the alternative hypothesis.
#'   Options include:
#'   \itemize{
#'     \item \code{"greater"}: upper one-sided test.
#'     \item \code{"less"}: lower one-sided test.
#'     \item \code{"two.sided"}: two-sided test.
#'     \item \code{"all"}: returns all three p-values (upper, lower, and two-sided).
#'   }
#' @param use_z Logical; if \code{TRUE}, Z statistics are used for re-randomization test and
#'  returned instead of estimates (default is \code{FALSE}).
#' @param tau A numeric value specifying the truncation time for RMST calculation.
#'  Required only when \code{est} is \code{"adj_drmst"} or \code{"str_drmst"}.
#' @param rho,gamma Numeric vectors specifying the Fleming–Harrington-type weights
#'   used in the stratified log-rank test and MaxCombo test.
#'   \itemize{
#'     \item If \code{est = "str_logrank"} and \code{rho}, \code{gamma} are unspecified,
#'       both default to 0, corresponding to the standard log-rank test.
#'     \item If \code{est = "str_maxcombo"}, the default values are
#'       \code{rho = c(0, 1, 1, 0)} and \code{gamma = c(0, 0, 1, 1)}.
#'   }
#' @param margin A non-negative numeric value specifying the margin for the chosen estimand.
#'   Applicable only when \code{est} is one of \code{"adj_drmst"}, \code{"str_drmst"},
#'   \code{"adj_loghr"}, or \code{"str_loghr"}.
#'   The scale of the margin must match the scale of the selected estimand.
#'   For example, if \code{est = "adj_loghr"}, the margin should be on the log-hazard
#'   ratio scale. If \code{use_z = TRUE}, the margin must be on the Z-statistic scale.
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
                       est=c("adj_drmst", "str_drmst", "adj_loghr", "str_loghr",
                             "str_maxcombo", "str_logrank"),
                       w=c("n", "invvar", "equal", "mh"),
                       alternative = c("greater", "less", "two.sided", "all"),
                       use_z=FALSE, tau = NULL, rho = NULL, gamma = NULL, margin=0, seed=123){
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
    if (is.null(tau)) {
      stop("tau must be specified for dRMST-based estimation.")
    }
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
      stop(sprintf("length mismatch: length(rho) = %d, length(gamma) = %d",
                   length(rho), length(gamma)))
    }
    if (!isTRUE(use_z)) {
      warning("`str_maxcombo` only supports use_z = TRUE. Automatically set use_z = TRUE.")
      use_z <- TRUE
    }
    if (margin != 0) {
      warning("`margin` was set to 0 because the stratified maxcombo test does not support margins.")
      margin <- 0
    }
  } else if (est == "str_logrank") {
    if (is.null(rho)) {
      rho <- 0
    }
    if (is.null(gamma)) {
      gamma <- 0
    }
    if (margin != 0) {
      warning("`margin` was set to 0 because the stratified logrank test does not support margins.")
      margin <- 0
    }
  } else {
    if (!is.null(rho) || !is.null(gamma)) {
      warning(sprintf("rho and gamma are ignored since est = '%s' is selected.", est))
    }
    rho <- NULL
    gamma <- NULL
  }

  set.seed(seed)
  subcov <- cov[, all.vars(cform), drop = FALSE]
  strata <- as.numeric(strata(subcov))
  nstrata <- max(strata)
  n <- length(time)
  trt1 <- gentrt(rand=rand, trt0=trt0, cov=cov, rform=rform,
                 bsize=bsize, p=p, n=n, m=m)

  if (est == "adj_drmst"){
    tmp <- rmst2(time=time, status=event, arm=trt0,
                  tau=tau, covariates=subcov)$RMST.difference.adjusted
    res0 <- list(z=tmp["arm", "z"], stat=tmp["arm", "coef"],
                 se=tmp["arm", "se(coef)"])

    res1 <- apply(trt1, 2, function(x){
      check <- check_rmst(time=time, event=event, arm=x, tau=tau)
      tmp.time <- check$time
      tmp <- rmst2(time=tmp.time, status=event, arm=x,
                     tau=tau, covariates=subcov)$RMST.difference.adjusted
      list(z=tmp["arm", "z"], stat=tmp["arm", "coef"], se=tmp["arm", "se(coef)"])
    })
  }

  if (est == "str_drmst"){
    tmp <- sdrmst(time=time, event=event, group=trt0,
                   strata=strata, ns=nstrata, tau=tau, w=w)
    res0 <- list(z=tmp$z, stat=tmp$sdrmst, se=tmp$se)
    case_trt0 <- tmp$case
    note_trt0 <- tmp$note
    nlos_trt0 <- tmp$nlos
    if (sum(nlos_trt0) != 0){
      warning(sprintf("In the observed dataset, dRMST could not be calculated in some strata, resulting in data exclusion (total %d subjects).",
                      sum(nlos_trt0)))
    }

    res1 <- apply(trt1, 2, function(x){
      tmp <- sdrmst(time=time, event=event, group=x,
                      strata=strata, ns=nstrata, tau=tau, w=w)
      list(z=tmp$z, stat=tmp$sdrmst, se=tmp$se, nlos=tmp$nlos,
           case=tmp$case, note=tmp$note)
    })

    case_trt1 <- sapply(res1, function(x) x$case)
    note_trt1 <- sapply(res1, function(x) x$note)
    nlos_trt1 <- sapply(res1, function(x) x$nlos)
  }

  if (est == "adj_loghr"){
    form0  <- reformulate(c("trt0", all.vars(cform)), response="Surv(time, event)")
    tmp <- summary(coxph(form0, data=data))$coefficients
    res0 <- list(z=tmp["trt0", "z"], stat=tmp["trt0", "coef"],
                 se=tmp["trt0", "se(coef)"])

    form1 <- reformulate(c("x", all.vars(cform)), response="Surv(time, event)")
    res1 <- apply(trt1, 2, function(x){
      tmpdat <- cbind(data, x=x)
      tmp <- summary(coxph(form1, data=tmpdat))$coefficients
      list(z=tmp["x", "z"], stat=tmp["x", "coef"], se=tmp["x", "se(coef)"])
    })
  }

  if (est == "str_loghr"){
    sform <- call("strata", cform[[2]])
    form0 <- as.formula(bquote(Surv(time, event) ~ trt0 + .(sform)))
    tmp <- summary(coxph(form0, data=data))$coefficients
    res0 <- list(z=tmp["trt0", "z"], stat=tmp["trt0", "coef"],
                 se=tmp["trt0", "se(coef)"])

    form1 <- as.formula(bquote(Surv(time, event) ~ x + .(sform)))
    res1 <- apply(trt1, 2, function(x){
      tmpdat <- cbind(data, x=x)
      tmp <- summary(coxph(form1, data=tmpdat))$coefficients
      list(z=tmp["x", "z"], stat=tmp["x", "coef"], se=tmp["x", "se(coef)"])
    })
  }

  if (est == "str_maxcombo"){
    tmp <- MCtest(time=time, event=event, group=trt0, rho = rho,
                        gamma = gamma, strata=strata, ns=nstrata)
    res0 <- list(z=tmp$maxz1, stat=NA_real_, se=NA_real_)

    res1 <- apply(trt1, 2, function(x){
      tmp <- MCtest(time=time, event=event, group=x, rho=rho,
                          gamma=gamma, strata=strata, ns=nstrata)
      list(z=tmp$maxz1, stat=NA_real_, se=NA_real_)
    })
  }

  if (est == "str_logrank"){
    tmp <- swlrtest(time = time, event = event, group = trt0,
                    strata=strata, ns=nstrata, rho = rho, gamma = gamma)
    res0 <- list(z=tmp$z, stat=tmp$score, se=NA_real_)
    res1 <- apply(trt1, 2, function(x){
      tmp <- swlrtest(time = time, event = event, group = x,
                            strata=strata, ns=nstrata, rho = rho, gamma = gamma)
      list(z=tmp$z, stat=tmp$score, se=NA_real_)
    })
  }

  chg_ratio <- apply(trt1, 2, function(x){
    sumx <- sum(x)
    sum(x - trt0 == 1)/sumx + sum(x - trt0 == -1)/(n - sumx)
  })

  calc <- calcpval(
    use_z = use_z, res0 = res0, res1 = res1,
    margin = margin, alternative = alternative,
    chg_ratio = chg_ratio
  )

  result <- list()
  result$estimand <- est
  result$rform <- rform
  result$cform <- cform
  result$tau <- if (!is.null(tau)) tau else NA_real_
  result$use_z <- use_z
  result$w <- if (est == "str_drmst") w else NA_character_
  result$m <- m
  result$rho <- if (!is.null(rho)) rho else NA_real_
  result$gamma <- if (!is.null(gamma)) gamma else NA_real_
  result$estimate <- res0$stat
  result$zstat <- res0$z
  result$rerand_trt1 <- trt1
  result$alternative <- alternative
  result$pval <- calc$pval
  result$margin <- margin
  result$chg_ratio <- chg_ratio
  result$rdist <- calc$stat_trt1
  result$ninf_rdist1 <- calc$stat_trt1_shift1
  result$ninf_rdist2 <- calc$stat_trt1_shift2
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
