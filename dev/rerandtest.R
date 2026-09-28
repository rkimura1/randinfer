#' Re-randomization test for the survival outcome
#'
#' This function performs one-sided superiority or non-inferiority testing
#' based on re-randomization tests for survival outcomes
#' in randomized controlled trials using minimization method.
#' It supports the difference in restricted mean survival time (dRMST),
#' log-rank test, and hazard ratio.
#' @param data A data frame containing all relevant variables.
#' @param time A numeric vector indicating survival time in `data`.
#' @param event A numeric vector indicating event status
#'   (`1` = event, `0` = censored) in `data`.
#' @param trt0 A numeric vector indicating the treatment assignment
#'   (`1` = test group, `0` = control group) in `data`.
#' @param cov A data.frame containing covariates used for randomization and/or
#'   adjustment in the analysis.
#' @param rform A formula specifying the stratification factors used in
#'   `trtps` (e.g., `~ c1 + c2 + c3`).
#' @param cform A formula specifying the covariates to be adjusted for
#'   in the analysis (e.g., `~ c1 + c2 + c3`).
#'   If unspecified, `cform` defaults to `rform`.
#' @param m An integer specifying the number of re-randomization to perform
#'   (default is `10000`).
#' @param rand A character string specifying which randomization method to use.
#'   Options include: `"simple"` (default), `"strblock"`,
#'   and `"minimization"`.
#' @param p A numeric value between 0 and 1 specifying the allocation
#'   probability for reducing the total imbalance under minimization.
#'   This argument is used only when `rand = "ps"`.
#' @param bsize A positive integer or a vector of positive integers specifying
#'   the block size(s). If a vector is provided, the block size for each block
#'   is randomly chosen from the vector. The actual block size is calculated as
#'   `2 * bsize`. This argument is used only when `rand = "strblock"`.
#' @param est Character string specifying which test statistic to compute.
#'   Options include:
#'   * `"adj_drmst"`: adjusted difference in RMST using IPCW (default).
#'   * `"str_drmst"`: stratified difference in RMST.
#'   * `"str_logrank"`: stratified log-rank score.
#'   * `"adj_loghr"`: adjusted log-hazard ratio.
#'   * `"str_loghr"`: stratified log-hazard ratio.
#'   * `"str_maxcombo"`: Stratified max-combo test statistic.
#' @param weight Character string specifying the weight for calculating the
#'   stratified dRMST. Options include:
#'   * `"n"`: standardization (default).
#'   * `"invvar"`: inverse of variance weighting.
#'   * `"equal"`: equal weights (see Hasegawa et al. 2020).
#'   * `"mh"`: Mantel–Haenszel type weights.
#' @param alternative Character string specifying the alternative hypothesis.
#'   Options include:
#'   * `"greater"`: upper one-sided test.
#'   * `"less"`: lower one-sided test.
#'   * `"two_sided"`: two-sided test.
#' @param use_z Logical; if `TRUE`, Z statistics are used for
#'   re-randomization test and returned instead of estimates
#'   (default is `FALSE`).
#' @param tau A numeric value specifying the truncation time for RMST
#'   calculation. Required only when `est` is `"adj_drmst"`
#'   or `"str_drmst"`.
#' @param rho,gamma Numeric vectors specifying the Fleming–Harrington-type
#'   weights used in the stratified log-rank test and MaxCombo test.
#'   * If `est` is `"str_logrank"` and `rho`, `gamma` are unspecified,
#'     both default to `0`, corresponding to the standard log-rank test.
#'   * If `est` is `"str_maxcombo"`, the default values are
#'     `rho = c(0, 1, 1, 0)` and `gamma = c(0, 0, 1, 1)`.
#' @param margin A non-negative numeric value specifying the margin for
#'   the chosen estimand (default is 0). Applicable only when `est` is one of
#'   `"adj_drmst"`, `"str_drmst"`, `"adj_loghr"`, or `"str_loghr"`.
#'   The scale of the margin must match the scale of
#'   the selected estimand. For example, if `est = "adj_loghr"`,
#'   the margin should be on the log-hazard ratio scale. If `use_z = TRUE`,
#'   the margin must be on the Z-statistic scale.
#'   When `margin = 0`, the procedure corresponds to a superiority test;
#'   when `margin > 0`, it corresponds to a non-inferiority test.
#' @param handling_rerand Option for handling cases where RMST cannot be
#'   computed in re-randomized datasets, as proposed by Horiguchi and Uno (2020).
#'   Options include:
#'   * `extend_to_tau`: extends the right tail of Kaplan-Meier plot
#'     horizontally to tau (default).
#'   * `switch_to_event`: switches the last censored observation to
#'     the event observation.
#' @param handling_obs Option for handling cases where RMST cannot be computed
#'   in the observed dataset.
#'   * `none`: do not apply any special handling (default).
#'   * `extend_to_tau`: extends the right tail of Kaplan-Meier plot
#'     horizontally to tau (default).
#'   * `switch_to_event`: switches the last censored observation to
#'     the event observation.
#' @param seed An integer seed for reproducibility (default is `123`).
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
rerandtest <- function(data, time, event, trt0, cov,
                       rform, cform = NULL, m = 10000,
                       rand = c("simple", "strblock", "minimization"),
                       p = NULL, bsize = NULL,
                       est = c(
                         "adj_drmst", "str_drmst", "adj_loghr", "str_loghr",
                         "str_maxcombo", "str_logrank"
                       ),
                       weight = c("n", "invvar", "equal", "mh"),
                       alternative = c("greater", "less", "two_sided"),
                       use_z = FALSE, tau = NULL, rho = NULL, gamma = NULL,
                       margin = 0,
                       handling_rerand = c("extend_to_tau", "switch_to_event"),
                       handling_obs = c(
                         "none", "extend_to_tau", "switch_to_event"
                       ),
                       seed = 123) {
  rand <- match.arg(rand)
  est <- match.arg(est)
  weight <- match.arg(weight)
  alternative <- match.arg(alternative)
  handling_obs <- match.arg(handling_obs)
  handling_rerand <- match.arg(handling_rerand)

  args <- check_args(
    rform = rform,
    cform = cform,
    est = est,
    tau = tau,
    rho = rho,
    gamma = gamma,
    margin = margin,
    use_z = use_z,
    trt0 = trt0,
    time = time
  )

  cform <- args$cform
  tau <- args$tau
  rho <- args$rho
  gamma <- args$gamma
  margin <- args$margin
  use_z <- args$use_z

  set.seed(seed)
  subcov <- cov[, all.vars(cform), drop = FALSE]
  strata <- as.numeric(strata(subcov))
  nstrata <- max(strata)
  n <- length(time)
  trt1 <- gentrtmat(
    rand = rand, trt0 = trt0, cov = cov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )

  if (est == "adj_drmst") {
    check0 <- check_rmst(
      time = time, event = event, arm = trt0, tau = tau,
      handling = handling_obs
    )
    tmp_time0 <- check0$time
    tmp_event0 <- check0$event
    tmp_tau0 <- check0$tau
    tmp <- rmst2(
      time = tmp_time0, status = tmp_event0, arm = trt0,
      tau = tmp_tau0, covariates = subcov
    )$RMST.difference.adjusted

    res0 <- list(
      fit = tmp,
      z = tmp["arm", "z"],
      stat = tmp["arm", "coef"],
      se = tmp["arm", "se(coef)"]
    )

    res1 <- apply(trt1, 2, function(x) {
      check1 <- check_rmst(
        time = time, event = event, arm = x, tau = tau,
        handling = handling_rerand
      )
      tmp_time1 <- check1$time
      tmp_event1 <- check1$event
      tmp_tau1 <- check1$tau
      tmp <- rmst2(
        time = tmp_time1, status = tmp_event1, arm = x,
        tau = tmp_tau1, covariates = subcov
      )$RMST.difference.adjusted

      list(
        fit = tmp,
        z = tmp["arm", "z"],
        stat = tmp["arm", "coef"],
        se = tmp["arm", "se(coef)"]
      )
    })
  }

  if (est == "str_drmst") {
    tmp <- sdrmst(
      time = time, event = event, group = trt0,
      strata = strata, ns = nstrata, tau = tau, weight = weight,
      handling = handling_obs
    )
    res0 <- list(z = tmp$z, stat = tmp$sdrmst, se = tmp$se)
    sub_estimate <- tmp$sub_drmst
    sub_se <- tmp$sub_se
    case_trt0 <- tmp$case
    note_trt0 <- tmp$note
    nlos_trt0 <- tmp$nlos

    res1 <- apply(trt1, 2, function(x) {
      tmp <- sdrmst(
        time = time, event = event, group = x,
        strata = strata, ns = nstrata, tau = tau, weight = weight,
        handling = handling_rerand
      )
      list(
        fit = tmp,
        z = tmp$z,
        stat = tmp$sdrmst,
        se = tmp$se,
        nlos = tmp$nlos, case = tmp$case, note = tmp$note
      )
    })

    case_trt1 <- sapply(res1, function(x) x$case)
    note_trt1 <- sapply(res1, function(x) x$note)
    nlos_trt1 <- sapply(res1, function(x) x$nlos)
  }

  if (est == "adj_loghr") {
    form0 <- reformulate(
      c("trt0", all.vars(cform)),
      response = "Surv(time, event)"
    )
    tmp <- summary(coxph(form0, data = data))$coefficients
    res0 <- list(
      fit = tmp,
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
        fit = tmp,
        z = tmp["x", "z"],
        stat = tmp["x", "coef"],
        se = tmp["x", "se(coef)"]
      )
    })
  }

  if (est == "str_loghr") {
    sform <- call("strata", cform[[2]])
    form0 <- as.formula(bquote(Surv(time, event) ~ trt0 + .(sform)))
    tmp <- summary(coxph(form0, data = data))$coefficients
    res0 <- list(
      fit = tmp,
      z = tmp["trt0", "z"],
      stat = tmp["trt0", "coef"],
      se = tmp["trt0", "se(coef)"]
    )

    form1 <- as.formula(bquote(Surv(time, event) ~ x + .(sform)))
    res1 <- apply(trt1, 2, function(x) {
      tmpdat <- cbind(data, x = x)
      tmp <- summary(coxph(form1, data = tmpdat))$coefficients
      list(
        fit = tmp,
        z = tmp["x", "z"],
        stat = tmp["x", "coef"],
        se = tmp["x", "se(coef)"]
      )
    })
  }

  if (est == "str_maxcombo") {
    tmp <- mctest(
      time = time, event = event, group = trt0,
      alternative = alternative,
      rho = rho, gamma = gamma,
      strata = strata, ns = nstrata
    )
    res0 <- list(z = tmp$mcz, stat = NA_real_, se = NA_real_)

    res1 <- apply(trt1, 2, function(x) {
      tmp <- mctest(
        time = time, event = event, group = x,
        alternative = alternative,
        rho = rho, gamma = gamma,
        strata = strata, ns = nstrata
      )
      list(z = tmp$mcz, stat = NA_real_, se = NA_real_)
    })
  }

  if (est == "str_logrank") {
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
  result$n <- n
  result$estimand <- est
  result$rand <- rand
  result$p <- if (!is.null(p)) p else NA_character_
  result$bsize <- if (!is.null(bsize)) bsize else NA_real_
  result$rform <- rform
  result$cform <- cform
  result$tau <- if (!is.null(tau)) tau else NA_real_
  result$use_z <- use_z
  result$weight <- if (est == "str_drmst") weight else NA_character_
  result$handling_obs <- if (!is.null(handling_obs)) handling_obs else NA_character_
  result$handling_rerand <- if (!is.null(handling_rerand)) handling_rerand else NA_character_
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
  result$fit_rdist <- sapply(res1, function(x) x$fit)
  result$ninf_rdist1 <- calc$stat_trt1_shift1
  result$ninf_rdist2 <- calc$stat_trt1_shift2
  result$strata <- strata
  result$nstrata <- nstrata

  if (est == "str_drmst") {
    result$sub_estimate <- sub_estimate
    result$sub_se <- sub_se
    result$nlos_trt0 <- nlos_trt0
    result$nlos_trt1 <- nlos_trt1
    result$note_trt0 <- note_trt0
    result$note_trt1 <- note_trt1
    result$case_trt0 <- case_trt0
    result$case_trt1 <- case_trt1
  } else {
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
