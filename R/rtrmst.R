#' Re-randomization test for restricted mean survival time (RMST)
#'
#' This function performs one-sided superiority or non-inferiority testing
#' based on re-randomization tests for RMST
#' in randomized controlled trials using minimization method.
#' It supports inference for the RMST difference (dRMST) with covariate
#' adjustment via an IPCW-based regression model,
#' and a stratified dRMST defined as a pooled dRMST across strata.
#' @param time A numeric vector indicating survival time.
#' @param event A numeric vector indicating event status
#'   (`1` = event, `0` = censored).
#' @param trt0 A numeric vector indicating the treatment assignment
#'   (`1` = test group, `0` = control group).
#' @param covdf A data.frame containing covariates used for randomization and/or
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
#' @param cov_adj A character string specifying the covariate-adjustment method.
#'   One of "stratification" or "regression".
#' @param p A numeric value between 0 and 1 specifying the allocation
#'   probability for reducing the total imbalance under minimization.
#'   This argument is used only when `rand = "ps"`.
#' @param bsize A positive integer or a vector of positive integers specifying
#'   the block size(s). If a vector is provided, the block size for each block
#'   is randomly chosen from the vector. The actual block size is calculated as
#'   `2 * bsize`. This argument is used only when `rand = "strblock"`.
#' @param weight Character string specifying the weight for calculating the
#'   stratified dRMST. Options include:
#'   * `"n"`: stratum-size weights (default).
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
#'   calculation.
#' @param margin A non-negative numeric value specifying the margin for
#'   the chosen estimand (default is 0).
#'   If `use_z = TRUE`, the margin is specified on the Z-statistic scale.
#'   When `margin = 0`, the procedure corresponds to a superiority test;
#'   when `margin > 0`, it corresponds to a non-inferiority test.
#' @param handling_rerand Option for handling cases where RMST cannot be
#'   computed in re-randomized datasets, as proposed by
#'   Horiguchi and Uno (2020).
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
#' # superiority test based on dRMST adjusted by IPCW approach.
#' a1 <- rtrmst(
#'   time = outcome, event = event, trt0 = trt0, covdf = covdf,
#'   rand = "minimization", p = 0.7, m = 100,
#'   cov_adj = "reg",
#'   rform = ~ c1 + c2 + c3,
#'   tau = 30
#' )
#' print(a1)
#'
#' # randomization-based 95% confidence interval
#' rbci(
#'   trt0 = trt0, trt1 = a1$rerand_trt1, rdist = a1$rdist, sobs = a1$estimate,
#'   l_init = -30, u_init = 30
#' )
#'
#' # superiority test based on stratified dRMST with sample size weights.
#' a2 <- rtrmst(
#'   time = outcome, event = event, trt0 = trt0, covdf = covdf,
#'   rand = "minimization", p = 0.7, m = 100,
#'   cov_adj = "str",
#'   rform = ~ c1 + c2 + c3,
#'   handling_obs = "extend_to_tau",
#'   tau = 30, weight = "n"
#' )
#' print(a2)
#'
#' # non-inferiority test with margin = 2 based on adjusted dRMST
#' a3 <- rtrmst(
#'   time = outcome, event = event, trt0 = trt0, covdf = covdf,
#'   rand = "minimization", p = 0.7, m = 100,
#'   cov_adj = "reg",
#'   rform = ~ c1 + c2 + c3,
#'   tau = 30,
#'   margin = 2
#' )
#' print(a3)
#'
#' # check the re-randomization distributions
#' hist(a1$rdist)
#' hist(a2$rdist)
#' hist(a3$ninf_rdist1) # modified GW method
#' hist(a3$ninf_rdist2, add = TRUE) # simple method
#' @export
rtrmst <- function(time, event, trt0, covdf,
                    rform, cform = NULL, m = 10000,
                    rand = c("simple", "strblock", "minimization"),
                    cov_adj = c("str", "reg"),
                    use_z = TRUE,
                    p = NULL, bsize = NULL,
                    weight = c("n", "invvar", "equal", "mh"),
                    alternative = c("greater", "less", "two_sided"),
                    tau,
                    margin = 0,
                    handling_rerand = c(
                      "extend_to_tau", "switch_to_event"
                    ),
                    handling_obs = c(
                      "none", "extend_to_tau", "switch_to_event"
                    ),
                    seed = 123) {
  rand <- match.arg(rand)
  cov_adj <- match.arg(cov_adj)
  weight <- match.arg(weight)
  alternative <- match.arg(alternative)
  handling_obs <- match.arg(handling_obs)
  handling_rerand <- match.arg(handling_rerand)

  if (!is.numeric(tau) || length(tau) != 1) {
    cli::cli_abort("`tau` must be a single numeric value.")
  }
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
  trt1 <- gentrt(
    rand = rand, trt0 = trt0, cov = rcov, rform = rform,
    bsize = bsize, p = p, n = n, m = m
  )

  if (cov_adj == "reg") {
    check0 <- check_rmst(
      time = time, event = event, arm = trt0, tau = tau,
      handling = handling_obs
    )
    tmp_time0 <- check0$time
    tmp_event0 <- check0$event
    tmp_tau0 <- check0$tau
    tmp <- rmst2(
      time = tmp_time0, status = tmp_event0, arm = trt0,
      tau = tmp_tau0, covariates = ccov
    )$RMST.difference.adjusted

    res0 <- list(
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
        tau = tmp_tau1, covariates = ccov
      )$RMST.difference.adjusted

      list(
        z = tmp["arm", "z"],
        stat = tmp["arm", "coef"],
        se = tmp["arm", "se(coef)"]
      )
    })
  }

  if (cov_adj == "str") {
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
        z = tmp$z, stat = tmp$sdrmst, se = tmp$se, nlos = tmp$nlos,
        case = tmp$case, note = tmp$note
      )
    })

    case_trt1 <- sapply(res1, function(x) x$case)
    note_trt1 <- sapply(res1, function(x) x$note)
    nlos_trt1 <- sapply(res1, function(x) x$nlos)
  }

  rt <- calcpval(
    trt1 = trt1, trt0 = trt0,
    res0 = res0, res1 = res1,
    margin = margin,
    alternative = alternative
  )

  out <- list()
  out$res0 <- res0
  out$rand <- rand
  out$p <- if (!is.null(p)) p else NA_character_
  out$bsize <- if (!is.null(bsize)) bsize else NA_real_
  out$rform <- rform
  out$cform <- cform
  out$tau <- tau
  out$use_z <- use_z
  out$cov_adj <- cov_adj
  out$weight <- if (cov_adj == "str") weight else NA_character_
  out$handling_obs <- handling_obs
  out$handling_rerand <- handling_rerand
  out$m <- m
  out$alternative <- alternative
  out$margin <- margin
  out$rt <- rt
  out$strata <- strata
  out$nstrata <- nstrata

  if (cov_adj == "str") {
    fit_by_stratum <- list(
      sub_estimate = sub_estimate,
      sub_se = sub_se,
      nlos_trt0 = nlos_trt0,
      nlos_trt1 = nlos_trt1,
      note_trt0 = note_trt0,
      note_trt1 = note_trt1,
      case_trt0 = case_trt0,
      case_trt1 = case_trt1
    )
    out$fit_by_stratum <- fit_by_stratum
  }

  class(out) <- "rtrmst"
  out
}
