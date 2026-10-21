#' @keywords internal
cox <- function(arm, beta0 = NULL, time, event, covdf, cform,
                strat = FALSE, strata = NULL, ties) {
  ccov <- covdf[, all.vars(cform), drop = FALSE]

  data <- data.frame(
    time = time,
    event = event,
    arm = arm,
    ccov
  )

  if (!strat) {
    form_full <- stats::update(
      cform,
      Surv(time, event) ~ arm + .
    )
  } else {
    data$strata <- strata
    form_full <- Surv(time, event) ~ arm + strata(strata)
  }

  if (is.null(beta0)) {
    fit <- survival::coxph(form_full,
                           data = data,
                           ties = ties,
                           na.action = stats::na.fail,
                           x = TRUE, y = TRUE)
  } else {
    data$off <- beta0 * data$arm
    if (!strat) {
      form_restricted <- stats::update(
        cform,
        Surv(time, event) ~ . + offset(off)
      )

      fit_restricted <- survival::coxph(
        form_restricted,
        data = data,
        na.action = stats::na.fail,
        ties = ties
      )

      init <- c(beta0, stats::coef(fit_restricted))
    } else{
      init <- beta0
    }

    fit <- survival::coxph(
      form_full,
      data = data,
      init = init,
      ties = ties,
      na.action = stats::na.fail,
      x = TRUE, y = TRUE,
      iter.max = 0
    )
  }

  sres <- stats::residuals(fit, type = "score")
  sres <- as.matrix(sres)

  if (is.null(colnames(sres))) {
    colnames(sres) <- names(stats::coef(fit))
  }

  bread <- fit$var
  meat <- crossprod(sres)

  vcov <- bread %*% meat %*% t(bread)
  se <- sqrt(vcov[1, 1])
  est <- unname(stats::coef(fit)["arm"])

  # sample scale
  list(
    fit = fit,
    est = est,
    se = se,
    score_contrib = sres,
    bread = bread,
    meat = meat
  )
}
