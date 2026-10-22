#' @keywords internal
cox <- function(arm, beta0 = NULL, time, event, covdf, cform, ties) {
  ccov <- covdf[, all.vars(cform), drop = FALSE]

  data <- data.frame(
    time = time,
    event = event,
    arm = arm,
    ccov
  )

  form <- stats::update(
    cform,
    Surv(time, event) ~ arm + .
  )

  if (is.null(beta0)) {
    fit <- survival::coxph(form,
                           data = data,
                           ties = ties,
                           na.action = stats::na.fail,
                           x = TRUE, y = TRUE)
  } else {
    form_nc <- stats::update(
      form,
      substitute(. ~ . - arm + offset(b0 * arm), list(b0 = beta0))
    )

    fit_nc <- survival::coxph(
      form_nc,
      data = data,
      na.action = stats::na.fail,
      ties = ties
    )

    init <- c(beta0, stats::coef(fit_nc))

    fit <- survival::coxph(
      form,
      data = data,
      init = init,
      ties = ties,
      na.action = stats::na.fail,
      x = TRUE, y = TRUE,
      iter.max = 0
    )
  }

  sres <- as.matrix(stats::residuals(fit, type = "score"))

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
