#' @keywords internal
cox <- function(arm, beta0 = NULL, time, event, covdf, cform,
                ties, timefix, coef_nc = NULL) {
  ccov <- covdf[, all.vars(cform), drop = FALSE]

  data <- data.frame(
    .time = time,
    .event = event,
    .arm = arm,
    ccov
  )

  form <- stats::update(
    cform,
    Surv(.time, .event) ~ .arm + .
  )

  if (is.null(beta0)) {
    fit <- survival::coxph(form,
                           data = data,
                           ties = ties,
                           na.action = stats::na.fail,
                           control = survival::coxph.control(timefix = timefix),
                           x = TRUE, y = TRUE)
  } else {
    if (is.null(coef_nc)) {
      form_nc <- stats::update(
        form,
        substitute(. ~ . - .arm + offset(b0 * .arm), list(b0 = beta0))
      )

      fit_nc <- survival::coxph(
        form_nc,
        data = data,
        na.action = stats::na.fail,
        ties = ties,
        control = survival::coxph.control(timefix = timefix)
      )

      coef_nc <- stats::coef(fit_nc)
    }

    init <- c(beta0, coef_nc)

    fit <- survival::coxph(
      form,
      data = data,
      init = init,
      ties = ties,
      na.action = stats::na.fail,
      control = survival::coxph.control(
        timefix = timefix,
        iter.max = 0
      ),
      x = TRUE, y = TRUE
    )
  }

  sres <- as.matrix(stats::residuals(fit, type = "score"))

  if (is.null(colnames(sres))) {
    colnames(sres) <- names(stats::coef(fit))
  }

  bread <- fit$var
  meat <- crossprod(sres)

  vcov <- bread %*% meat %*% t(bread)
  se_robust <- sqrt(vcov[1, 1])
  se_model <- sqrt(bread[1, 1])
  est <- unname(stats::coef(fit)[".arm"])

  # sample scale
  list(
    fit = fit,
    est = est,
    se_robust = se_robust,
    se_model = se_model,
    score_contrib = sres,
    bread = bread,
    meat = meat,
    dispersion = 1,
    coef_nc = coef_nc
  )
}
