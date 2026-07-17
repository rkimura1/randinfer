cox_score <- function(trt, nullbeta, time, event, covdf, cform) {
  ccov <- covdf[, all.vars(cform), drop = FALSE]

  data <- data.frame(
    time = time,
    event = event,
    trt = trt,
    ccov
  )

  data$off <- nullbeta * data$trt

  form_full <- as.formula(
    bquote(Surv(time, event) ~ trt + .(cform[[2]]))
  )

  form_restricted <- as.formula(
    bquote(Surv(time, event) ~ .(cform[[2]]) + offset(off))
  )

  fit_restricted <- coxph(form_restricted, data = data)

  fit <- coxph(
    form_full,
    data = data, x = TRUE, y = TRUE,
    init = c(nullbeta, coef(fit_restricted)),
    iter.max = 0
  )

  sres <- residuals(fit, type = "score")

  sres <- as.matrix(sres)

  if (is.null(colnames(sres))) {
    colnames(sres) <- names(coef(fit))
  }

  list(
    score_contrib = sres, # \psi_i
    bread = fit$var, # A^{-1}
    target = "trt" # betaの位置
  )
}
