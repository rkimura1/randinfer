#' @keywords internal
risk <- function(arm, beta0, effect, response, covdf, cform, pred_nc = NULL) {
  if (effect == "RD") {
    family <- "gaussian"
  } else if (effect == "log-RR") {
    family <- "poisson"
  } else if (effect == "log-OR") {
    family <- "binomial"
  }

  ccov <- covdf[, all.vars(cform), drop = FALSE]

  data <- data.frame(
    .response = response,
    .arm = arm,
    ccov
  )

  if (is.null(beta0)){
    form <- stats::update(cform, .response ~ .arm + .)
  } else {
    data$.off <- beta0 * data$.arm
    form <- stats::update(cform, .response ~ . + offset(.off))
  }

  if (is.null(pred_nc)) {
    fit <- stats::glm(formula = form,
                      family = family, data = data,
                      na.action = stats::na.fail,
                      x = TRUE, y = TRUE)

    pred <- stats::fitted(fit)
  } else {
    fit <- NULL
    pred <- pred_nc
  }

  xmat <- cbind(
    arm = arm,
    stats::model.matrix(cform, data)
  )

  sres <- xmat * (response - pred)
  sres <- as.matrix(sres)

  if (family == "poisson") {
    info <- crossprod(xmat, pred * xmat)
    dispersion <- 1
  } else if (family == "gaussian") {
    info <- crossprod(xmat)
    npar <- if (is.null(beta0)) ncol(xmat) else ncol(xmat) - 1
    dispersion <- sum((response - pred)**2) / (length(response) - npar)
  } else if (family == "binomial") {
    info <- crossprod(xmat, pred * (1 - pred) * xmat)
    dispersion <- 1
  }

  bread <- solve(info)
  meat <- crossprod(sres)

  vcov <- bread %*% meat %*% t(bread)
  se_robust <- sqrt(vcov[1, 1])

  if (is.null(fit)) {
    est <- NA_real_
    se_model <- NA_real_
  } else {
    se_model <- sqrt(bread[1, 1] * dispersion)
    est <- unname(stats::coef(fit)[".arm"])
  }

  # sample scale
  list(
    fit = fit,
    est = est,
    se_robust = se_robust,
    se_model = se_model,
    score_contrib = sres,
    bread = bread,
    meat = meat,
    dispersion = dispersion,
    pred = pred
  )
}
