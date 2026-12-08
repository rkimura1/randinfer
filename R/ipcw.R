#' @keywords internal
ipcw <- function(time, event, arm, beta0 = NULL, covdf = NULL,
                 cform = ~ 1, by_arm, tau, effect) {
  if (is.null(covdf)) {
    if (length(all.vars(cform)) > 0L) {
      cli::cli_abort(
        "`cform` must be `~ 1` when `covdf = NULL`."
      )
    }
    data <- data.frame(row.names = seq_along(time))
  } else {
    data <- as.data.frame(covdf)
    if (nrow(data) != length(time)) {
      cli::cli_abort(
        "`covdf` must have one row for each observation."
      )
    }
  }

  y_tau <- pmin(time, tau)
  data$.y_tau <- y_tau
  data$.arm <- arm
  dtilde <- as.integer(event == 1 | time >= tau)

  if (by_arm) {
    ghat <- numeric(length(time))

    index0 <- arm == 0
    index1 <- arm == 1

    fitg1 <- calcghat(
      time = time[index1],
      event = event[index1],
      y_tau = y_tau[index1]
    )

    fitg0 <- calcghat(
      time = time[index0],
      event = event[index0],
      y_tau = y_tau[index0]
    )

    fitg <- list(
      "0" = fitg0,
      "1" = fitg1
    )

    ghat[index1] <- fitg1$ghat
    ghat[index0] <- fitg0$ghat
  } else {
    fitg <- calcghat(
      time = time, event = event, y_tau = y_tau
    )
    ghat <- fitg$ghat
  }

  weight <- dtilde / ghat
  data$.weight <- weight

  if (is.null(beta0)) {
    form <- stats::update(
      cform,
      .y_tau ~ .arm + .
    )
  } else {
    data$.off0 <- beta0 * arm
    form <- stats::update(
      cform,
      .y_tau ~ . + offset(.off0)
    )
  }

  if (effect == "dRMST") {
    fit <- stats::lm(
      form,
      weights = .weight,
      na.action = stats::na.fail,
      data = data
    )
  } else {
    fit <- stats::glm(
      form,
      family = stats::quasipoisson(link = "log"),
      weights = .weight,
      na.action = stats::na.fail,
      data = data
    )
  }

  pred <- stats::fitted(fit)
  resid <- y_tau - pred
  xmat <- cbind(arm = arm, stats::model.matrix(cform, data))
  phimat <- weight * xmat * resid

  if (by_arm) {
    kappa1 <- ipcw_kappa(
      time = time[index1],
      dtilde = dtilde[index1],
      phimat = phimat[index1, , drop = FALSE],
      fitg = fitg1,
      tau = tau
    )

    kappa0 <- ipcw_kappa(
      time = time[index0],
      dtilde = dtilde[index0],
      phimat = phimat[index0, , drop = FALSE],
      fitg = fitg0,
      tau = tau
    )

    meat <- crossprod(kappa1) + crossprod(kappa0)

  } else {
    kappa <- ipcw_kappa(
      time = time,
      dtilde = dtilde,
      phimat = phimat,
      fitg = fitg,
      tau = tau
    )

    meat <- crossprod(kappa)
  }
  if (effect == "dRMST") {
    # I_Y type
    # bread <- solve(crossprod(xmat, weight * xmat))
    # I_g type
    bread <- solve(crossprod(xmat))
  } else {
    # I_Y type
    # bread <- solve(crossprod(xmat, weight * pred * xmat))
    # I_g type
    bread <- solve(crossprod(xmat, pred * xmat))
  }

  vcov <- bread %*% meat %*% t(bread)
  est <- unname(stats::coef(fit)[".arm"])

  if (is.na(est)) {
    se_robust <- NA_real_
  } else {
    se_robust <- sqrt(vcov[1, 1])
  }

  list(
    fit = fit,
    est = est,
    se_robust = se_robust,
    ghat = ghat,
    weight = weight,
    fitg = fitg,
    score_contrib = phimat,
    bread = bread,
    meat = meat
  )

}
