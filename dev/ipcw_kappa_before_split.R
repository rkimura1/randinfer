#' @keywords internal
ipcw <- function(time, event, arm, beta0 = NULL, covdf = NULL,
                 cform = ~ 1, by_arm, tau, timefix = TRUE){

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
  data$y_tau <- y_tau
  data$arm <- arm
  dtilde <- as.integer(event == 1 | time >= tau)

  if (by_arm){
    ghat <- numeric(length(time))

    index0 <- arm == 0
    index1 <- arm == 1

    fitg1 <- calcghat(
      time = time[index1],
      event = event[index1],
      y_tau = y_tau[index1],
      timefix = timefix
    )

    fitg0 <- calcghat(
      time = time[index0],
      event = event[index0],
      y_tau = y_tau[index0],
      timefix = timefix
    )

    fitg <- list(
      "0" = fitg0,
      "1" = fitg1
    )

    ghat[index1] <- fitg1$ghat
    ghat[index0] <- fitg0$ghat

  } else {
    fitg <- calcghat(
      time = time, event = event, y_tau = y_tau,
      timefix = timefix
    )
    ghat <- fitg$ghat
  }

  weight <- dtilde / ghat
  data$weight <- weight

  if (is.null(beta0)) {
    form <- update(
      cform,
      y_tau ~ arm + .
    )
  } else {
    data$off0 <- beta0 * arm
    form <- update(
      cform,
      y_tau ~ . + offset(off0)
    )
  }

  fit <- lm(
    form,
    weights = weight,
    data = data
  )

  resid <- fit$residuals
  xmat <- cbind(arm = arm, model.matrix(cform, data))
  phimat <- weight * xmat * resid

  #kappa_i
  if (by_arm) {
    Q1 <- matrix(
      0,
      nrow = length(fitg1$km_time),
      ncol = ncol(phimat)
    )

    for (k in seq_along(fitg1$km_time)) {
      u <- fitg1$km_time[k]

      at_risk <- index1 & time >= u

      Q1[k, ] <- colSums(
        phimat[at_risk, , drop = FALSE]
      )
    }

    Q0 <- matrix(
      0,
      nrow = length(fitg0$km_time),
      ncol = ncol(phimat)
    )

    for (k in seq_along(fitg0$km_time)) {
      u <- fitg0$km_time[k]

      at_risk <- index0 & time >= u

      Q0[k, ] <- colSums(
        phimat[at_risk, , drop = FALSE]
      )
    }

    row1 <- findInterval(time[index1], fitg1$km_time)
    row0 <- findInterval(time[index0], fitg0$km_time)

    kappa2_1 <- (1 - dtilde[index1]) * Q1[row1, , drop = FALSE] / fitg1$n_risk[row1]
    kappa2_0 <- (1 - dtilde[index0]) * Q0[row0, , drop = FALSE] / fitg0$n_risk[row0]

    increment3_1 <- Q1 * (fitg1$n_cens / fitg1$n_risk^2)

    increment3_1[fitg1$km_time >= tau, ] <- 0

    cum3_1 <- increment3_1

    for (l in seq_len(ncol(cum3_1))) {
      cum3_1[, l] <- cumsum(increment3_1[, l])
    }

    kappa3_1 <- cum3_1[row1, , drop = FALSE]


    increment3_0 <- Q0 * (fitg0$n_cens / fitg0$n_risk^2)

    increment3_0[fitg0$km_time >= tau, ] <- 0

    cum3_0 <- increment3_0

    for (l in seq_len(ncol(cum3_0))) {
      cum3_0[, l] <- cumsum(increment3_0[, l])
    }

    kappa3_0 <- cum3_0[row0, , drop = FALSE]
    kappa1 <- phimat[index1, , drop = FALSE] + kappa2_1 - kappa3_1
    kappa0 <- phimat[index0, , drop = FALSE] + kappa2_0 - kappa3_0

    meat <- crossprod(kappa1) + crossprod(kappa0)
  }  else {
    Q <- matrix(
      0,
      nrow = length(fitg$km_time),
      ncol = ncol(phimat)
    )

    for (k in seq_along(fitg$km_time)) {
      u <- fitg$km_time[k]

      at_risk <- time >= u

      Q[k, ] <- colSums(
        phimat[at_risk, , drop = FALSE]
      )
    }

    row <- findInterval(time, fitg$km_time)

    kappa2 <- (1 - dtilde) *
      Q[row, , drop = FALSE] /
      fitg$n_risk[row]

    increment3 <- Q * (
      fitg$n_cens / fitg$n_risk^2
    )

    increment3[fitg$km_time >= tau, ] <- 0

    cum3 <- increment3

    for (l in seq_len(ncol(cum3))) {
      cum3[, l] <- cumsum(increment3[, l])
    }

    kappa3 <- cum3[row, , drop = FALSE]

    kappa <- phimat + kappa2 - kappa3

    meat <- crossprod(kappa)
  }

  # I_Y type
  # bread <- solve(crossprod(xmat, weight * xmat))
  # I_g type
  bread <- solve(crossprod(xmat))

  vcov <- bread %*% meat %*% t(bread)
  se <- sqrt(vcov[1, 1])
  est <- unname(coef(fit)["arm"])

  list(
    fit = fit,
    est = est,
    se = se,
    score_contrib = phimat,
    bread = bread,
    meat = meat
  )

}
