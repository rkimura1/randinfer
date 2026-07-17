ipcw <- function(time, event, arm, beta0, data,
                 formula,
                 by_arm, tau){

  y_tau <- pmin(time, tau)
  data$y_tau <- y_tau
  dtilde <- as.integer(event == 1 | time >= tau)

  if (by_arm == TRUE){
    ghat <- numeric(length(time))

    index0 <- arm == 0
    index1 <- arm == 1

    ghat[index0] <- calcghat(
      time = time[index0],
      event = event[index0],
      y_tau = y_tau[index0]
    )

    ghat[index1] <- calcghat(
      time = time[index1],
      event = event[index1],
      y_tau = y_tau[index1]
    )
  } else {
    ghat <- calcghat(time = time, event = event, y_tau = y_tau)
  }

  weight <- dtilde / ghat

  form0 <- update(formula, y_tau ~ .)

  data$weight <- weight
  fit <- lm(
    form0,
    weights = weight,
    data = data
  )
browser()
  list(
    fit = fit,
    weight = weight,
    ghat = ghat,
    y_tau = y_tau,
    dtilde = dtilde
  )
}

calcghat <- function(time, event, y_tau) {
  fit_g <- survival::survfit(
    survival::Surv(time, 1 - event) ~ 1
  )

  if (length(fit_g$time) == 0) {
    return(rep(1, length(time)))
  }

  km_index <- findInterval(
    y_tau,
    fit_g$time,
    left.open = TRUE
  )

  c(1, fit_g$surv)[km_index + 1]
}

ipcw(time = outcome, event=event, arm = trt0, data = df,
     formula = ~ offset(beta0 * trt0) + c1 + c2,
     by_arm = TRUE, tau=30)

rmst2(outcome, event, trt0, tau=30, covdf)
