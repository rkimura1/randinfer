#' Internal function to perform stratified dRMST
#' @keywords internal
rmst_str <- function(time, event, arm,
                     strata, ns, tau, weight,
                     tail, timefix, method) {
  drmst <- rep(NA_real_, ns)
  vdrmst <- rep(NA_real_, ns)
  case <- matrix(NA_integer_, nrow = ns, ncol = 2)
  nlos <- rep(0, ns)
  zerovar <- rep(FALSE, ns)

  for (k in seq_len(ns)) {
    idx <- which(strata == k)
    check <- prepare_rmst(
      time = time[idx], event = event[idx], arm = arm[idx],
      tau = tau, tail = tail, timefix = timefix
    )

    case[k, ] <- check$case
    tmp_time <- check$time
    tmp_event <- check$event
    tmp_tau <- check$tau

    if (any(check$case == 4) ||
        (tail["case2"] == "none" && any(check$case == 2)) ||
        (method == "km" && tail["case1"] == "none" && any(check$case == 1))) {
      nlos[k] <- length(idx)
      next
    }

    # zero variance
    if (weight == "invvar") {
      y_tau <- pmin(tmp_time, tmp_tau)
      dtilde <- tmp_event == 1 | tmp_time >= tmp_tau

      if (length(unique(y_tau[dtilde & arm[idx] == 0])) == 1 &&
          length(unique(y_tau[dtilde & arm[idx] == 1])) == 1) {
          zerovar[k] <- TRUE
          nlos[k] <- length(idx)
          next
      }
    }

    if (method == "km") {
      fit <- compare_rmst_km(
        time = tmp_time, event = tmp_event, arm = arm[idx],
        tau = tmp_tau
      )

      drmst[k] <- fit$est
      vdrmst[k] <- fit$var

    } else if (method == "ipcw") {
      fit <- ipcw(
        time = tmp_time, event = tmp_event, arm = arm[idx],
        beta0 = NULL, covdf = NULL, tau = tmp_tau,
        effect = "dRMST",
        by_arm = TRUE, cform = ~ 1
      )

      drmst[k] <- fit$est
      vdrmst[k] <- fit$se_robust**2
    }

    if (weight == "invvar" && isTRUE(vdrmst[k] == 0)) {
      drmst[k] <- NA_real_
      vdrmst[k] <- NA_real_
      zerovar[k] <- TRUE
      nlos[k] <- length(idx)
    }
  }

  pooled <- pool_strata(
    est = drmst, var = vdrmst, strata = strata, arm = arm,
    ns = ns, weight = weight
  )

  list(
    est = pooled$est,
    se = pooled$se,
    sub_est = drmst,
    sub_se = sqrt(vdrmst),
    ws = pooled$ws,
    nlos = nlos,
    zerovar = zerovar,
    case = case
  )
}
