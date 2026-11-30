#' Internal function to perform stratified dRMST
#' @keywords internal
rmst_str <- function(time, event, arm, beta0,
                     strata, ns, tau, weight,
                     tail, timefix, method) {
  drmst <- rep(NA_real_, ns)
  score <- rep(NA_real_, ns)
  vscore <- rep(NA_real_, ns)
  vdrmst <- rep(NA_real_, ns)
  case <- matrix(NA_integer_, nrow = ns, ncol = 2)
  nlos <- rep(0, ns)

  for (k in seq_len(ns)) {
    check <- prepare_rmst(
      time = time[strata == k], event = event[strata == k],
      arm = arm[strata == k], tau = tau, tail = tail, timefix = timefix
    )

    case[k, ] <- check$case
    tmp_time <- check$time
    tmp_event <- check$event
    tmp_tau <- check$tau

    if (any(check$case == 4) ||
        (tail["case2"] == "none" && any(check$case == 2)) ||
        (method == "km" && tail["case1"] == "none" && any(check$case == 1))) {
      nlos[k] <- sum(strata == k)
      next
    }

    if (method == "km") {
      fit <- compare_rmst_km(
        time = tmp_time, event = tmp_event, arm = arm[strata == k],
        tau = tmp_tau
      )

      drmst[k] <- fit$est
      vdrmst[k] <- fit$var

    } else if (method == "ipcw") {
      if (is.null(beta0)) {
        fit <- ipcw(
          time = tmp_time, event = tmp_event, arm = arm[strata == k],
          beta0 = NULL, covdf = NULL, tau = tmp_tau,
          effect = "dRMST",
          by_arm = TRUE, cform = ~ 1
        )

        drmst[k] <- fit$est
        vdrmst[k] <- fit$se_robust**2

      } else {
        fit_nc <- ipcw(
          time = tmp_time, event = tmp_event, arm = arm[strata == k],
          beta0 = beta0, covdf = NULL, tau = tmp_tau,
          effect = "dRMST",
          by_arm = TRUE, cform = ~ 1
        )

        tmp <- robust_score(fit_nc)
        score[k] <- tmp$score
        vscore[k] <- tmp$vscore
      }
    }
  }

  if (is.null(beta0)) {
    pooled <- pool_strata(
      est = drmst, var = vdrmst, strata = strata, arm = arm,
      ns = ns, weight = weight
    )

    out <- list(
      est = pooled$est,
      se = pooled$se,
      sub_est = drmst,
      sub_se = sqrt(vdrmst),
      ws = pooled$ws,
      nlos = nlos,
      case = case
    )

  } else {
    # pooled score (under common-effect)
    sscore <- sum(score, na.rm = TRUE)
    v_sscore <- sum(vscore, na.rm = TRUE)
    zscore <- sscore / sqrt(v_sscore)

    out <- list(
      score = sscore,
      vscore = v_sscore,
      zscore = zscore,
      sub_score = score,
      sub_vscore = vscore,
      nlos = nlos,
      case = case
    )
  }

  out
}
