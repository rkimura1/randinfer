#' Internal function to perform stratified dRMST
#' @keywords internal
sipcw <- function(time, event, arm, beta0,
                  strata, ns, tau, weight,
                  tail, timefix) {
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
      (tail["case2"] == "none" && any(check$case == 2))) {
      nlos[k] <- sum(strata == k)
      next
    }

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

  if (is.null(beta0)) {
    # pooled dRMST
    if (weight == "n") {
      ws <- table(strata)
    }
    if (weight == "invvar") {
      ws <- vdrmst**(-1)
    }
    if (weight == "equal") {
      ws <- rep(1 / ns, ns)
    }
    if (weight == "mh") {
      tab <- table(strata, arm)
      n0s <- tab[, 1]
      n1s <- tab[, 2]
      ws <- n0s * n1s / (n1s + n0s)
    }
    valid <- !is.na(drmst)
    ws[!valid] <- 0
    sumws <- sum(ws)

    est <- sum(ws * drmst, na.rm = TRUE) / sumws
    var <- sum(ws^2 * vdrmst, na.rm = TRUE) / sumws^2
    se_robust <- sqrt(var)

    out <- list(
      est = est,
      se_robust = se_robust,
      sub_est = drmst,
      sub_se = sqrt(vdrmst),
      ws = ws,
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
