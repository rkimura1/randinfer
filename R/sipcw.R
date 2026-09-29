#' Internal function to perform stratified dRMST
#' @keywords internal
sipcw <- function(time, event, arm, beta0,
                  strata, ns, tau, weight,
                  handling, timefix) {
  drmst <- rep(NA_real_, ns)
  score <- rep(NA_real_, ns)
  vscore <- rep(NA_real_, ns)
  vdrmst <- rep(NA_real_, ns)
  case <- rep(NA_real_, ns)
  note <- rep(NA_character_, ns)
  nlos <- rep(0, ns)

  if (handling == "none" && max(time) < tau) {
    cli::cli_abort(
      c(
        "`tau` must be less than or equal to the maximum observed time
          ({max(time)}).",
        "x" = "`tau` is {tau}."
      )
    )
  }

  for (k in seq_len(ns)) {
    check <- check_rmst(
      time = time[strata == k], event = event[strata == k],
      arm = arm[strata == k], tau = tau, handling = handling
    )
    case[k] <- check$case
    note[k] <- check$note
    tmp_time <- check$time
    tmp_event <- check$event
    tmp_tau <- check$tau

    if (check$case == 3) {
      # at least one arm does not contain any subjects.
      drmst[k] <- NA
      vdrmst[k] <- NA
      nlos[k] <- length(time[strata == k])

    } else if (is.null(beta0)) {
      fit <- ipcw(
        time = tmp_time, event = tmp_event, arm = arm[strata == k],
        beta0 = NULL, covdf = NULL, tau = tmp_tau,
        estimand = "dRMST",
        by_arm = TRUE, cform = ~ 1, timefix = timefix
      )

      drmst[k] <- fit$est
      vdrmst[k] <- fit$se**2

    } else {
      fit_nc <- ipcw(
        time = tmp_time, event = tmp_event, arm = arm[strata == k],
        beta0 = beta0, covdf = NULL, tau = tmp_tau,
        estimand = "dRMST",
        by_arm = TRUE, cform = ~ 1, timefix = timefix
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
    se <- sqrt(var)

    out <- list(
      est = est,
      se = se,
      sub_est = drmst,
      sub_se = sqrt(vdrmst),
      ws = ws,
      nlos = nlos,
      case = case,
      note = note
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
      case = case,
      note = note
    )
  }

  out
}
