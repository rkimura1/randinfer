#' Internal function to perform stratified dRMST
#' This function uses \link[survRM2]{rmst2} to compute dRMST.
#' @keywords internal
#' @importFrom survRM2 rmst2
sdrmst <- function(time, event, group, strata, ns, tau, weight, handling) {
  drmst <- rep(NA, ns)
  drmst_var <- rep(NA, ns)
  case <- rep(NA, ns)
  note <- rep(NA, ns)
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

  for (k in 1:ns) {
    check <- prepare_rmst(
      time = time[strata == k], event = event[strata == k],
      arm = group[strata == k], tau = tau, handling = handling
    )
    case[k] <- check$case
    note[k] <- check$note
    tmp.time <- check$time
    tmp.tau <- check$tau
    tmp.event <- check$event

    if (check$case == 3) {
      # at least one group does not contain any subjects.
      drmst[k] <- NA
      drmst_var[k] <- NA
      nlos[k] <- length(time[strata == k])
    } else {
      tmp <- rmst2(
        time = tmp.time, status = tmp.event,
        arm = group[strata == k], tau = tmp.tau, covariates = NULL
      )
      drmst[k] <- tmp$unadjusted.result["RMST (arm=1)-(arm=0)", "Est."]
      drmst_var[k] <- tmp$RMST.arm1$rmst.var + tmp$RMST.arm0$rmst.var
    }
  }

  if (weight == "n") {
    ws <- table(strata)
  }
  if (weight == "invvar") {
    ws <- drmst_var**(-1)
  }
  if (weight == "equal") {
    ws <- rep(1 / ns, ns)
  }
  if (weight == "mh") {
    tab <- table(strata, group)
    n0s <- tab[, 1]
    n1s <- tab[, 2]
    ws <- n0s * n1s / (n1s + n0s)
  }
  sumws <- sum(ws)

  se <- sqrt(sum(ws**2 * drmst_var, na.rm = TRUE) / sumws**2)
  sdrmst <- sum(ws * drmst, na.rm = TRUE) / sumws
  z <- sdrmst / se
  out <- list(
    sdrmst = sdrmst, se = se, z = z,
    sub_drmst = drmst, sub_se = sqrt(drmst_var),
    ws = ws, nlos = nlos,
    case = case, note = note
  )
  out
}
