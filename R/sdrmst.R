#' Internal function to perform stratified dRMST.
#' This function uses \link[survRM2]{rmst2} to compute dRMST.
#' @keywords internal
#' @importFrom survRM2 rmst2
sdrmst <- function (time, event, group, strata, ns, tau, w){
  drmst <- rep(NA, ns)
  drmst_var <- rep(NA, ns)
  case <- rep(NA, ns)
  note <- rep(NA, ns)
  nlos <- rep(0, ns)

  for (k in 1:ns) {
    check <- check_rmst(time=time[strata==k], event=event[strata==k], arm=group[strata==k], tau=tau)
    case[k] <- check$case
    note[k] <- check$note
    tmp.time <- check$time
    tmp.tau <- check$tau

    if (check$case==3){
      # at least one group does not contain any subjects.
      drmst[k] <- NA
      drmst_var[k] <- NA
      nlos[k] <- length(time[strata==k])
    }else{
      tmp <- rmst2(time=tmp.time, status=event[strata==k],
                   arm=group[strata==k], tau=tmp.tau, covariates=NULL)
      drmst[k] <- tmp$unadjusted.result["RMST (arm=1)-(arm=0)", "Est."]
      drmst_var[k] <- tmp$RMST.arm1$rmst.var + tmp$RMST.arm0$rmst.var
    }
  }

  if (w == "n"){
    ws <- table(strata)/length(group)
  }
  if (w == "invvar"){
    ws <- drmst_var**(-1)/sum(drmst_var**(-1), na.rm=TRUE)
  }
  if (w == "equal"){
    ws <- 1/ns
  }

  se <- sqrt(sum(ws**2*drmst_var, na.rm=TRUE))
  sdrmst <- sum(ws*drmst, na.rm=TRUE)
  z <- sdrmst/se
  out <- list(sdrmst = sdrmst, se=se, z=z, nlos=nlos, case=case, note=note)
  out
}
