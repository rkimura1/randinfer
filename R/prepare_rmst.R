#' @keywords internal
prepare_rmst <- function(time, event, arm, tau, tail, timefix) {
  if (timefix) {
    time <- survival::aeqSurv(Surv(time, event))[, 1]
  }

  tmp_time <- time
  tmp_event <- event
  case <- c(NA_integer_, NA_integer_)
  # case for each arm:
  # 0 = observed follow-up reaches tau
  # 1 = largest observed time is censored before tau with at least one event
  # 2 = all observations are censored before tau
  # 3 = largest observed time is an event before tau
  # 4 = no subjects in the arm

  if (sum(arm == 0) == 0) {
    case[1] <- 4
  } else {
    t0max <- max(time[arm == 0])
    event_t0max <- min(event[time == t0max & arm == 0])

    if (tau <= t0max) {
      case[1] <- 0
    } else if (all(event[arm == 0] == 0)) {
      case[1] <- 2
    } else if (event_t0max == 0) {
      case[1] <- 1
    } else {
      case[1] <- 3
    }
  }

  if (sum(arm == 1) == 0) {
    case[2] <- 4
  } else {
    t1max <- max(time[arm == 1])
    event_t1max <- min(event[time == t1max & arm == 1])

    if (tau <= t1max) {
      case[2] <- 0
    } else if (all(event[arm == 1] == 0)) {
      case[2] <- 2
    } else if (event_t1max == 0) {
      case[2] <- 1
    } else {
      case[2] <- 3
    }
  }

  if (case[1] == 1) {
    tail0 <- tail["case1"]
  } else if (case[1] == 2) {
    tail0 <- tail["case2"]
  } else {
    tail0 <- "none"
  }

  if (case[2] == 1) {
    tail1 <- tail["case1"]
  } else if (case[2] == 2) {
    tail1 <- tail["case2"]
  } else {
    tail1 <- "none"
  }

  if (tail0 == "extend_to_tau") {
    i <- which(time == t0max & arm == 0 & event == 0)[1]
    tmp_time[i] <- tau
  }
  if (tail0 == "switch_to_event") {
    i <- which(time == t0max & arm == 0 & event == 0)[1]
    tmp_event[i] <- 1
  }
  if (tail1 == "extend_to_tau") {
    i <- which(time == t1max & arm == 1 & event == 0)[1]
    tmp_time[i] <- tau
  }
  if (tail1 == "switch_to_event") {
    i <- which(time == t1max & arm == 1 & event == 0)[1]
    tmp_event[i] <- 1
  }

  list(
    time = tmp_time,
    event = tmp_event,
    tau = tau,
    case = case
  )
}
