#' Internal function to check whether dRMST is estimable
#'
#' If not, one or both Kaplan–Meier curves are extended horizontally up to
#' \code{tau}, following the method 2 proposed by Horiguchi and Uno (2020).
#' @keywords internal
check_rmst <- function(time, event, arm, tau = NULL, handling) {
  if (sum(arm == 1) == 0 || sum(arm == 0) == 0) {
    tmp_time <- time
    tmp_event <- event
    tmp_tau <- tau
    case <- 3
    note <- "at least one group does not contain any subjects"
  } else if (handling == "none" && max(time) < tau) {
    cli::cli_abort(
      c(
        "`tau` must be less than or equal to the maximum observed time
          ({max(time)}).",
        "x" = "`tau` is {tau}."
      )
    )
  } else {
    t0max <- max(time[arm == 0])
    t1max <- max(time[arm == 1])

    event_t0max <- min(event[time == t0max & arm == 0])
    event_t1max <- min(event[time == t1max & arm == 1])

    long_tmax <- max(t0max, t1max)
    short_tmax <- min(t0max, t1max)

    tmp_time <- time
    tmp_event <- event
    tmp_tau <- tau
    note <- NULL

    if (tau <= short_tmax) {
      case <- 0
      note <- "OK"
    }

    if (short_tmax < tau && tau <= long_tmax) {
      if (t0max < t1max) {
        if (event_t0max == 1) {
          case <- 0
          note <- "OK"
        }
        if (event_t0max == 0) {
          case <- 1
          if (handling == "extend_to_tau") {
            note <- "the KM plot in arm=0 was extended to tau (Method 2)"
            i <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_time[i] <- tau
          }
          if (handling == "switch_to_event") {
            note <- paste(
              "the longest censored time in arm = 0 was switched",
              "to an event (Method 3)"
            )
            i <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_event[i] <- 1
          }
        }
      }
      if (t1max <= t0max) {
        if (event_t1max == 1) {
          case <- 0
          note <- "OK"
        }
        if (event_t1max == 0) {
          case <- 1
          if (handling == "extend_to_tau") {
            note <- "the KM plot in arm=1 was extended to tau (Method 2)"
            i <- which(time == t1max & arm == 1 & event == 0)[1]
            tmp_time[i] <- tau
          }
          if (handling == "switch_to_event") {
            note <- paste(
              "the longest censored time in arm = 1 was switched",
              "to an event (Method 3)"
            )
            i <- which(time == t1max & arm == 1 & event == 0)[1]
            tmp_event[i] <- 1
          }
        }
      }
    }

    if (long_tmax < tau) {
      if (t0max < t1max) {
        if (event_t0max == 1 && event_t1max == 1) {
          case <- 2
          note <- paste(
            "since the longest observed events were shorter than tau,",
            "tau was set to the longest observed time"
          )
          tmp_tau <- long_tmax
        }
        if (event_t0max == 1 && event_t1max == 0) {
          case <- 1
          if (handling == "extend_to_tau") {
            note <- "the KM plot in arm=1 was extended to tau (Method 2)"
            i <- which(time == t1max & arm == 1 & event == 0)[1]
            tmp_time[i] <- tau
          }
          if (handling == "switch_to_event") {
            note <- paste(
              "the longest censored time in arm = 1 was switched",
              "to an event (Method 3)"
            )
            i <- which(time == t1max & arm == 1 & event == 0)[1]
            tmp_event[i] <- 1
            tmp_tau <- long_tmax
          }
        }
        if (event_t0max == 0 && event_t1max == 1) {
          case <- 1
          if (handling == "extend_to_tau") {
            note <- "the KM plot in arm=0 was extended to tau (Method 2)"
            i <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_time[i] <- tau
          }
          if (handling == "switch_to_event") {
            note <- paste(
              "the longest censored time in arm = 0 was switched",
              "to an event (Method 3)"
            )
            i <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_event[i] <- 1
            tmp_tau <- long_tmax
          }
        }
        if (event_t0max == 0 && event_t1max == 0) {
          case <- 1
          if (handling == "extend_to_tau") {
            note <- "the KM plots were extended to tau (Method 2)"
            i1 <- which(time == t1max & arm == 1 & event == 0)[1]
            i0 <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_time[i1] <- tau
            tmp_time[i0] <- tau
          }
          if (handling == "switch_to_event") {
            note <- paste(
              "the longest censored time in both arms was switched",
              "to an event (Method 3)"
            )
            i1 <- which(time == t1max & arm == 1 & event == 0)[1]
            i0 <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_event[i1] <- 1
            tmp_event[i0] <- 1
            tmp_tau <- long_tmax
          }
        }
      }
      if (t1max <= t0max) {
        if (event_t0max == 1 && event_t1max == 1) {
          case <- 2
          note <- paste(
            "since the longest observed events were shorter than tau,",
            "tau was set to the longest observed time"
          )
          tmp_tau <- long_tmax
        }
        if (event_t1max == 1 && event_t0max == 0) {
          case <- 1
          if (handling == "extend_to_tau") {
            note <- "the KM plot in arm=0 was extended to tau (Method 2)"
            i <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_time[i] <- tau
          }
          if (handling == "switch_to_event") {
            note <- paste(
              "the longest censored time in arm = 0 was switched",
              "to an event (Method 3)"
            )
            i <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_event[i] <- 1
            tmp_tau <- long_tmax
          }
        }
        if (event_t1max == 0 && event_t0max == 1) {
          case <- 1
          if (handling == "extend_to_tau") {
            note <- "the KM plot in arm=1 was extended to tau (Method 2)"
            i <- which(time == t1max & arm == 1 & event == 0)[1]
            tmp_time[i] <- tau
          }
          if (handling == "switch_to_event") {
            note <- paste(
              "the longest censored time in arm = 1 was switched",
              "to an event (Method 3)"
            )
            i <- which(time == t1max & arm == 1 & event == 0)[1]
            tmp_event[i] <- 1
            tmp_tau <- long_tmax
          }
        }
        if (event_t0max == 0 && event_t1max == 0) {
          case <- 1
          if (handling == "extend_to_tau") {
            note <- "the KM plots were extended to tau (Method 2)"
            i1 <- which(time == t1max & arm == 1 & event == 0)[1]
            i0 <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_time[i1] <- tau
            tmp_time[i0] <- tau
          }
          if (handling == "switch_to_event") {
            note <- paste(
              "the longest censored time in both arms was switched",
              "to an event (Method 3)"
            )
            i1 <- which(time == t1max & arm == 1 & event == 0)[1]
            i0 <- which(time == t0max & arm == 0 & event == 0)[1]
            tmp_event[i1] <- 1
            tmp_event[i0] <- 1
            tmp_tau <- long_tmax
          }
        }
      }
    }
  }

  list(
    time = tmp_time,
    event = tmp_event,
    tau = tmp_tau,
    case = case,
    note = note
  )
}
