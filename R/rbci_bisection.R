#' @keywords internal
rbci_bisection <- function(x, range, conf_level,
                           tol = 0.001, warn_only = FALSE) {
  alpha <- 1 - conf_level + .Machine$double.eps
  min_u_pval <- rbci_eval(x = x, beta0 = range[1])$u_pval
  max_l_pval <- rbci_eval(x = x, beta0 = range[2])$l_pval

  l_bound <- min_u_pval > alpha / 2
  u_bound <- max_l_pval > alpha / 2

  if (l_bound || u_bound) {
    failure <- c(
      "The acceptance region reaches a boundary of the search range.",
      "i" = "Specify a wider `range`."
    )
    if (warn_only) {
      cli::cli_warn(failure)
    } else {
      cli::cli_abort(failure)
    }
  }

  # Upper limit
  l <- range[1]
  u <- range[2]
  count <- 0
  trace <- list()

  while (!u_bound && abs(u - l) >= tol) {
    mid <- (l + u) / 2
    count <- count + 1

    tmp <- rbci_eval(
      x = x,
      beta0 = mid
    )

    mid_pval <- tmp$l_pval

    trace[[count]] <- c(
      l = l, u = u, mid = mid,
      mid_pval = mid_pval
    )

    if (mid_pval <= alpha / 2) {
      u <- mid
    } else {
      l <- mid
    }
  }

  upper <- if (u_bound) NA_real_ else u
  iter_upper <- count
  trace_upper <- trace

  # Lower limit of rbci
  l <- range[1]
  u <- range[2]
  count <- 0
  trace <- list()

  while (!l_bound && abs(u - l) >= tol) {
    mid <- (l + u) / 2
    count <- count + 1

    tmp <- rbci_eval(
      x = x,
      beta0 = mid
    )

    mid_pval <- tmp$u_pval

    trace[[count]] <- c(
      l = l, u = u, mid = mid,
      mid_pval = mid_pval
    )

    if (mid_pval <= alpha / 2) {
      l <- mid
    } else {
      u <- mid
    }
  }

  lower <- if (l_bound) NA_real_ else l
  iter_lower <- count
  trace_lower <- trace

  list(
    ci = c(lower = lower, upper = upper),
    iter_upper = iter_upper,
    iter_lower = iter_lower,
    trace_upper = trace_upper,
    trace_lower = trace_lower
  )
}
