#' @keywords internal
rbci_bisection <- function(x, range, conf_level, tol = 0.001) {
  alpha <- 1 - conf_level
  min_u_pval <- rbci_eval(x = x, beta0 = range[1])$u_pval
  max_l_pval <- rbci_eval(x = x, beta0 = range[2])$l_pval

  if (min_u_pval > alpha / 2 || max_l_pval > alpha / 2) {
    cli::cli_abort(c(
      "The acceptance region reaches a boundary of the search range.",
      "i" = "Specify a wider `range`."
    ))
  }

  # Upper limit
  l <- range[1]
  u <- range[2]
  count <- 0
  trace <- list()

  while (abs(u - l) >= tol) {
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

  upper <- u
  iter_upper <- count
  trace_upper <- trace

  # Lower limit of rbci
  l <- range[1]
  u <- range[2]
  count <- 0
  trace <- list()

  while (abs(u - l) >= tol) {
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

  lower <- l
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
