#' @keywords internal
rbci_grid <- function(x, range, ngrid, conf_level, warn_only = FALSE) {
  grid <- seq(range[1], range[2], length.out = ngrid)
  stat <- rep(NA_real_, length(grid))
  pval <- rep(NA_real_, length(grid))

  for (i in seq_along(grid)) {
    beta0 <- grid[i]
    tmp <- tryCatch(
      rbci_eval(x = x, beta0 = beta0),
      error = function(e) {
        if (!warn_only) stop(e)
        cli::cli_warn(
          "CI search failed at beta0 = {beta0}: {conditionMessage(e)}"
        )
        list(stat = NA_real_, two_pval = NA_real_)
      }
    )

    stat[i] <- tmp$stat
    pval[i] <- tmp$two_pval
  }

  alpha <- 1 - conf_level + .Machine$double.eps
  accept <- pval > alpha
  ci <- c(lower = NA_real_, upper = NA_real_)

  if (warn_only && anyNA(pval)) {
    return(
      list(ci = ci, conf_set = list(ci), grid = grid, stat = stat, pval = pval)
    )
  }

  failure <- NULL

  if (!any(accept)) {
    failure <- c(
      "No grid points are in the acceptance region.",
      "i" = "Increase `ngrid` or change `range`."
    )
  } else if (any(accept[c(1, length(accept))])) {
    failure <- c(
      "The acceptance region reaches a boundary of the search range.",
      "i" = "Specify a wider `range`."
    )
  }

  if (!is.null(failure)) {
    if (warn_only) {
      cli::cli_warn(failure)
    } else {
      cli::cli_abort(failure)
    }
  }

  if (any(accept)) {
    if (!accept[1]) {
      ci["lower"] <- min(grid[accept])
    }
    if (!accept[length(accept)]) {
      ci["upper"] <- max(grid[accept])
    }
  }

  conf_set <- list()
  runs <- rle(accept)
  run_start <- 1
  for (i in seq_along(runs$lengths)) {
    run_end <- run_start + runs$lengths[i] - 1
    if (isTRUE(runs$values[i])) {
      conf_set[[length(conf_set) + 1]] <- c(
        lower = grid[run_start], upper = grid[run_end]
      )
    }
    run_start <- run_end + 1
  }

  list(
    ci = ci,
    conf_set = if (anyNA(pval)) list(ci) else conf_set,
    grid = grid,
    stat = stat,
    pval = pval
  )
}
