#' @keywords internal
rbci_grid <- function(x, range, ngrid, conf_level) {
  grid <- seq(range[1], range[2], length.out = ngrid)
  stat <- rep(NA_real_, length(grid))
  pval <- rep(NA_real_, length(grid))

  for (i in seq_along(grid)) {
    beta0 <- grid[i]
    tmp <- rbci_eval(
      x = x,
      beta0 = beta0
    )

    stat[i] <- tmp$stat
    pval[i] <- tmp$two_pval
  }

  alpha <- 1 - conf_level
  accept <- pval > alpha

  if (!any(accept)) {
    cli::cli_abort(c(
      "No grid points are in the acceptance region.",
      "i" = "Increase `ngrid` or change `range`."
    ))
  }

  if (any(accept[c(1, length(accept))])) {
    cli::cli_abort(c(
      "The acceptance region reaches a boundary of the search range.",
      "i" = "Specify a wider `range`."
    ))
  }

  ci <- c(
    lower = min(grid[accept]),
    upper = max(grid[accept])
  )

  list(
    ci = ci,
    grid = grid,
    stat = stat,
    pval = pval
  )
}
