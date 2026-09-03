#' @keywords internal
ipcw_kappa <- function(time, dtilde, phimat, fitg, tau) {
  Q <- matrix(
    0,
    nrow = length(fitg$km_time),
    ncol = ncol(phimat)
  )

  for (k in seq_along(fitg$km_time)) {
    u <- fitg$km_time[k]

    at_risk <- time >= u

    Q[k, ] <- colSums(
      phimat[at_risk, , drop = FALSE]
    )
  }

  # TODO: When `timefix = TRUE`, have `calcghat()` return the observation-level
  # times produced by `survival::aeqSurv()` and match those times explicitly to
  # `km_time`.

  row <- findInterval(time, fitg$km_time)

  kappa2 <- (1 - dtilde) *
    Q[row, , drop = FALSE] /
    fitg$n_risk[row]

  increment3 <- Q * (
    fitg$n_cens / fitg$n_risk^2
  )

  increment3[fitg$km_time >= tau, ] <- 0

  cum3 <- increment3

  for (l in seq_len(ncol(cum3))) {
    cum3[, l] <- cumsum(increment3[, l])
  }

  kappa3 <- cum3[row, , drop = FALSE]

  phimat + kappa2 - kappa3
}
