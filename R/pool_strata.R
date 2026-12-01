#' @keywords internal
pool_strata <- function(est, var, strata, arm, ns, weight) {
  if (weight == "n") {
    ws <- table(strata)
  }
  if (weight == "invvar") {
    ws <- var**(-1)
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
  valid <- !is.na(est)
  ws[!valid] <- 0
  sumws <- sum(ws)

  list(
    est = sum(ws * est, na.rm = TRUE) / sumws,
    se = sqrt(sum(ws^2 * var, na.rm = TRUE) / sumws^2),
    ws = ws
  )
}
