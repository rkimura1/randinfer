#' @keywords internal
score <- function(x) {
  u <- colSums(x$score_contrib)
  info <- solve(x$bread)

  v_model <- x$dispersion / x$bread[1, 1]

  if (length(u) == 1) {
    v_robust <- drop(x$meat)
  } else {
    info12 <- info[1, -1, drop = FALSE]
    info22 <- info[-1, -1, drop = FALSE]

    ubread <- cbind(1, -info12 %*% solve(info22))
    v_robust <- drop(ubread %*% x$meat %*% t(ubread))
  }

  list(
    score = u[1],
    se_robust = sqrt(v_robust),
    se_model = sqrt(v_model)
  )
}
