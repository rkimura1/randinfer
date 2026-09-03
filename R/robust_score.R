#' @keywords internal
robust_score <- function(x) {
  score <- colSums(x$score_contrib)
  meat <- x$meat
  info <- solve(x$bread)

  if (length(score) == 1L) {
    vscore <- drop(meat)
  } else {
    info12 <- info[1, -1, drop = FALSE]
    info22 <- info[-1, -1, drop = FALSE]

    sbread <- cbind(1, -info12 %*% solve(info22))
    vscore <- drop(sbread %*% meat %*% t(sbread))
  }

  zscore <- score[1] / sqrt(vscore)

  list(
    score = score[1],
    vscore = vscore,
    zscore = zscore
  )
}
