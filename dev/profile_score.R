#' Re-randomization test for log hazard ratio (log-HR)
#'
#' This function performs one-sided superiority or non-inferiority testing
#' based on re-randomization tests for survival outcomes
#' in randomized controlled trials using minimization method.
#' It supports the difference in restricted mean survival time (dRMST),
#' log-rank test, and hazard ratio.
#' @inheritParams rtrmst
#' @keywords internal
profile_score <- function(x) {
    n <- nrow(x$score_contrib)

    score <- colSums(x$score_contrib)
    meat <- x$meat
    bread <- x$bread

    direction <- bread[1, , drop = FALSE] / bread[1, 1]
    vscore <- drop(
      n * direction %*% meat %*% t(direction)
    )

    zscore <- score[1] / sqrt(vscore)

    zscore

  }
