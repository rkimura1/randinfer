#' Generate Treatment Assignment Based on Stratified Permuted Block
#' Randomization
#'
#' This function generates treatment assignments using stratified
#' permuted block randomization.
#'
#' @param formula A formula specifying the categorical variables used as
#'   randomization adjustment factors (e.g., `~ c1 + c2 + c3`).
#'   Use `~ 1` for unstratified permuted block randomization.
#'   Interaction terms are not supported.
#' @param data A data.frame containing the randomization adjustment
#'   factors. Each factor may be supplied as a factor, character, integer,
#'   or integer-valued numeric variable. Continuous numeric variables are
#'   not allowed.
#' @param bsize A positive integer or a vector of positive integers specifying
#'   the block size(s). If a vector is provided, the block size for each block
#'   is randomly chosen from the vector. The actual block size is calculated as
#'   `narm * bsize`.
#' @param narm An integer of at least 2 specifying the number of treatment
#'   arms.
#' @return A list containing the treatment assignments (`trt`), block sizes
#'   (`bsize`), stratum indicators (`stratum`), and the variables in `data`.
#' @examples
#' set.seed(123)
#' n <- 100
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
#'
#' result <- sbrand(
#'   ~ c1 + c2 + c3,
#'   data = data.frame(c1, c2, c3),
#'   bsize = c(2, 3),
#'   narm = 2
#' )
#'
#' result$trt
#' head(as.data.frame(result), 10)
#' table(result$stratum, result$trt)
#'
#' @export
sbrand <- function(formula, data, bsize, narm) {
  if (any(attr(stats::terms(formula), "order") > 1)) {
    cli::cli_abort(
      "Interaction terms are not supported in `formula`."
    )
  }

  if (!is.data.frame(data)) {
    cli::cli_abort("`data` must be a data.frame.")
  }

  if (!is.numeric(bsize) || length(bsize) == 0 || any(!is.finite(bsize)) ||
      any(bsize < 1) || any(bsize != round(bsize))) {
    cli::cli_abort("`bsize` must contain positive integers.")
  }

  if (!is.numeric(narm) || length(narm) != 1 || !is.finite(narm) ||
      narm < 2 || narm != round(narm)) {
    cli::cli_abort("`narm` must be a single integer > 1.")
  }

  covmf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)

  if (anyNA(covmf)) {
    cli::cli_abort(
      "Missing values are not allowed in randomization adjustment factors."
    )
  }

  for (i in seq_along(covmf)) {
    if (is.numeric(covmf[[i]])) {
      if (any(covmf[[i]] != round(covmf[[i]]))) {
        cli::cli_abort(
          "Continuous randomization adjustment factors are not allowed."
        )
      }
    }
  }

  if (ncol(covmf) == 0) {
    stratum <- rep(1L, nrow(data))
  } else{
    stratum <- as.integer(
      do.call(interaction, c(covmf, list(drop = TRUE)))
    )
  }

  n <- length(stratum)
  trt <- integer(n)
  out_bsize <- integer(n)

  for (k in unique(stratum)) {
    idx <- which(stratum == k)
    n_k <- length(idx)
    trt_levels <- 0:(narm - 1)
    pos <- 1

    while (pos <= n_k) {
      unit_bs <- if (length(bsize) == 1) bsize else sample(bsize, 1)

      b <- rep(trt_levels, each = unit_bs)
      btrt <- sample(b, replace = FALSE)
      bs <- unit_bs * narm
      endpos <- min(pos + bs - 1, n_k)
      fillen <- endpos - pos + 1
      trt[idx[pos:endpos]] <- btrt[1:fillen]
      out_bsize[idx[pos:endpos]] <- bs
      pos <- pos + fillen
    }
  }

  c(list(trt = trt, bsize = out_bsize, stratum = stratum), as.list(data))
}
