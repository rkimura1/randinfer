#' Stratified block randomization for simulation
#'
#' This function generates treatment assignments based on stratified
#' block randomization, intended for use in simulation studies.
#'
#' @param formula A formula specifying the categorical variables used as
#'   randomization stratification factors (e.g., \code{~ c1 + c2 + c3}).
#'   Use `~ 1` for unstratified permuted block randomization.
#'   Interaction terms are not supported.
#' @param data A data.frame containing the randomization stratification
#'   factors. Each factor may be supplied as a factor, character, integer,
#'   or integer-valued numeric variable. Continuous numeric variables are
#'   not allowed.
#' @param bsize A positive integer or a vector of positive integers specifying
#'   the block size(s). If a vector is provided, the block size for each block
#'   is randomly chosen from the vector. The actual block size is calculated as
#'   `narm * bsize`.
#' @param narm An integer specifying the number of treatment arms.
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
  if (!is.data.frame(data)) {
    cli::cli_abort("`data` must be a data.frame.")
  }
  if (any(attr(stats::terms(formula), "order") > 1)) {
    cli::cli_abort(
      "Interaction terms are not supported in `formula`."
    )
  }

  covmf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)

  if (anyNA(covmf)) {
    cli::cli_abort("Missing values are not allowed in randomization factors.")
  }

  for (i in seq_along(covmf)) {
    if (is.numeric(covmf[[i]])) {
      if (any(covmf[[i]] != as.integer(covmf[[i]]))) {
        cli::cli_abort(
          "Continuous randomization factors are not allowed."
        )
      }
    }
  }

  if (!is.numeric(bsize) ||
      any(bsize <= 0) ||
      any(bsize %% 1 != 0)) {
    cli::cli_abort("`bsize` must contain positive integers.")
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
