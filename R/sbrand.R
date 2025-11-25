#' Stratified block randomization for simulation
#'
#' This function generates treatment assignments based on stratified
#' block randomization, intended for use in simulation studies.
#'
#' @param formula A formula specifying the covariates
#'   used as randomization stratification factors (e.g., \code{~ c1 + c2 + c3}).
#' @param data A data.frame of categorical covariates,
#'   where each column represents a covariate vector.
#' @param bsize A positive integer or a vector of positive integers specifying
#'   the block size(s). If a vector is provided, the block size for each block
#'   is randomly chosen from the vector. The actual block size is calculated as
#'   `ntrt * bsize`.
#' @param ntrt An integer specifying the number of treatment assignments.
#'
#' @examples
#' set.seed(123)
#' n <- 100
#' c1 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c2 <- sample(c(1, 0), n, replace = TRUE, prob = c(2 / 3, 1 / 3))
#' c3 <- sample(c(1, 0), n, replace = TRUE, prob = c(1 / 3, 2 / 3))
#' result <- sbrand(~ c1 + c2 + c3,
#'   data = data.frame(c1, c2, c3),
#'   bsize = c(2, 3), ntrt = 2
#' )
#' result$trt
#' head(as.data.frame(result), 10)
#' table(result$stratum, result$trt)
#' @export
sbrand <- function(formula, data, bsize, ntrt) {
  if (!is.data.frame(data)) {
    stop("data must be a data.frame.")
  }

  vars <- all.vars(formula)
  cov <- data[, vars, drop = FALSE]
  strat <- as.numeric(strata(cov))
  n <- length(strat)
  trt <- integer(n)
  out.bsize <- integer(n)

  for (k in unique(strat)) {
    idx <- which(strat == k)
    n_k <- length(idx)
    trt.levels <- 0:(ntrt - 1)
    pos <- 1

    while (pos <= n_k) {
      unit.bs <- if (length(bsize) == 1) bsize else sample(bsize, 1)
      if (!(is.numeric(unit.bs) && unit.bs > 0 && unit.bs %% 1 == 0)) {
        stop("bsize must be positive integers.")
      }

      b <- rep(trt.levels, each = unit.bs)
      btrt <- sample(b, replace = FALSE)
      bs <- unit.bs * ntrt
      endpos <- min(pos + bs - 1, n_k)
      fillen <- endpos - pos + 1
      trt[idx[pos:endpos]] <- btrt[1:fillen]
      out.bsize[idx[pos:endpos]] <- bs
      pos <- pos + fillen
    }
  }

  c(list(trt = trt, bsize = out.bsize, stratum = strat), as.list(data))
}
