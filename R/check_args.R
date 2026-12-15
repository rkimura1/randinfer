#' @keywords internal
check_args <- function(trt, covdf, time = NULL, event = NULL,
                       response = NULL, trtmat = NULL, rand = NULL,
                       p = NULL, bsize = NULL, tau = NULL,
                       m = NULL, beta0 = NULL, cores) {
  if (!is.data.frame(covdf)) {
    cli::cli_abort("`covdf` must be a data.frame.")
  }

  if (!is.null(trtmat)) {
    if (!is.matrix(trtmat)) {
      cli::cli_abort("`trtmat` must be a matrix.")
    }
    if (nrow(trtmat) != length(trt)) {
      cli::cli_abort("`nrow(trtmat)` must equal `length(trt)`.")
    }
    if (ncol(trtmat) < 1) {
      cli::cli_abort("`trtmat` must have at least one column.")
    }
  } else {
    if (identical(rand, "minimization") && is.null(p)) {
      cli::cli_abort('`p` must be specified for `rand = "minimization"`.')
    }

    if (identical(rand, "strblock") && is.null(bsize)) {
      cli::cli_abort('`bsize` must be specified for `rand = "strblock"`.')
    }
  }

  binary <- list(
    trt = trt, trtmat = trtmat, event = event, response = response
  )

  for (arg in names(binary)) {
    x <- binary[[arg]]
    if (!is.null(x) && (!is.numeric(x) || !all(x[!is.na(x)] %in% c(0, 1)))) {
      cli::cli_abort("`{arg}` must be numeric and contain only 0 and 1.")
    }
  }

  if (!all(c(0, 1) %in% trt)) {
    cli::cli_abort("Both arms must contain at least one participant.")
  }

  if (nrow(covdf) != length(trt)) {
    cli::cli_abort("`nrow(covdf)` must equal `length(trt)`.")
  }

  vecs <- list(time = time, event = event, response = response)

  for (arg in names(vecs)) {
    x <- vecs[[arg]]
    if (!is.null(x) && length(x) != length(trt)) {
      cli::cli_abort("`length({arg})` must equal `length(trt)`.")
    }
  }

  if (!is.null(time) &&
      (!is.numeric(time) ||
       any(!is.finite(time[!is.na(time)]) | time[!is.na(time)] < 0))) {
    cli::cli_abort(
      "`time` must be a numeric vector of non-negative finite values."
    )
  }

  if (!is.null(tau) &&
      (!is.numeric(tau) || length(tau) != 1 || !is.finite(tau) || tau <= 0)) {
    cli::cli_abort("`tau` must be a single positive finite number.")
  }

  if (!is.null(m) && is.null(trtmat) &&
      (!is.numeric(m) || length(m) != 1 || !is.finite(m) || m < 1 ||
       m != round(m))) {
    cli::cli_abort("`m` must be a single positive integer.")
  }

  if (!is.null(beta0) &&
      (!is.numeric(beta0) || length(beta0) != 1 || !is.finite(beta0))) {
    cli::cli_abort("`beta0` must be a single finite number.")
  }

  if (!is.numeric(cores) || length(cores) != 1 || !is.finite(cores) ||
      cores < 1 || cores != round(cores)) {
    cli::cli_abort("`cores` must be a single positive integer.")
  }

  invisible(NULL)
}
