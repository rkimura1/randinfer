# Examine the proposed null-constrained, studentized profile-score statistic
# over a grid of null values for either a Cox log-HR or an IPCW RMST difference.
#
# This is a development helper, rather than a package-level exported function.
# The re-randomized treatment assignments are generated only once. Their
# reference statistics are evaluated at the null value zero and are therefore
# common to every null value in `margins`.
checkmonos <- function(time, event, trt0, covdf,
                       rform, cform = NULL,
                       method = c("cox", "ipcw"),
                       tau = NULL,
                       margins = seq(-2, 2, by = 0.1),
                       m = 10000,
                       rand = c("simple", "strblock", "minimization"),
                       p = NULL, bsize = NULL,
                       handling_rerand = c(
                         "extend_to_tau", "switch_to_event"
                       ),
                       handling_obs = c(
                         "none", "extend_to_tau", "switch_to_event"
                       ),
                       seed = 123,
                       timefix = TRUE,
                       plot = TRUE) {
  method <- match.arg(method)
  rand <- match.arg(rand)
  handling_rerand <- match.arg(handling_rerand)
  handling_obs <- match.arg(handling_obs)

  if (!is.numeric(margins) || length(margins) == 0L ||
      anyNA(margins) || any(!is.finite(margins))) {
    stop("`margins` must be a non-empty vector of finite numeric values.")
  }
  margins <- sort(unique(margins))

  if (sum(trt0 == 1) == 0L || sum(trt0 == 0) == 0L) {
    stop("at least one group does not contain any subjects.")
  }
  if (is.null(cform)) {
    cform <- rform
  }
  if (method == "ipcw" &&
      (is.null(tau) || !is.numeric(tau) || length(tau) != 1L || is.na(tau))) {
    stop("`tau` must be a single numeric value when `method = \"ipcw\"`.")
  }
  if (!is.logical(timefix) || length(timefix) != 1L || is.na(timefix)) {
    stop("`timefix` must be a single `TRUE` or `FALSE` value.")
  }

  set.seed(seed)
  rcov <- covdf[, all.vars(rform), drop = FALSE]
  trt1 <- gentrtmat(
    rand = rand,
    trt0 = trt0,
    cov = rcov,
    rform = rform,
    bsize = bsize,
    p = p,
    n = length(time),
    m = m
  )

  if (method == "cox") {
    fit_score <- function(arm, beta0, handling = NULL) {
      cox(
        arm = arm,
        beta0 = beta0,
        time = time,
        event = event,
        covdf = covdf,
        cform = cform
      )
    }
  } else {
    fit_score <- function(arm, beta0, handling) {
      prepared <- prepare_rmst(
        time = time,
        event = event,
        arm = arm,
        tau = tau,
        handling = handling
      )
      ipcw(
        time = prepared$time,
        event = prepared$event,
        arm = arm,
        beta0 = beta0,
        covdf = covdf,
        cform = cform,
        by_arm = TRUE,
        tau = prepared$tau,
        timefix = timefix
      )
    }
  }

  null_fits <- lapply(margins, function(margin) {
    fit_score(trt0, beta0 = margin, handling = handling_obs)
  })
  observed_zscore <- vapply(null_fits, profile_score, numeric(1))

  reference_zscore <- vapply(seq_len(ncol(trt1)), function(i) {
    null_fit <- fit_score(
      trt1[, i],
      beta0 = 0,
      handling = handling_rerand
    )
    profile_score(null_fit)
  }, numeric(1))

  upper_pvalue <- vapply(observed_zscore, function(observed) {
    mean(reference_zscore >= observed, na.rm = TRUE)
  }, numeric(1))
  lower_pvalue <- vapply(observed_zscore, function(observed) {
    mean(reference_zscore <= observed, na.rm = TRUE)
  }, numeric(1))
  two_sided_pvalue <- vapply(observed_zscore, function(observed) {
    mean(reference_zscore >= abs(observed), na.rm = TRUE) +
      mean(reference_zscore <= -abs(observed), na.rm = TRUE)
  }, numeric(1))

  reference_quantiles <- quantile(
    reference_zscore,
    probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
    na.rm = TRUE,
    names = FALSE
  )
  names(reference_quantiles) <- c("q025", "q25", "median", "q75", "q975")

  summary <- data.frame(
    margin = margins,
    upper_pvalue = upper_pvalue,
    lower_pvalue = lower_pvalue,
    two_sided_pvalue = two_sided_pvalue,
    observed_zscore = observed_zscore,
    reference_q025 = unname(reference_quantiles["q025"]),
    reference_q25 = unname(reference_quantiles["q25"]),
    reference_median = unname(reference_quantiles["median"]),
    reference_q75 = unname(reference_quantiles["q75"]),
    reference_q975 = unname(reference_quantiles["q975"])
  )

  out <- list(
    summary = summary,
    reference_zscore = reference_zscore,
    null_fits = null_fits,
    method = method,
    rand = rand,
    m = m,
    seed = seed,
    tau = if (method == "ipcw") tau else NULL,
    handling_obs = if (method == "ipcw") handling_obs else NULL,
    handling_rerand = if (method == "ipcw") handling_rerand else NULL,
    timefix = if (method == "ipcw") timefix else NULL
  )
  class(out) <- "checkmonos"

  if (isTRUE(plot)) {
    plot_checkmonos(out)
  }

  out
}


# Plot method kept as an ordinary development helper to avoid changing NAMESPACE.
plot_checkmonos <- function(x, ...) {
  dat <- x$summary
  zref <- x$reference_zscore

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mar = c(4, 4, 2, 1))

  observed <- dat$observed_zscore
  critical <- quantile(zref, probs = c(0.025, 0.975), na.rm = TRUE)
  yrange <- range(observed, critical, 0, finite = TRUE)
  xlab <- if (x$method == "cox") expression(beta[0]) else expression(Delta[0])
  title <- if (x$method == "cox") {
    "Cox log-HR: null-constrained score and 95% reference boundaries"
  } else {
    "RMST difference: null-constrained score and 95% reference boundaries"
  }

  plot(
    dat$margin, observed,
    type = "l", lwd = 2, col = "firebrick3", ylim = yrange,
    xlab = xlab,
    ylab = "observed studentized profile score",
    main = title,
    ...
  )
  abline(h = critical, col = "steelblue4", lty = 2, lwd = 2)
  abline(h = 0, col = "grey50", lty = 3)
  legend(
    "topright",
    legend = c(
      "observed studentized profile score",
      "lower reference boundary (2.5%)",
      "upper reference boundary (97.5%)"
    ),
    col = c("firebrick3", "steelblue4", "steelblue4"),
    lty = c(1, 2, 2), lwd = 2, bty = "n"
  )

  invisible(x)
}
