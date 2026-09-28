# Examine the margin dependence of the p-value and null-constrained
# Wald statistic.
#
# This is a development helper, rather than a package-level exported function.
# The re-randomized treatment assignments are generated only once and are used
# for every margin.
checkmonow <- function(time, event, trt0, covdf,
                       rform, cform = NULL,
                       margins = seq(-2, 2, by = 0.1),
                       m = 10000,
                       rand = c("simple", "strblock", "minimization"),
                       p = NULL, bsize = NULL,
                       seed = 123,
                       plot = TRUE) {
  rand <- match.arg(rand)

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

  unrestricted_estimate <- function(arm) {
    ccov <- covdf[, all.vars(cform), drop = FALSE]
    data <- data.frame(time = time, event = event, arm = arm, ccov)
    form <- update(cform, survival::Surv(time, event) ~ arm + .)
    fit <- survival::coxph(form, data = data)

    unname(stats::coef(fit)["arm"])
  }

  model_based_se <- function(x) {
    fit <- x$fit
    variance <- if (is.null(fit$naive.var)) fit$var else fit$naive.var

    sqrt(variance[1, 1])
  }

  observed_estimate <- unrestricted_estimate(trt0)
  null_fits <- lapply(margins, function(margin) {
    cox(
      arm = trt0,
      beta0 = margin,
      time = time,
      event = event,
      covdf = covdf,
      cform = cform
    )
  })
  observed_se <- vapply(null_fits, model_based_se, numeric(1))
  observed_zscore <- (observed_estimate - margins) / observed_se

  reference <- vapply(seq_len(ncol(trt1)), function(i) {
    arm <- trt1[, i]
    estimate <- unrestricted_estimate(arm)
    null_fit <- cox(
      arm = arm,
      beta0 = 0,
      time = time,
      event = event,
      covdf = covdf,
      cform = cform
    )
    se <- model_based_se(null_fit)

    c(estimate = estimate, se = se, zscore = estimate / se)
  }, numeric(3))
  reference_estimate <- reference["estimate", ]
  reference_se <- reference["se", ]
  reference_zscore <- reference["zscore", ]

  upper_pvalue <- vapply(seq_along(margins), function(i) {
    mean(reference_zscore >= observed_zscore[i], na.rm = TRUE)
  }, numeric(1))
  lower_pvalue <- vapply(seq_along(margins), function(i) {
    mean(reference_zscore <= observed_zscore[i], na.rm = TRUE)
  }, numeric(1))
  two_sided_pvalue <- vapply(seq_along(margins), function(i) {
    mean(
      reference_zscore >= abs(observed_zscore[i]),
      na.rm = TRUE
    ) + mean(
      reference_zscore <= -abs(observed_zscore[i]),
      na.rm = TRUE
    )
  }, numeric(1))
  reference_quantiles <- quantile(
    reference_zscore,
    probs = c(0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975),
    na.rm = TRUE,
    names = FALSE
  )
  names(reference_quantiles) <- c(
    "q025", "q05", "q25", "median", "q75", "q95", "q975"
  )

  summary <- data.frame(
    margin = margins,
    upper_pvalue = upper_pvalue,
    lower_pvalue = lower_pvalue,
    two_sided_pvalue = two_sided_pvalue,
    observed_estimate = observed_estimate,
    observed_se = observed_se,
    observed_zscore = observed_zscore,
    reference_q025 = unname(reference_quantiles["q025"]),
    reference_q05 = unname(reference_quantiles["q05"]),
    reference_q25 = unname(reference_quantiles["q25"]),
    reference_median = unname(reference_quantiles["median"]),
    reference_q75 = unname(reference_quantiles["q75"]),
    reference_q95 = unname(reference_quantiles["q95"]),
    reference_q975 = unname(reference_quantiles["q975"])
  )

  out <- list(
    summary = summary,
    reference_zscore = reference_zscore,
    reference_estimate = reference_estimate,
    reference_se = reference_se,
    null_fits = null_fits,
    rand = rand,
    m = m,
    seed = seed
  )
  class(out) <- "checkmonow"

  if (isTRUE(plot)) {
    plot_checkmonow(out)
  }

  out
}


# Plot method kept as an ordinary development helper to avoid changing NAMESPACE.
plot_checkmonow <- function(x, ...) {
  dat <- x$summary
  zref <- x$reference_zscore

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mar = c(4, 4, 2, 1))

  observed <- dat$observed_zscore
  critical <- quantile(zref, probs = c(0.025, 0.975), na.rm = TRUE)
  yrange <- range(observed, critical, 0, finite = TRUE)
  plot(
    dat$margin, observed,
    type = "l", lwd = 2, col = "firebrick3", ylim = yrange,
    xlab = expression(beta[0]),
    ylab = "observed null-constrained Wald statistic",
    main = "Observed Wald statistic and 95% reference boundaries",
    ...
  )
  abline(h = critical, col = "steelblue4", lty = 2, lwd = 2)
  abline(h = 0, col = "grey50", lty = 3)
  legend(
    "topright",
    legend = c(
      "observed Wald statistic",
      "lower reference boundary (2.5%)",
      "upper reference boundary (97.5%)"
    ),
    col = c("firebrick3", "steelblue4", "steelblue4"),
    lty = c(1, 2, 2), lwd = 2, bty = "n"
  )

  invisible(x)
}
