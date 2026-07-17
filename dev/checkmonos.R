# Examine the margin dependence of the p-value and score statistic from sfun().
#
# This is a development helper, rather than a package-level exported function.
# The same seed is passed to every call to sfun(), so every margin is evaluated
# using the same set of re-randomized treatment assignments.
checkmonos <- function(time, event, trt0, covdf,
                       rform, cform = NULL,
                       margins = seq(-2, 2, by = 0.1),
                       m = 10000,
                       rand = c("simple", "strblock", "minimization"),
                       p = NULL, bsize = NULL,
                       alternative = c("greater", "less", "two_sided"),
                       seed = 123,
                       plot = TRUE) {
  rand <- match.arg(rand)
  alternative <- match.arg(alternative)

  if (!is.numeric(margins) || length(margins) == 0L ||
      anyNA(margins) || any(!is.finite(margins))) {
    stop("`margins` must be a non-empty vector of finite numeric values.")
  }
  margins <- sort(unique(margins))

  fits <- lapply(margins, function(margin) {
    sfun(
      time = time,
      event = event,
      trt0 = trt0,
      covdf = covdf,
      rform = rform,
      cform = cform,
      m = m,
      rand = rand,
      p = p,
      bsize = bsize,
      alternative = alternative,
      margin = margin,
      seed = seed
    )
  })

  pvalue <- vapply(fits, function(x) x$rt$pval, numeric(1))
  observed_zscore <- vapply(fits, function(x) x$res0$zscore, numeric(1))
  reference_zscore <- vapply(
    fits,
    function(x) x$rt$z_trt1,
    numeric(m)
  )

  reference_quantiles <- apply(
    reference_zscore,
    2,
    quantile,
    probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
    na.rm = TRUE,
    names = FALSE
  )
  rownames(reference_quantiles) <- c("q025", "q25", "median", "q75", "q975")

  summary <- data.frame(
    margin = margins,
    pvalue = pvalue,
    observed_zscore = observed_zscore,
    reference_q025 = reference_quantiles["q025", ],
    reference_q25 = reference_quantiles["q25", ],
    reference_median = reference_quantiles["median", ],
    reference_q75 = reference_quantiles["q75", ],
    reference_q975 = reference_quantiles["q975", ]
  )

  out <- list(
    summary = summary,
    reference_zscore = reference_zscore,
    fits = fits,
    alternative = alternative,
    rand = rand,
    m = m,
    seed = seed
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
  par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))

  plot(
    dat$margin, dat$pvalue,
    type = "b", pch = 16,
    ylim = c(0, 1),
    xlab = "margin", ylab = "randomization p-value",
    main = paste0("Alternative: ", x$alternative),
    ...
  )
  abline(h = c(0.025, 0.05), lty = c(3, 2), col = c("grey50", "red3"))

  reference <- zref[, 1]
  critical <- switch(
    x$alternative,
    greater = quantile(reference, 0.95, na.rm = TRUE),
    less = quantile(reference, 0.05, na.rm = TRUE),
    two_sided = quantile(reference, c(0.025, 0.975), na.rm = TRUE)
  )
  yrange <- range(dat$observed_zscore, critical, 0, finite = TRUE)
  plot(
    dat$margin, dat$observed_zscore,
    type = "l", lwd = 2, col = "firebrick3", ylim = yrange,
    xlab = "margin", ylab = "observed z-score",
    main = "Observed z-score and 5% rejection boundary"
  )
  abline(h = critical, col = "steelblue4", lty = 2, lwd = 2)
  abline(h = 0, col = "grey50", lty = 3)
  legend(
    "topright",
    legend = c("observed z-score", "reference critical value"),
    col = c("firebrick3", "steelblue4"),
    lty = c(1, 2), lwd = 2, bty = "n"
  )

  invisible(x)
}
