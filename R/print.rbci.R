#' @rdname print_methods
#' @exportS3Method
print.rbci <- function(x, digits = 3, ...) {
  est_width <- max(
    nchar("effect"),
    nchar(x$effect)
  ) + 2
  cat(sprintf(
    " %-*s %10s %10s %10s\n",
    est_width,
    "effect",
    "estimate",
    "lower.CL",
    "upper.CL"
  ))

  cat(sprintf(
    " %-*s %10.*f %10.*f %10.*f\n",
    est_width,
    x$effect,
    digits, x$estimate,
    digits, x$ci["lower"],
    digits, x$ci["upper"]
  ))

  # test method
  if (x$test == "score") {
    method_txt <- "Score-based RBCI"
  } else if (x$test == "wald") {
    method_txt <- "Wald-based RBCI"
  } else if (x$test == "naive") {
    method_txt <- "Naive RBCI"
  }

  if (x$test != "naive") {
    if (x$se_type == "robust") {
      se_txt <- "robust SE"
    } else if (x$se_type == "model") {
      se_txt <- "model-based SE"
    } else if (x$se_type == "greenwood") {
      se_txt <- "Greenwood SE"
    }
    method_txt <- sprintf("%s (%s)", method_txt, se_txt)
  }

  # technique
  if (x$tech == "grid") {
    tech_txt <- "Grid search"
    tech_info <- sprintf(
      " Grid points: %d\n Search range: [%g, %g]\n",
      length(x$search$grid),
      x$range[1],
      x$range[2]
    )

  } else if (x$tech == "bisection") {
    tech_txt <- "Bisection"
    tech_info <- sprintf(
      paste0(
        " Tolerance: %g\n",
        " Initial range: [%g, %g]\n",
        " Iterations: lower = %d, upper = %d\n"
      ),
      x$tol,
      x$range[1],
      x$range[2],
      x$search$iter_lower,
      x$search$iter_upper
    )

  } else if (x$tech == "quantile") {
    tech_txt <- "Randomization quantile"
    tech_info <- sprintf(
      " Randomization quantile: %.*f\n",
      digits, x$search$quantile
    )
  }

  cat("\nMethod:", method_txt, "\n")
  cat(" Technique:", tech_txt, "\n")
  cat(sprintf(" Confidence level: %g\n", x$conf_level))
  cat(tech_info)

  if (x$tech == "grid" && length(x$conf_set) > 1) {
    components <- x$conf_set
    if (is.list(components)) {
      components <- do.call(rbind, components)
    }
    intervals <- sprintf(
      "[%.*f, %.*f]",
      digits, components[, "lower"],
      digits, components[, "upper"]
    )
    cat(" Confidence set (disconnected): ",
        paste(intervals, collapse = " U "), "\n", sep = "")
  }

  invisible(x)
}
