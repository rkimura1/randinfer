#' @keywords internal
rbci_eval <- function(x, beta0) {
  if (inherits(x, "rtloghr")) {
    stat <- stat_rtloghr(
      arm = x$input$trt,
      beta0 = beta0,
      input = x$input,
      config = x$config
    )

  } else if (inherits(x, "rtrmst")) {
    stat <- stat_rtrmst(
      arm = x$input$trt,
      beta0 = beta0,
      input = x$input,
      config = x$config,
      tail = x$config$tail_obs
    )

  } else if (inherits(x, "rtrmst_str")) {
    tmp <- stat_rtrmst_str(
      arm = x$input$trt,
      beta0 = beta0,
      input = x$input,
      config = x$config,
      tail = x$config$tail_obs
    )
    stat <- tmp$stat

  } else if (inherits(x, "rtrisk")) {
    stat <- stat_rtrisk(
      arm = x$input$trt,
      beta0 = beta0,
      input = x$input,
      config = x$config
    )

  } else {
    cli::cli_abort("Unsupported object class.")
  }

  pval <- calcpval(
    stat_obs = stat,
    stat_rdist = x$rt$stat_rdist,
    test = x$config$test,
    effect = x$effect,
    tau = x$config$tau
  )

  list(
    stat = stat,
    u_pval = pval$u_pval,
    l_pval = pval$l_pval,
    two_pval = pval$two_pval
  )
}
