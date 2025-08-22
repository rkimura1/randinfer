#' Print method to summarize the output.
#' @param x An object of class 'rerand'.
#' @param ... Further arguments passed to or from other methods.
#' @exportS3Method
print.rerand <- function(x, ...){
  cat("========= Summary =========\n")

  if (x$estimand == "str_maxcombo"){
    cat("maximum of Z statistics for stratified maxcombo test:", round(x$estimate, 3), "\n")
    # cat("FH class of G(rho, gamma)")
    cat("rho:", x$rho, ",","gamma", x$gamma,"\n")


  }else {
    if (x$zstat == TRUE){
      cat("Z statistics for ")
    }
    if (x$estimand == "str_drmst"){
      cat(sprintf("stratified dRMST (tau = %.1f): %.3f\n", x$tau, x$estimate))
    }
    if (x$estimand == "adj_drmst") {
      cat(sprintf("adjusted dRMST using IPCW (tau = %.1f): %.3f\n", x$tau, x$estimate))
    }
    if (x$estimand == "str_logrank") {
      cat(sprintf("stratified log-rank score: %.3f\n", x$estimate))
    }
    if (x$estimand == "adj_loghr") {
      cat(sprintf("adjusted log-HR: %.3f\n", x$estimate))
    }
    if (x$estimand == "str_loghr") {
      cat(sprintf("stratified log-HR: %.3f\n", x$estimate))
    }
  }

  if (is.na(x$margin)){
    cat("p-value:", round(x$pval, 3), "\n")
  }else{
    cat("p-value for Garthwaite's method:", round(x$pval[1], 3), "\n")
    cat("p-value for simple method:", round(x$pval[2], 3), "\n")
    cat("\n")
    cat("margin:", round(x$margin, 1), "\n")
  }

  cat("\n")
  cat("re-randomizations:", round(x$m, 3), "\n")
  cat("\n")

  cat("Notes:\n")
  if (x$zstat == TRUE){
    cat("* The pvalue was calculated based on randomization test using Z statistics.\n")
  }else{
    cat("* The pvalue was calculated based on randomization test\n")
    cat("  using Estimates itself or log-rank score.\n")
  }

  if (x$estimand == "str_drmst"){
    if (x$w == "n"){
      cat("Stratification was based on standardization.\n")
    }
    if (x$w == "invvar"){
      cat("Stratification was based on the inverse of variance.\n")
    }
    if (x$w == "equal"){
      cat("Stratification was based on the equal weight.\n")
    }
  }

  invisible(x)
}
