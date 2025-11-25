#' Internal function to initial check arguments
#' @keywords internal
check_args <- function(
  rform,
  cform,
  est,
  tau,
  rho,
  gamma,
  margin,
  use_z,
  trt0,
  time
) {
  if (is.null(cform)) {
    cform <- rform
  }

  if (length(margin) != 1 || margin < 0) {
    cli::cli_abort("`margin` must be a single numeric value >= 0.")
  }

  if (est %in% c("str_drmst", "adj_drmst")) {
    if (is.null(tau)) {
      cli::cli_abort(
        c(
          "`tau` must be specified for dRMST-based estimation.",
          "x" = "`tau` is missing, with no default."
        )
      )
    }

    if (!is.numeric(tau) || length(tau) != 1) {
      cli::cli_abort("`tau` must be a single numeric value.")
    }

    if (max(time) < tau) {
      print(tau)

      cli::cli_abort(
        c(
          "`tau` must be less than or equal to the maximum observed time
          ({max(time)}).",
          "x" = "`tau` is {tau}."
        )
      )
    }
    if (sum(trt0 == 1) == 0 || sum(trt0 == 0) == 0) {
      cli::cli_abort("at least one group does not contain any subjects.")
    }
  } else {
    if (!is.null(tau)) {
      cli::cli_warn("`tau` is ignored since `est = \"{est}\"` is selected.")
    }
    tau <- NULL
  }

  if (est == "str_maxcombo") {
    if (is.null(rho)) {
      rho <- c(0, 1, 1, 0)
      cli::cli_inform("Default `rho` was set to {.val c(0, 1, 1, 0)}.")
    }
    if (is.null(gamma)) {
      gamma <- c(0, 0, 1, 1)
      cli::cli_inform("Default `gamma` was set to {.val c(0, 0, 1, 1)}.")
    }
    if (length(rho) != length(gamma)) {
      cli::cli_abort(
        "Length mismatch: length(`rho`) = length(`rho`),
        length(`gamma`) = {length(gamma)}."
      )
    }
    if (!isTRUE(use_z)) {
      cli::cli_warn(
        c(
          "str_maxcombo() only supports `use_z = TRUE`.",
          "i" = "Automatically set `use_z = TRUE`."
        )
      )
      use_z <- TRUE
    }
    if (margin != 0) {
      cli::cli_warn(
        "`margin` was set to {.val 0} because the stratified maxcombo test
        does not support margins."
      )
      margin <- 0
    }
  } else if (est == "str_logrank") {

    if (is.null(rho)) {
      rho <- 0
    }
    if (is.null(gamma)) {
      gamma <- 0
    }
    if (length(rho) != 1 || length(gamma) != 1) {
      cli::cli_abort(
        "`rho` and  `gamma` must be a single numeric value"
      )
    }
    if (margin != 0) {
      cli::cli_warn(
        "`margin` was set to {.val 0} because `est = \"str_logrank\"` does not
        support non-inferiority tests."
      )
      margin <- 0
    }
  } else {
    if (!is.null(rho) || !is.null(gamma)) {
      cli::cli_warn(
        "`rho` and `gamma` are ignored because `est = \"{est}\"` is selected."
      )
    }
    rho <- NULL
    gamma <- NULL
  }

  list(
    cform = cform,
    tau = tau,
    rho = rho,
    gamma = gamma,
    margin = margin,
    use_z = use_z
  )
}
