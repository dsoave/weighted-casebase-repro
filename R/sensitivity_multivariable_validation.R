expected_sensitivity_multivariable_result_columns <- function() {
  c(
    "method",
    "parameter",
    "true_value",
    "estimate",
    "se",
    "success",
    "failure_reason",
    "warning_count",
    "warnings",
    "converged",
    "n_requested",
    "n_used"
  )
}

validate_sensitivity_multivariable_results_df <- function(results_df) {
  expected <- expected_sensitivity_multivariable_result_columns()
  actual <- colnames(results_df)
  missing <- setdiff(expected, actual)
  extra <- setdiff(actual, expected)

  if (length(missing) > 0L || length(extra) > 0L) {
    stop(
      paste(
        "Sensitivity multivariable result structure changed.",
        if (length(missing) > 0L) paste("Missing:", paste(missing, collapse = ", ")) else NULL,
        if (length(extra) > 0L) paste("Unexpected:", paste(extra, collapse = ", ")) else NULL
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

validate_sensitivity_multivariable_replicate_object <- function(obj) {
  required_top <- c("meta", "results", "runtime")
  missing_top <- setdiff(required_top, names(obj))
  if (length(missing_top) > 0L) {
    stop(
      "Sensitivity multivariable replicate missing top-level fields: ",
      paste(missing_top, collapse = ", "),
      call. = FALSE
    )
  }

  required_meta <- c(
    "scenario_id", "scenario_label", "N", "beta_x1", "beta_x2",
    "casebase_ratio", "replicate_id", "replicate_seed"
  )
  missing_meta <- setdiff(required_meta, names(obj$meta))
  if (length(missing_meta) > 0L) {
    stop(
      "Sensitivity multivariable replicate missing meta fields: ",
      paste(missing_meta, collapse = ", "),
      call. = FALSE
    )
  }

  validate_sensitivity_multivariable_results_df(obj$results)

  required_runtime <- c("elapsed_seconds", "status")
  missing_runtime <- setdiff(required_runtime, names(obj$runtime))
  if (length(missing_runtime) > 0L) {
    stop(
      "Sensitivity multivariable replicate missing runtime fields: ",
      paste(missing_runtime, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

expected_sensitivity_multivariable_summary_columns <- function() {
  c(
    "scenario_id", "N", "method", "parameter", "true_value",
    "mean_coef", "bias", "mean_se", "emp_se", "coverage",
    "n_reps_requested", "n_success", "n_fail", "fail_rate"
  )
}

validate_sensitivity_multivariable_summary_df <- function(summary_df) {
  expected <- expected_sensitivity_multivariable_summary_columns()
  actual <- colnames(summary_df)

  if (!identical(actual, expected)) {
    stop(
      "Sensitivity multivariable summary structure changed. Expected columns: ",
      paste(expected, collapse = ", "),
      "; got: ",
      paste(actual, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(TRUE)
}
