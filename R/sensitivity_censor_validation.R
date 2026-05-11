expected_sensitivity_censor_beta_columns <- function() {
  c(
    "method",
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

expected_sensitivity_censor_summary_columns <- function() {
  c(
    "scenario_id", "N", "method", "true_value",
    "mean_coef", "bias", "mean_se", "emp_se", "coverage",
    "n_reps_requested", "n_success", "n_fail", "fail_rate"
  )
}

expected_sensitivity_censor_censoring_columns <- function() {
  c(
    "scenario_id", "N", "lambda_c",
    "mean_censoring_prop", "min_censoring_prop", "max_censoring_prop",
    "n_reps_requested"
  )
}

validate_sensitivity_censor_results_df <- function(results_df, expected) {
  actual <- colnames(results_df)
  missing <- setdiff(expected, actual)
  extra <- setdiff(actual, expected)

  if (length(missing) > 0L || length(extra) > 0L) {
    stop(
      paste(
        "Sensitivity censoring result structure changed.",
        if (length(missing) > 0L) paste("Missing:", paste(missing, collapse = ", ")) else NULL,
        if (length(extra) > 0L) paste("Unexpected:", paste(extra, collapse = ", ")) else NULL
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

validate_sensitivity_censor_replicate_object <- function(obj) {
  required_top <- c("meta", "beta_results", "censoring", "runtime")
  missing_top <- setdiff(required_top, names(obj))
  if (length(missing_top) > 0L) {
    stop(
      "Sensitivity censoring replicate missing top-level fields: ",
      paste(missing_top, collapse = ", "),
      call. = FALSE
    )
  }

  required_meta <- c(
    "scenario_id", "scenario_label", "N", "beta",
    "event_scale", "event_shape", "lambda_c", "casebase_ratio",
    "replicate_id", "replicate_seed"
  )
  missing_meta <- setdiff(required_meta, names(obj$meta))
  if (length(missing_meta) > 0L) {
    stop(
      "Sensitivity censoring replicate missing meta fields: ",
      paste(missing_meta, collapse = ", "),
      call. = FALSE
    )
  }

  validate_sensitivity_censor_results_df(
    obj$beta_results,
    expected_sensitivity_censor_beta_columns()
  )

  required_censoring <- c("censoring_prop", "tau", "observed_events")
  missing_censoring <- setdiff(required_censoring, names(obj$censoring))
  if (length(missing_censoring) > 0L) {
    stop(
      "Sensitivity censoring replicate missing censoring fields: ",
      paste(missing_censoring, collapse = ", "),
      call. = FALSE
    )
  }

  required_runtime <- c("elapsed_seconds", "status")
  missing_runtime <- setdiff(required_runtime, names(obj$runtime))
  if (length(missing_runtime) > 0L) {
    stop(
      "Sensitivity censoring replicate missing runtime fields: ",
      paste(missing_runtime, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

validate_sensitivity_censor_summary_df <- function(summary_df, expected) {
  actual <- colnames(summary_df)
  if (!identical(actual, expected)) {
    stop(
      "Sensitivity censoring summary structure changed. Expected columns: ",
      paste(expected, collapse = ", "),
      "; got: ",
      paste(actual, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(TRUE)
}
