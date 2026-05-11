expected_sensitivity_misspec_beta_columns <- function() {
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

expected_sensitivity_misspec_risk_columns <- function() {
  c(
    "method",
    "t_star",
    "x_ref",
    "true_risk",
    "predicted_risk",
    "risk_bias",
    "success",
    "failure_reason",
    "warning_count",
    "warnings",
    "n_requested",
    "n_used"
  )
}

validate_sensitivity_misspec_results_df <- function(results_df, expected) {
  actual <- colnames(results_df)
  missing <- setdiff(expected, actual)
  extra <- setdiff(actual, expected)

  if (length(missing) > 0L || length(extra) > 0L) {
    stop(
      paste(
        "Sensitivity misspecification result structure changed.",
        if (length(missing) > 0L) paste("Missing:", paste(missing, collapse = ", ")) else NULL,
        if (length(extra) > 0L) paste("Unexpected:", paste(extra, collapse = ", ")) else NULL
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

validate_sensitivity_misspec_replicate_object <- function(obj) {
  required_top <- c("meta", "beta_results", "risk_results", "runtime")
  missing_top <- setdiff(required_top, names(obj))
  if (length(missing_top) > 0L) {
    stop(
      "Sensitivity misspecification replicate missing top-level fields: ",
      paste(missing_top, collapse = ", "),
      call. = FALSE
    )
  }

  required_meta <- c(
    "scenario_id", "scenario_label", "N", "beta",
    "alpha_g", "lambda_g", "casebase_ratio",
    "replicate_id", "replicate_seed", "risk_x_ref"
  )
  missing_meta <- setdiff(required_meta, names(obj$meta))
  if (length(missing_meta) > 0L) {
    stop(
      "Sensitivity misspecification replicate missing meta fields: ",
      paste(missing_meta, collapse = ", "),
      call. = FALSE
    )
  }

  validate_sensitivity_misspec_results_df(
    obj$beta_results,
    expected_sensitivity_misspec_beta_columns()
  )
  validate_sensitivity_misspec_results_df(
    obj$risk_results,
    expected_sensitivity_misspec_risk_columns()
  )

  required_runtime <- c("elapsed_seconds", "status")
  missing_runtime <- setdiff(required_runtime, names(obj$runtime))
  if (length(missing_runtime) > 0L) {
    stop(
      "Sensitivity misspecification replicate missing runtime fields: ",
      paste(missing_runtime, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

expected_sensitivity_misspec_beta_summary_columns <- function() {
  c(
    "scenario_id", "N", "method", "true_value",
    "mean_coef", "bias", "mean_se", "emp_se", "coverage",
    "n_reps_requested", "n_success", "n_fail", "fail_rate"
  )
}

expected_sensitivity_misspec_risk_summary_columns <- function() {
  c(
    "scenario_id", "N", "method", "x_ref",
    "mean_t_star", "mean_true_risk", "mean_predicted_risk", "mean_risk_bias",
    "n_reps_requested", "n_success", "n_fail", "fail_rate"
  )
}

validate_sensitivity_misspec_summary_df <- function(summary_df, expected) {
  actual <- colnames(summary_df)
  if (!identical(actual, expected)) {
    stop(
      "Sensitivity misspecification summary structure changed. Expected columns: ",
      paste(expected, collapse = ", "),
      "; got: ",
      paste(actual, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(TRUE)
}
