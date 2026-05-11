expected_sensitivity_estweights_beta_columns <- function() {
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

expected_sensitivity_estweights_sampling_columns <- function() {
  c(
    "n_controls_sampled",
    "mean_known_weight",
    "median_known_weight",
    "p95_known_weight",
    "mean_estimated_weight",
    "median_estimated_weight",
    "p95_estimated_weight"
  )
}

validate_sensitivity_estweights_results_df <- function(results_df, expected) {
  actual <- colnames(results_df)
  missing <- setdiff(expected, actual)
  extra <- setdiff(actual, expected)

  if (length(missing) > 0L || length(extra) > 0L) {
    stop(
      paste(
        "Sensitivity estimated-weights result structure changed.",
        if (length(missing) > 0L) paste("Missing:", paste(missing, collapse = ", ")) else NULL,
        if (length(extra) > 0L) paste("Unexpected:", paste(extra, collapse = ", ")) else NULL
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

validate_sensitivity_estweights_replicate_object <- function(obj) {
  required_top <- c("meta", "beta_results", "sampling", "runtime")
  missing_top <- setdiff(required_top, names(obj))
  if (length(missing_top) > 0L) {
    stop(
      "Sensitivity estimated-weights replicate missing top-level fields: ",
      paste(missing_top, collapse = ", "),
      call. = FALSE
    )
  }

  required_meta <- c(
    "scenario_id", "scenario_label", "N", "beta", "event_scale", "event_shape",
    "eta1_z_to_x", "alpha1_z_to_sampling", "cases_n", "controls_target",
    "casebase_ratio", "replicate_id", "replicate_seed"
  )
  missing_meta <- setdiff(required_meta, names(obj$meta))
  if (length(missing_meta) > 0L) {
    stop(
      "Sensitivity estimated-weights replicate missing meta fields: ",
      paste(missing_meta, collapse = ", "),
      call. = FALSE
    )
  }

  validate_sensitivity_estweights_results_df(
    obj$beta_results,
    expected_sensitivity_estweights_beta_columns()
  )
  validate_sensitivity_estweights_results_df(
    obj$sampling,
    expected_sensitivity_estweights_sampling_columns()
  )

  invisible(TRUE)
}

expected_sensitivity_estweights_summary_columns <- function() {
  c(
    "scenario_id", "N", "method", "true_value",
    "mean_coef", "bias", "mean_se", "emp_se", "coverage",
    "n_reps_requested", "n_success", "n_fail", "fail_rate"
  )
}

expected_sensitivity_estweights_sampling_summary_columns <- function() {
  c(
    "scenario_id", "N",
    "mean_n_controls_sampled", "min_n_controls_sampled", "max_n_controls_sampled",
    "mean_known_weight", "median_known_weight", "p95_known_weight",
    "mean_estimated_weight", "median_estimated_weight", "p95_estimated_weight",
    "n_reps_requested"
  )
}

validate_sensitivity_estweights_summary_df <- function(summary_df, expected) {
  actual <- colnames(summary_df)
  if (!identical(actual, expected)) {
    stop(
      "Sensitivity estimated-weights summary structure changed. Expected columns: ",
      paste(expected, collapse = ", "),
      "; got: ",
      paste(actual, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(TRUE)
}
