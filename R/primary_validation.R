expected_primary_estimate_columns <- function() {
  c(
    "cox_coef_full",
    "cox_se_full",
    "cox_coef_naive",
    "cox_se_naive",
    "cox_coef_robust",
    "cox_se_robust",
    "cb_r100_coef_full",
    "cb_r100_se_full",
    "cb_r200_coef_full",
    "cb_r200_se_full",
    "cb_r500_coef_full",
    "cb_r500_se_full",
    "cb_r100_coef_naive",
    "cb_r100_se_naive",
    "cb_r200_coef_naive",
    "cb_r200_se_naive",
    "cb_r500_coef_naive",
    "cb_r500_se_naive",
    "cb_r100_coef_robust",
    "cb_r100_se_robust",
    "cb_r200_coef_robust",
    "cb_r200_se_robust",
    "cb_r500_coef_robust",
    "cb_r500_se_robust"
  )
}

validate_primary_estimates_df <- function(estimates_df) {
  expected <- expected_primary_estimate_columns()
  actual <- colnames(estimates_df)

  missing <- setdiff(expected, actual)
  extra <- setdiff(actual, expected)

  if (length(missing) > 0L || length(extra) > 0L) {
    stop(
      paste(
        "Primary estimate structure changed.",
        if (length(missing) > 0L) paste("Missing:", paste(missing, collapse = ", ")) else NULL,
        if (length(extra) > 0L) paste("Unexpected:", paste(extra, collapse = ", ")) else NULL
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

validate_primary_replicate_object <- function(obj) {
  required_top <- c("meta", "estimates", "runtime")
  missing_top <- setdiff(required_top, names(obj))
  if (length(missing_top) > 0L) {
    stop("Replicate object missing top-level fields: ", paste(missing_top, collapse = ", "), call. = FALSE)
  }

  required_meta <- c("scenario_id", "table_id", "distribution", "n", "beta", "event_scale", "event_shape", "replicate_id", "seed", "ratios")
  missing_meta <- setdiff(required_meta, names(obj$meta))
  if (length(missing_meta) > 0L) {
    stop("Replicate object missing meta fields: ", paste(missing_meta, collapse = ", "), call. = FALSE)
  }

  validate_primary_estimates_df(obj$estimates)

  required_runtime <- c("warnings", "elapsed_seconds", "status")
  missing_runtime <- setdiff(required_runtime, names(obj$runtime))
  if (length(missing_runtime) > 0L) {
    stop("Replicate object missing runtime fields: ", paste(missing_runtime, collapse = ", "), call. = FALSE)
  }

  invisible(TRUE)
}

expected_primary_summary_columns <- function() {
  c(
    "row_label",
    "n_used",
    "n_missing",
    "mean_coefficient",
    "bias",
    "mean_model_se",
    "empirical_se",
    "coverage",
    "coverage_se"
  )
}

validate_primary_summary_df <- function(summary_df) {
  expected <- expected_primary_summary_columns()
  actual <- colnames(summary_df)

  if (!identical(actual, expected)) {
    stop(
      "Primary summary structure changed. Expected columns: ",
      paste(expected, collapse = ", "),
      "; got: ",
      paste(actual, collapse = ", "),
      call. = FALSE
    )
  }

  if (!identical(summary_df$row_label, manuscript_row_labels())) {
    stop("Primary summary row order changed.", call. = FALSE)
  }

  invisible(TRUE)
}
