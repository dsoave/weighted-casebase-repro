load_primary_replicates <- function(scenario_id) {
  run_dir <- project_path("results", "primary_sims", "runs", scenario_id)
  files <- list.files(run_dir, pattern = "^replicate_[0-9]+\\.rds$", full.names = TRUE)

  if (length(files) == 0L) {
    stop("No replicate files found for scenario: ", scenario_id, call. = FALSE)
  }

  out <- lapply(files, readRDS)
  invisible(lapply(out, validate_primary_replicate_object))
  out
}

bind_primary_estimates <- function(replicate_objects) {
  rows <- lapply(replicate_objects, function(obj) {
    estimate_row <- obj$estimates
    estimate_row$scenario_id <- obj$meta$scenario_id
    estimate_row$table_id <- obj$meta$table_id
    estimate_row$replicate_id <- obj$meta$replicate_id
    estimate_row$seed <- obj$meta$seed
    estimate_row$status <- obj$runtime$status
    estimate_row$warning_count <- length(obj$runtime$warnings)
    estimate_row
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  validate_primary_estimates_df(out[, expected_primary_estimate_columns(), drop = FALSE])
  out
}

manuscript_row_order <- function() {
  c(
    "cox_coef_full",
    "cb_r100_coef_full",
    "cb_r200_coef_full",
    "cb_r500_coef_full",
    "cox_coef_naive",
    "cb_r100_coef_naive",
    "cb_r200_coef_naive",
    "cb_r500_coef_naive",
    "cox_coef_robust",
    "cb_r100_coef_robust",
    "cb_r200_coef_robust",
    "cb_r500_coef_robust"
  )
}

manuscript_row_labels <- function() {
  c(
    "Cox full",
    "Ratio 100 full",
    "Ratio 200 full",
    "Ratio 500 full",
    "Cox naive",
    "Ratio 100 naive",
    "Ratio 200 naive",
    "Ratio 500 naive",
    "Cox weighted",
    "Ratio 100 weighted",
    "Ratio 200 weighted",
    "Ratio 500 weighted"
  )
}

se_name_from_coef <- function(coef_name) {
  sub("_coef_", "_se_", coef_name, fixed = TRUE)
}

summarize_primary_estimates <- function(estimates_df, true_param = 1.5) {
  coef_names <- manuscript_row_order()
  se_names <- vapply(coef_names, se_name_from_coef, character(1))

  q <- stats::qnorm(0.975)

  rows <- lapply(seq_along(coef_names), function(i) {
    coef_name <- coef_names[[i]]
    se_name <- se_names[[i]]
    coef_values <- estimates_df[[coef_name]]
    se_values <- estimates_df[[se_name]]
    keep <- is.finite(coef_values) & is.finite(se_values)
    n_used <- sum(keep)
    n_missing <- length(keep) - n_used

    if (n_used == 0L) {
      coverage <- NA_real_
      coverage_se <- NA_real_
      mean_coefficient <- NA_real_
      bias <- NA_real_
      mean_model_se <- NA_real_
      empirical_se <- NA_real_
    } else {
      coef_values <- coef_values[keep]
      se_values <- se_values[keep]

      coverage <- mean(
        coef_values - q * se_values <= true_param &
          coef_values + q * se_values >= true_param
      )
      coverage_se <- sqrt(coverage * (1 - coverage) / n_used)
      mean_coefficient <- mean(coef_values)
      bias <- mean(coef_values - true_param)
      mean_model_se <- sqrt(mean(se_values^2))
      empirical_se <- stats::sd(coef_values)
    }

    data.frame(
      row_label = manuscript_row_labels()[[i]],
      n_used = n_used,
      n_missing = n_missing,
      mean_coefficient = mean_coefficient,
      bias = bias,
      mean_model_se = mean_model_se,
      empirical_se = empirical_se,
      coverage = coverage,
      coverage_se = coverage_se,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  validate_primary_summary_df(out)
  out
}

summarize_primary_scenario <- function(scenario_id, true_param = 1.5) {
  replicate_objects <- load_primary_replicates(scenario_id)
  estimates_df <- bind_primary_estimates(replicate_objects)
  summary_df <- summarize_primary_estimates(estimates_df, true_param = true_param)

  list(
    replicate_count = nrow(estimates_df),
    estimates = estimates_df,
    summary = summary_df
  )
}

write_primary_summary_outputs <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "primary_sims", "aggregates"))
  ensure_dir(project_path("results", "primary_sims", "tables"))

  saveRDS(
    summary_obj,
    project_path("results", "primary_sims", "aggregates", paste0(scenario_id, "_summary.rds"))
  )

  utils::write.csv(
    summary_obj$summary,
    project_path("results", "primary_sims", "tables", paste0(scenario_id, "_table.csv")),
    row.names = FALSE
  )
}
