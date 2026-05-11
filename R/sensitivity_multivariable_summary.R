load_sensitivity_multivariable_replicates <- function(scenario_id) {
  run_dir <- project_path("results", "sensitivity_sims", "multivariable", "runs", scenario_id)
  files <- list.files(run_dir, pattern = "^replicate_[0-9]+\\.rds$", full.names = TRUE)

  if (length(files) == 0L) {
    stop("No sensitivity multivariable replicate files found for scenario: ", scenario_id, call. = FALSE)
  }

  out <- lapply(files, readRDS)
  invisible(lapply(out, validate_sensitivity_multivariable_replicate_object))
  out
}

bind_sensitivity_multivariable_results <- function(replicate_objects) {
  rows <- lapply(replicate_objects, function(obj) {
    result_rows <- obj$results
    result_rows$scenario_id <- obj$meta$scenario_id
    result_rows$N <- obj$meta$N
    result_rows$replicate_id <- obj$meta$replicate_id
    result_rows
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  validate_sensitivity_multivariable_results_df(
    out[, expected_sensitivity_multivariable_result_columns(), drop = FALSE]
  )
  out
}

summarize_sensitivity_multivariable_estimates <- function(results_df, n_reps_requested) {
  groups <- split(
    results_df,
    interaction(results_df$scenario_id, results_df$method, results_df$parameter, drop = TRUE)
  )

  rows <- lapply(groups, function(group_df) {
    group_df <- group_df[order(group_df$replicate_id), , drop = FALSE]
    successes <- group_df$success & is.finite(group_df$estimate) & is.finite(group_df$se)
    success_df <- group_df[successes, , drop = FALSE]

    n_success <- nrow(success_df)
    n_fail <- n_reps_requested - n_success

    if (n_success == 0L) {
      mean_coef <- NA_real_
      bias <- NA_real_
      mean_se <- NA_real_
      emp_se <- NA_real_
      coverage <- NA_real_
    } else {
      q <- 1.96
      coverage <- mean(
        success_df$estimate - q * success_df$se <= success_df$true_value &
          success_df$estimate + q * success_df$se >= success_df$true_value
      )
      mean_coef <- mean(success_df$estimate)
      bias <- mean(success_df$estimate - success_df$true_value)
      mean_se <- sqrt(mean(success_df$se^2))
      emp_se <- stats::sd(success_df$estimate)
    }

    data.frame(
      scenario_id = group_df$scenario_id[[1]],
      N = group_df$N[[1]],
      method = group_df$method[[1]],
      parameter = group_df$parameter[[1]],
      true_value = group_df$true_value[[1]],
      mean_coef = mean_coef,
      bias = bias,
      mean_se = mean_se,
      emp_se = emp_se,
      coverage = coverage,
      n_reps_requested = n_reps_requested,
      n_success = n_success,
      n_fail = n_fail,
      fail_rate = n_fail / n_reps_requested,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out <- out[order(out$N, out$method, out$parameter), , drop = FALSE]
  validate_sensitivity_multivariable_summary_df(out)
  out
}

summarize_sensitivity_multivariable_scenario <- function(scenario_id, n_reps_requested = NULL) {
  replicate_objects <- load_sensitivity_multivariable_replicates(scenario_id)
  results_df <- bind_sensitivity_multivariable_results(replicate_objects)
  n_requested <- n_reps_requested %||% length(unique(results_df$replicate_id))
  summary_df <- summarize_sensitivity_multivariable_estimates(
    results_df = results_df,
    n_reps_requested = n_requested
  )

  list(
    replicate_count = length(replicate_objects),
    results = results_df,
    summary = summary_df
  )
}

write_sensitivity_multivariable_summary_outputs <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "sensitivity_sims", "multivariable", "aggregates"))
  ensure_dir(project_path("results", "sensitivity_sims", "multivariable", "tables"))

  saveRDS(
    summary_obj,
    project_path(
      "results", "sensitivity_sims", "multivariable", "aggregates",
      paste0(scenario_id, "_summary.rds")
    )
  )

  utils::write.csv(
    summary_obj$summary,
    project_path(
      "results", "sensitivity_sims", "multivariable", "tables",
      paste0(scenario_id, "_summary_table.csv")
    ),
    row.names = FALSE
  )
}
