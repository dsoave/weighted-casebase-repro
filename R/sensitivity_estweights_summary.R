load_sensitivity_estweights_replicates <- function(scenario_id) {
  run_dir <- project_path("results", "sensitivity_sims", "estimated_weights", "runs", scenario_id)
  files <- list.files(run_dir, pattern = "^replicate_[0-9]+\\.rds$", full.names = TRUE)

  if (length(files) == 0L) {
    stop("No sensitivity estimated-weights replicate files found for scenario: ", scenario_id, call. = FALSE)
  }

  out <- lapply(files, readRDS)
  invisible(lapply(out, validate_sensitivity_estweights_replicate_object))
  out
}

bind_sensitivity_estweights_beta_results <- function(replicate_objects) {
  rows <- lapply(replicate_objects, function(obj) {
    out <- obj$beta_results
    out$scenario_id <- obj$meta$scenario_id
    out$N <- obj$meta$N
    out$replicate_id <- obj$meta$replicate_id
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  validate_sensitivity_estweights_results_df(
    out[, expected_sensitivity_estweights_beta_columns(), drop = FALSE],
    expected_sensitivity_estweights_beta_columns()
  )
  out
}

bind_sensitivity_estweights_sampling_results <- function(replicate_objects) {
  out <- do.call(rbind, lapply(replicate_objects, function(obj) {
    cbind(
      data.frame(
        scenario_id = obj$meta$scenario_id,
        N = obj$meta$N,
        replicate_id = obj$meta$replicate_id,
        stringsAsFactors = FALSE
      ),
      obj$sampling
    )
  }))
  rownames(out) <- NULL
  out
}

summarize_sensitivity_estweights_beta <- function(results_df, n_reps_requested) {
  groups <- split(results_df, interaction(results_df$scenario_id, results_df$method, drop = TRUE))

  out <- do.call(rbind, lapply(groups, function(group_df) {
    success_df <- group_df[group_df$success & is.finite(group_df$estimate) & is.finite(group_df$se), , drop = FALSE]
    n_success <- nrow(success_df)
    n_fail <- n_reps_requested - n_success

    data.frame(
      scenario_id = group_df$scenario_id[[1]],
      N = group_df$N[[1]],
      method = group_df$method[[1]],
      true_value = group_df$true_value[[1]],
      mean_coef = if (n_success == 0L) NA_real_ else mean(success_df$estimate),
      bias = if (n_success == 0L) NA_real_ else mean(success_df$estimate - success_df$true_value),
      mean_se = if (n_success == 0L) NA_real_ else sqrt(mean(success_df$se^2)),
      emp_se = if (n_success <= 1L) NA_real_ else stats::sd(success_df$estimate),
      coverage = if (n_success == 0L) NA_real_ else mean(
        success_df$estimate - 1.96 * success_df$se <= success_df$true_value &
          success_df$estimate + 1.96 * success_df$se >= success_df$true_value
      ),
      n_reps_requested = n_reps_requested,
      n_success = n_success,
      n_fail = n_fail,
      fail_rate = n_fail / n_reps_requested,
      stringsAsFactors = FALSE
    )
  }))

  rownames(out) <- NULL
  out <- out[order(out$N, out$method), , drop = FALSE]
  validate_sensitivity_estweights_summary_df(out, expected_sensitivity_estweights_summary_columns())
  out
}

summarize_sensitivity_estweights_sampling <- function(sampling_df, n_reps_requested) {
  groups <- split(sampling_df, sampling_df$scenario_id)

  out <- do.call(rbind, lapply(groups, function(group_df) {
    data.frame(
      scenario_id = group_df$scenario_id[[1]],
      N = group_df$N[[1]],
      mean_n_controls_sampled = mean(group_df$n_controls_sampled),
      min_n_controls_sampled = min(group_df$n_controls_sampled),
      max_n_controls_sampled = max(group_df$n_controls_sampled),
      mean_known_weight = mean(group_df$mean_known_weight),
      median_known_weight = mean(group_df$median_known_weight),
      p95_known_weight = mean(group_df$p95_known_weight),
      mean_estimated_weight = mean(group_df$mean_estimated_weight),
      median_estimated_weight = mean(group_df$median_estimated_weight),
      p95_estimated_weight = mean(group_df$p95_estimated_weight),
      n_reps_requested = n_reps_requested,
      stringsAsFactors = FALSE
    )
  }))

  rownames(out) <- NULL
  out <- out[order(out$N), , drop = FALSE]
  validate_sensitivity_estweights_summary_df(out, expected_sensitivity_estweights_sampling_summary_columns())
  out
}

summarize_sensitivity_estweights_scenario <- function(scenario_id, n_reps_requested = NULL) {
  replicate_objects <- load_sensitivity_estweights_replicates(scenario_id)
  beta_results <- bind_sensitivity_estweights_beta_results(replicate_objects)
  sampling_results <- bind_sensitivity_estweights_sampling_results(replicate_objects)
  n_requested <- n_reps_requested %||% length(unique(beta_results$replicate_id))

  list(
    replicate_count = length(replicate_objects),
    beta_results = beta_results,
    sampling_results = sampling_results,
    beta_summary = summarize_sensitivity_estweights_beta(beta_results, n_requested),
    sampling_summary = summarize_sensitivity_estweights_sampling(sampling_results, n_requested)
  )
}

write_sensitivity_estweights_summary_outputs <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "sensitivity_sims", "estimated_weights", "aggregates"))
  ensure_dir(project_path("results", "sensitivity_sims", "estimated_weights", "tables"))

  saveRDS(
    summary_obj,
    project_path("results", "sensitivity_sims", "estimated_weights", "aggregates", paste0(scenario_id, "_summary.rds"))
  )

  utils::write.csv(
    summary_obj$beta_summary,
    project_path("results", "sensitivity_sims", "estimated_weights", "tables", paste0(scenario_id, "_beta_summary_table.csv")),
    row.names = FALSE
  )

  utils::write.csv(
    summary_obj$sampling_summary,
    project_path("results", "sensitivity_sims", "estimated_weights", "tables", paste0(scenario_id, "_sampling_summary_table.csv")),
    row.names = FALSE
  )
}
