load_sensitivity_censor_replicates <- function(scenario_id) {
  run_dir <- project_path("results", "sensitivity_sims", "random_censoring", "runs", scenario_id)
  files <- list.files(run_dir, pattern = "^replicate_[0-9]+\\.rds$", full.names = TRUE)

  if (length(files) == 0L) {
    stop("No sensitivity censoring replicate files found for scenario: ", scenario_id, call. = FALSE)
  }

  out <- lapply(files, readRDS)
  invisible(lapply(out, validate_sensitivity_censor_replicate_object))
  out
}

bind_sensitivity_censor_beta_results <- function(replicate_objects) {
  rows <- lapply(replicate_objects, function(obj) {
    out <- obj$beta_results
    out$scenario_id <- obj$meta$scenario_id
    out$N <- obj$meta$N
    out$replicate_id <- obj$meta$replicate_id
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  validate_sensitivity_censor_results_df(
    out[, expected_sensitivity_censor_beta_columns(), drop = FALSE],
    expected_sensitivity_censor_beta_columns()
  )
  out
}

bind_sensitivity_censor_censoring_results <- function(replicate_objects) {
  out <- do.call(rbind, lapply(replicate_objects, function(obj) {
    data.frame(
      scenario_id = obj$meta$scenario_id,
      N = obj$meta$N,
      lambda_c = obj$meta$lambda_c,
      replicate_id = obj$meta$replicate_id,
      censoring_prop = obj$censoring$censoring_prop,
      tau = obj$censoring$tau,
      observed_events = obj$censoring$observed_events,
      stringsAsFactors = FALSE
    )
  }))
  rownames(out) <- NULL
  out
}

summarize_sensitivity_censor_beta <- function(results_df, n_reps_requested) {
  groups <- split(results_df, interaction(results_df$scenario_id, results_df$method, drop = TRUE))

  out <- do.call(rbind, lapply(groups, function(group_df) {
    group_df <- group_df[order(group_df$replicate_id), , drop = FALSE]
    success_df <- group_df[group_df$success & is.finite(group_df$estimate) & is.finite(group_df$se), , drop = FALSE]
    n_success <- nrow(success_df)
    n_fail <- n_reps_requested - n_success

    if (n_success == 0L) {
      mean_coef <- NA_real_
      bias <- NA_real_
      mean_se <- NA_real_
      emp_se <- NA_real_
      coverage <- NA_real_
    } else {
      mean_coef <- mean(success_df$estimate)
      bias <- mean(success_df$estimate - success_df$true_value)
      mean_se <- sqrt(mean(success_df$se^2))
      emp_se <- stats::sd(success_df$estimate)
      coverage <- mean(
        success_df$estimate - 1.96 * success_df$se <= success_df$true_value &
          success_df$estimate + 1.96 * success_df$se >= success_df$true_value
      )
    }

    data.frame(
      scenario_id = group_df$scenario_id[[1]],
      N = group_df$N[[1]],
      method = group_df$method[[1]],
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
  }))

  rownames(out) <- NULL
  out <- out[order(out$N, out$method), , drop = FALSE]
  validate_sensitivity_censor_summary_df(out, expected_sensitivity_censor_summary_columns())
  out
}

summarize_sensitivity_censor_censoring <- function(censoring_df, n_reps_requested) {
  groups <- split(censoring_df, censoring_df$scenario_id)

  out <- do.call(rbind, lapply(groups, function(group_df) {
    data.frame(
      scenario_id = group_df$scenario_id[[1]],
      N = group_df$N[[1]],
      lambda_c = group_df$lambda_c[[1]],
      mean_censoring_prop = mean(group_df$censoring_prop),
      min_censoring_prop = min(group_df$censoring_prop),
      max_censoring_prop = max(group_df$censoring_prop),
      n_reps_requested = n_reps_requested,
      stringsAsFactors = FALSE
    )
  }))

  rownames(out) <- NULL
  out <- out[order(out$N), , drop = FALSE]
  validate_sensitivity_censor_summary_df(out, expected_sensitivity_censor_censoring_columns())
  out
}

summarize_sensitivity_censor_scenario <- function(scenario_id, n_reps_requested = NULL) {
  replicate_objects <- load_sensitivity_censor_replicates(scenario_id)
  beta_results <- bind_sensitivity_censor_beta_results(replicate_objects)
  censoring_results <- bind_sensitivity_censor_censoring_results(replicate_objects)
  n_requested <- n_reps_requested %||% length(unique(beta_results$replicate_id))

  list(
    replicate_count = length(replicate_objects),
    beta_results = beta_results,
    censoring_results = censoring_results,
    beta_summary = summarize_sensitivity_censor_beta(beta_results, n_requested),
    censoring_summary = summarize_sensitivity_censor_censoring(censoring_results, n_requested)
  )
}

write_sensitivity_censor_summary_outputs <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "sensitivity_sims", "random_censoring", "aggregates"))
  ensure_dir(project_path("results", "sensitivity_sims", "random_censoring", "tables"))

  saveRDS(
    summary_obj,
    project_path(
      "results", "sensitivity_sims", "random_censoring", "aggregates",
      paste0(scenario_id, "_summary.rds")
    )
  )

  utils::write.csv(
    summary_obj$beta_summary,
    project_path(
      "results", "sensitivity_sims", "random_censoring", "tables",
      paste0(scenario_id, "_beta_summary_table.csv")
    ),
    row.names = FALSE
  )

  utils::write.csv(
    summary_obj$censoring_summary,
    project_path(
      "results", "sensitivity_sims", "random_censoring", "tables",
      paste0(scenario_id, "_censoring_summary_table.csv")
    ),
    row.names = FALSE
  )
}
