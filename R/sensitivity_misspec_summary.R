load_sensitivity_misspec_replicates <- function(scenario_id) {
  run_dir <- project_path("results", "sensitivity_sims", "misspecification", "runs", scenario_id)
  files <- list.files(run_dir, pattern = "^replicate_[0-9]+\\.rds$", full.names = TRUE)

  if (length(files) == 0L) {
    stop("No sensitivity misspecification replicate files found for scenario: ", scenario_id, call. = FALSE)
  }

  out <- lapply(files, readRDS)
  invisible(lapply(out, validate_sensitivity_misspec_replicate_object))
  out
}

bind_sensitivity_misspec_beta_results <- function(replicate_objects) {
  rows <- lapply(replicate_objects, function(obj) {
    out <- obj$beta_results
    out$scenario_id <- obj$meta$scenario_id
    out$N <- obj$meta$N
    out$replicate_id <- obj$meta$replicate_id
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  validate_sensitivity_misspec_results_df(
    out[, expected_sensitivity_misspec_beta_columns(), drop = FALSE],
    expected_sensitivity_misspec_beta_columns()
  )
  out
}

bind_sensitivity_misspec_risk_results <- function(replicate_objects) {
  rows <- lapply(replicate_objects, function(obj) {
    out <- obj$risk_results
    out$scenario_id <- obj$meta$scenario_id
    out$N <- obj$meta$N
    out$replicate_id <- obj$meta$replicate_id
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  validate_sensitivity_misspec_results_df(
    out[, expected_sensitivity_misspec_risk_columns(), drop = FALSE],
    expected_sensitivity_misspec_risk_columns()
  )
  out
}

summarize_sensitivity_misspec_beta <- function(results_df, n_reps_requested) {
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
  validate_sensitivity_misspec_summary_df(out, expected_sensitivity_misspec_beta_summary_columns())
  out
}

summarize_sensitivity_misspec_risk <- function(results_df, n_reps_requested) {
  groups <- split(results_df, interaction(results_df$scenario_id, results_df$method, drop = TRUE))

  out <- do.call(rbind, lapply(groups, function(group_df) {
    group_df <- group_df[order(group_df$replicate_id), , drop = FALSE]
    success_df <- group_df[group_df$success & is.finite(group_df$predicted_risk) & is.finite(group_df$true_risk), , drop = FALSE]
    n_success <- nrow(success_df)
    n_fail <- n_reps_requested - n_success

    data.frame(
      scenario_id = group_df$scenario_id[[1]],
      N = group_df$N[[1]],
      method = group_df$method[[1]],
      x_ref = group_df$x_ref[[1]],
      mean_t_star = if (n_success == 0L) NA_real_ else mean(success_df$t_star),
      mean_true_risk = if (n_success == 0L) NA_real_ else mean(success_df$true_risk),
      mean_predicted_risk = if (n_success == 0L) NA_real_ else mean(success_df$predicted_risk),
      mean_risk_bias = if (n_success == 0L) NA_real_ else mean(success_df$risk_bias),
      n_reps_requested = n_reps_requested,
      n_success = n_success,
      n_fail = n_fail,
      fail_rate = n_fail / n_reps_requested,
      stringsAsFactors = FALSE
    )
  }))

  rownames(out) <- NULL
  out <- out[order(out$N, out$method), , drop = FALSE]
  validate_sensitivity_misspec_summary_df(out, expected_sensitivity_misspec_risk_summary_columns())
  out
}

summarize_sensitivity_misspec_scenario <- function(scenario_id, n_reps_requested = NULL) {
  replicate_objects <- load_sensitivity_misspec_replicates(scenario_id)
  beta_results <- bind_sensitivity_misspec_beta_results(replicate_objects)
  risk_results <- bind_sensitivity_misspec_risk_results(replicate_objects)
  n_requested <- n_reps_requested %||% length(unique(beta_results$replicate_id))

  list(
    replicate_count = length(replicate_objects),
    beta_results = beta_results,
    risk_results = risk_results,
    beta_summary = summarize_sensitivity_misspec_beta(beta_results, n_requested),
    risk_summary = summarize_sensitivity_misspec_risk(risk_results, n_requested)
  )
}

write_sensitivity_misspec_summary_outputs <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "sensitivity_sims", "misspecification", "aggregates"))
  ensure_dir(project_path("results", "sensitivity_sims", "misspecification", "tables"))

  saveRDS(
    summary_obj,
    project_path(
      "results", "sensitivity_sims", "misspecification", "aggregates",
      paste0(scenario_id, "_summary.rds")
    )
  )

  utils::write.csv(
    summary_obj$beta_summary,
    project_path(
      "results", "sensitivity_sims", "misspecification", "tables",
      paste0(scenario_id, "_beta_summary_table.csv")
    ),
    row.names = FALSE
  )

  utils::write.csv(
    summary_obj$risk_summary,
    project_path(
      "results", "sensitivity_sims", "misspecification", "tables",
      paste0(scenario_id, "_risk_summary_table.csv")
    ),
    row.names = FALSE
  )
}
