format_sensitivity_censor_method_label <- function(method) {
  labels <- c(
    weighted_casebase = "Weighted casebase",
    weighted_cox = "Weighted Cox"
  )
  unname(labels[method] %||% method)
}

build_sensitivity_censor_beta_latex <- function(summary_df, scenario_id) {
  lines <- c(
    "\\begin{table}[ht]",
    "\\centering",
    paste0("\\caption{Binary independent random censoring sensitivity results for ", scenario_id, ".}"),
    "\\begin{tabular}{lrrrrrrrr}",
    "\\hline",
    "Method & True & Mean coef & Bias & Mean SE & Emp SE & Coverage & n fail & Fail rate \\\\",
    "\\hline"
  )

  for (i in seq_len(nrow(summary_df))) {
    row <- summary_df[i, , drop = FALSE]
    lines <- c(
      lines,
      sprintf(
        "%s & %.2f & %.3f & %.3f & %.3f & %.3f & %.3f & %d & %.3f \\\\",
        format_sensitivity_censor_method_label(row$method[[1]]),
        row$true_value[[1]],
        row$mean_coef[[1]],
        row$bias[[1]],
        row$mean_se[[1]],
        row$emp_se[[1]],
        row$coverage[[1]],
        as.integer(row$n_fail[[1]]),
        row$fail_rate[[1]]
      )
    )
  }

  c(lines, "\\hline", "\\end{tabular}", "\\end{table}")
}

build_sensitivity_censor_censoring_latex <- function(summary_df, scenario_id) {
  lines <- c(
    "\\begin{table}[ht]",
    "\\centering",
    paste0("\\caption{Achieved censoring proportions for binary independent random censoring scenario ", scenario_id, ".}"),
    "\\begin{tabular}{rrrr}",
    "\\hline",
    "Mean censoring & Min censoring & Max censoring & Replicates \\\\",
    "\\hline"
  )

  row <- summary_df[1, , drop = FALSE]
  lines <- c(
    lines,
    sprintf(
      "%.3f & %.3f & %.3f & %d \\\\",
      row$mean_censoring_prop[[1]],
      row$min_censoring_prop[[1]],
      row$max_censoring_prop[[1]],
      as.integer(row$n_reps_requested[[1]])
    ),
    "\\hline",
    "\\end{tabular}",
    "\\end{table}"
  )

  lines
}

write_sensitivity_censor_table_outputs <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "sensitivity_sims", "random_censoring", "tables"))

  writeLines(
    build_sensitivity_censor_beta_latex(summary_obj$beta_summary, scenario_id),
    project_path(
      "results", "sensitivity_sims", "random_censoring", "tables",
      paste0(scenario_id, "_beta_summary_table.tex")
    )
  )

  writeLines(
    build_sensitivity_censor_censoring_latex(summary_obj$censoring_summary, scenario_id),
    project_path(
      "results", "sensitivity_sims", "random_censoring", "tables",
      paste0(scenario_id, "_censoring_summary_table.tex")
    )
  )
}
