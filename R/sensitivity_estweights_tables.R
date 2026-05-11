format_sensitivity_estweights_method_label <- function(method) {
  labels <- c(
    weighted_casebase_estimated = "Weighted casebase estimated",
    weighted_casebase_known = "Weighted casebase known",
    weighted_cox_estimated = "Weighted Cox estimated",
    weighted_cox_known = "Weighted Cox known"
  )
  unname(labels[method] %||% method)
}

build_sensitivity_estweights_beta_latex <- function(summary_df, scenario_id) {
  lines <- c(
    "\\begin{table}[ht]",
    "\\centering",
    paste0("\\caption{Binary estimated inclusion probability sensitivity results for ", scenario_id, ".}"),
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
        format_sensitivity_estweights_method_label(row$method[[1]]),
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

build_sensitivity_estweights_sampling_latex <- function(summary_df, scenario_id) {
  row <- summary_df[1, , drop = FALSE]

  c(
    "\\begin{table}[ht]",
    "\\centering",
    paste0("\\caption{Achieved control sampling and weight summaries for ", scenario_id, ".}"),
    "\\begin{tabular}{rrrrrrrrrr}",
    "\\hline",
    "Mean n controls & Min n controls & Max n controls & Mean known wt & Median known wt & P95 known wt & Mean est wt & Median est wt & P95 est wt & Reps \\\\",
    "\\hline",
    sprintf(
      "%.1f & %d & %d & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f & %d \\\\",
      row$mean_n_controls_sampled[[1]],
      as.integer(row$min_n_controls_sampled[[1]]),
      as.integer(row$max_n_controls_sampled[[1]]),
      row$mean_known_weight[[1]],
      row$median_known_weight[[1]],
      row$p95_known_weight[[1]],
      row$mean_estimated_weight[[1]],
      row$median_estimated_weight[[1]],
      row$p95_estimated_weight[[1]],
      as.integer(row$n_reps_requested[[1]])
    ),
    "\\hline",
    "\\end{tabular}",
    "\\end{table}"
  )
}

write_sensitivity_estweights_table_outputs <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "sensitivity_sims", "estimated_weights", "tables"))

  writeLines(
    build_sensitivity_estweights_beta_latex(summary_obj$beta_summary, scenario_id),
    project_path("results", "sensitivity_sims", "estimated_weights", "tables", paste0(scenario_id, "_beta_summary_table.tex"))
  )

  writeLines(
    build_sensitivity_estweights_sampling_latex(summary_obj$sampling_summary, scenario_id),
    project_path("results", "sensitivity_sims", "estimated_weights", "tables", paste0(scenario_id, "_sampling_summary_table.tex"))
  )
}
