build_primary_manuscript_table <- function(summary_obj) {
  table_df <- summary_obj$summary

  data.frame(
    row_label = table_df$row_label,
    n_used = table_df$n_used,
    n_missing = table_df$n_missing,
    mean_coefficient = round(table_df$mean_coefficient, 3),
    bias = round(table_df$bias, 3),
    mean_model_se = round(table_df$mean_model_se, 3),
    empirical_se = round(table_df$empirical_se, 3),
    coverage = round(table_df$coverage, 3),
    coverage_se = round(table_df$coverage_se, 3),
    coverage_with_se = sprintf(
      "%.3f (%.3f)",
      round(table_df$coverage, 3),
      round(table_df$coverage_se, 3)
    ),
    stringsAsFactors = FALSE
  )
}

write_primary_manuscript_table <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "primary_sims", "tables"))
  manuscript_table <- build_primary_manuscript_table(summary_obj)

  output_path <- project_path(
    "results",
    "primary_sims",
    "tables",
    paste0(scenario_id, "_manuscript_ready.csv")
  )

  utils::write.csv(manuscript_table, output_path, row.names = FALSE)
  manuscript_table
}
