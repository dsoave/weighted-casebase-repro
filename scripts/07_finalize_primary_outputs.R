source("R/utils.R")
source("R/primary_config.R")
source("R/primary_validation.R")
source("R/primary_summary.R")
source("R/primary_tables.R")
source("R/primary_manuscript_compare.R")

ensure_dir(project_path("results", "primary_sims", "aggregates"))
ensure_dir(project_path("results", "primary_sims", "tables"))

scenarios <- load_primary_scenarios()
manuscript_path <- project_path("..", "paper_drafts", "current_draft.tex")

summary_manifest <- vector("list", nrow(scenarios))
comparison_rows <- vector("list", nrow(scenarios))

for (i in seq_len(nrow(scenarios))) {
  scenario_id <- scenarios$scenario_id[[i]]
  table_id <- scenarios$table_id[[i]]

  summary_obj <- summarize_primary_scenario(scenario_id)
  write_primary_summary_outputs(scenario_id, summary_obj)
  manuscript_table <- write_primary_manuscript_table(scenario_id, summary_obj)

  summary_manifest[[i]] <- data.frame(
    scenario_id = scenario_id,
    table_id = table_id,
    replicate_count = summary_obj$replicate_count,
    manuscript_table_csv = file.path(
      "results", "primary_sims", "tables", paste0(scenario_id, "_manuscript_ready.csv")
    ),
    row_count = nrow(manuscript_table),
    stringsAsFactors = FALSE
  )

  comparison_rows[[i]] <- compare_primary_table_to_manuscript(
    scenario_id = scenario_id,
    manuscript_path = manuscript_path
  )
}

summary_manifest_df <- do.call(rbind, summary_manifest)
comparison_df <- do.call(rbind, comparison_rows)

utils::write.csv(
  summary_manifest_df,
  project_path("results", "primary_sims", "tables", "manuscript_table_manifest.csv"),
  row.names = FALSE
)

utils::write.csv(
  comparison_df,
  project_path("results", "primary_sims", "aggregates", "manuscript_comparison_report.csv"),
  row.names = FALSE
)

material_df <- comparison_df[comparison_df$material_flag, , drop = FALSE]
utils::write.csv(
  material_df,
  project_path("results", "primary_sims", "aggregates", "material_discrepancies.csv"),
  row.names = FALSE
)

summary_df <- aggregate(
  cbind(
    abs_diff_mean_coefficient,
    abs_diff_bias,
    abs_diff_mean_model_se,
    abs_diff_empirical_se,
    abs_diff_coverage
  ) ~ scenario_id + table_id,
  data = comparison_df,
  FUN = max
)
summary_df$material_flag <- aggregate(
  material_flag ~ scenario_id + table_id,
  data = comparison_df,
  FUN = any
)$material_flag

utils::write.csv(
  summary_df,
  project_path("results", "primary_sims", "aggregates", "manuscript_comparison_summary.csv"),
  row.names = FALSE
)

metric_thresholds <- c(
  mean_coefficient = 0.02,
  bias = 0.02,
  mean_model_se = 0.01,
  empirical_se = 0.01,
  coverage = 0.03
)

metric_changes <- do.call(
  rbind,
  lapply(seq_len(nrow(comparison_df)), function(i) {
    row <- comparison_df[i, , drop = FALSE]
    do.call(
      rbind,
      lapply(names(metric_thresholds), function(metric_name) {
        abs_diff_name <- paste0("abs_diff_", metric_name)
        data.frame(
          scenario_id = row$scenario_id,
          table_id = row$table_id,
          row_label = row$row_label,
          metric = metric_name,
          new_value = row[[paste0("new_", metric_name)]],
          manuscript_value = row[[paste0("manuscript_", metric_name)]],
          abs_diff = row[[abs_diff_name]],
          threshold = metric_thresholds[[metric_name]],
          materially_changed = isTRUE(row[[abs_diff_name]] >= metric_thresholds[[metric_name]]),
          stringsAsFactors = FALSE
        )
      })
    )
  })
)

material_cells <- metric_changes[metric_changes$materially_changed, , drop = FALSE]
material_cells <- material_cells[order(material_cells$scenario_id, material_cells$row_label, material_cells$metric), ]

utils::write.csv(
  material_cells,
  project_path("results", "primary_sims", "aggregates", "material_cell_changes.csv"),
  row.names = FALSE
)

lognormal_rows <- do.call(
  rbind,
  lapply(c("lnorm5k", "lnorm10k", "lnorm50k", "lnorm100k"), function(scenario_id) {
    table_df <- utils::read.csv(
      project_path("results", "primary_sims", "tables", paste0(scenario_id, "_manuscript_ready.csv")),
      stringsAsFactors = FALSE
    )
    row <- table_df[table_df$row_label == "Cox weighted", , drop = FALSE]
    row$scenario_id <- scenario_id
    row$table_id <- get_primary_scenario(scenario_id)$table_id[[1]]
    row[, c(
      "scenario_id", "table_id", "row_label", "n_used", "n_missing",
      "mean_coefficient", "bias", "mean_model_se", "empirical_se",
      "coverage", "coverage_se", "coverage_with_se"
    )]
  })
)

utils::write.csv(
  lognormal_rows,
  project_path("results", "primary_sims", "tables", "lognormal_weighted_cox_rows.csv"),
  row.names = FALSE
)

latex_lines <- vapply(seq_len(nrow(lognormal_rows)), function(i) {
  row <- lognormal_rows[i, , drop = FALSE]
  paste0(
    row$scenario_id,
    ": Cox weighted & ",
    row$n_used,
    " & ",
    row$n_missing,
    " & ",
    row$mean_coefficient,
    " & ",
    row$bias,
    " & ",
    row$mean_model_se,
    " & ",
    row$empirical_se,
    " & ",
    row$coverage_with_se,
    " \\\\"
  )
}, character(1))

writeLines(
  latex_lines,
  project_path("results", "primary_sims", "tables", "lognormal_weighted_cox_rows.tex")
)

message("Primary manuscript-facing outputs finalized.")
