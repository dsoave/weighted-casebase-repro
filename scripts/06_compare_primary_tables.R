source("R/utils.R")
source("R/primary_config.R")
source("R/primary_validation.R")
source("R/primary_summary.R")
source("R/primary_tables.R")
source("R/primary_manuscript_compare.R")

args <- commandArgs(trailingOnly = TRUE)
requested_scenarios <- if (length(args) > 0L) args else NULL

scenarios <- load_primary_scenarios()
if (!is.null(requested_scenarios)) {
  scenarios <- scenarios[scenarios$scenario_id %in% requested_scenarios, , drop = FALSE]
}

if (nrow(scenarios) == 0L) {
  stop("No scenarios selected for manuscript comparison.", call. = FALSE)
}

manuscript_path <- project_path("..", "paper_drafts", "current_draft.tex")
comparison_rows <- lapply(
  scenarios$scenario_id,
  compare_primary_table_to_manuscript,
  manuscript_path = manuscript_path
)
comparison_df <- do.call(rbind, comparison_rows)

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
summary_df$material_flag <- aggregate(material_flag ~ scenario_id + table_id, data = comparison_df, FUN = any)$material_flag

utils::write.csv(
  summary_df,
  project_path("results", "primary_sims", "aggregates", "manuscript_comparison_summary.csv"),
  row.names = FALSE
)

print(summary_df, row.names = FALSE)
message("Primary manuscript comparison report written.")
