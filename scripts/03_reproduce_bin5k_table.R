source("R/utils.R")
source("R/primary_validation.R")
source("R/primary_summary.R")

scenario_id <- "bin5k"
summary_obj <- summarize_primary_scenario(scenario_id)
write_primary_summary_outputs(scenario_id, summary_obj)

table_df <- summary_obj$summary
table_df$coverage_with_se <- sprintf(
  "%.3f (%.3f)",
  table_df$coverage,
  table_df$coverage_se
)

manuscript_ready <- data.frame(
  row_label = table_df$row_label,
  mean_coefficient = round(table_df$mean_coefficient, 3),
  bias = round(table_df$bias, 3),
  mean_model_se = round(table_df$mean_model_se, 3),
  empirical_se = round(table_df$empirical_se, 3),
  coverage_with_se = table_df$coverage_with_se,
  stringsAsFactors = FALSE
)

utils::write.csv(
  manuscript_ready,
  project_path("results", "primary_sims", "tables", "bin5k_manuscript_ready.csv"),
  row.names = FALSE
)

print(manuscript_ready, row.names = FALSE)
message("bin5k table reproduced from saved outputs only.")
