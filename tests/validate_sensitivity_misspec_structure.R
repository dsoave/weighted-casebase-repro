source("R/utils.R")
source("R/sensitivity_misspec_validation.R")

args <- commandArgs(trailingOnly = TRUE)
scenario_id <- args[[1]] %||% stop("Supply a scenario id.", call. = FALSE)

replicate_path <- project_path(
  "results", "sensitivity_sims", "misspecification", "runs", scenario_id, "replicate_0001.rds"
)
summary_path <- project_path(
  "results", "sensitivity_sims", "misspecification", "aggregates", paste0(scenario_id, "_summary.rds")
)

validate_sensitivity_misspec_replicate_object(readRDS(replicate_path))
summary_obj <- readRDS(summary_path)
validate_sensitivity_misspec_summary_df(summary_obj$beta_summary, expected_sensitivity_misspec_beta_summary_columns())
validate_sensitivity_misspec_summary_df(summary_obj$risk_summary, expected_sensitivity_misspec_risk_summary_columns())

message("Sensitivity misspecification structure validation passed for scenario ", scenario_id, ".")
