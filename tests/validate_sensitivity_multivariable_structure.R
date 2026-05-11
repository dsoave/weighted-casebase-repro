source("R/utils.R")
source("R/sensitivity_multivariable_config.R")
source("R/sensitivity_multivariable_validation.R")
source("R/sensitivity_multivariable_summary.R")

args <- commandArgs(trailingOnly = TRUE)
scenario_id <- if (length(args) > 0L) args[[1]] else "multivar_n10000"

replicate_objects <- load_sensitivity_multivariable_replicates(scenario_id)
validate_sensitivity_multivariable_replicate_object(replicate_objects[[1]])

summary_obj <- summarize_sensitivity_multivariable_scenario(scenario_id)
validate_sensitivity_multivariable_summary_df(summary_obj$summary)

message("Sensitivity multivariable structure validation passed for scenario ", scenario_id, ".")
