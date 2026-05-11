source("R/utils.R")
source("R/primary_config.R")
source("R/primary_validation.R")
source("R/primary_summary.R")

args <- commandArgs(trailingOnly = TRUE)
scenario_id <- if (length(args) > 0L) args[[1]] else "bin5k"

replicate_objects <- load_primary_replicates(scenario_id)
validate_primary_replicate_object(replicate_objects[[1]])

summary_obj <- summarize_primary_scenario(scenario_id)
validate_primary_summary_df(summary_obj$summary)

message("Primary structure validation passed for scenario ", scenario_id, ".")
