source("R/utils.R")
source("R/sensitivity_estweights_config.R")
source("R/sensitivity_estweights_validation.R")
source("R/sensitivity_estweights_core.R")

check_required_packages(c("survival", "casebaseweights"))

args <- commandArgs(trailingOnly = TRUE)
requested_scenarios <- if (length(args) > 0L) args else NULL

replicates <- as.integer(Sys.getenv("SENS_ESTWEIGHTS_REPLICATES", "10"))

scenarios <- load_sensitivity_estweights_scenarios()
if (!is.null(requested_scenarios)) {
  scenarios <- scenarios[scenarios$scenario_id %in% requested_scenarios, , drop = FALSE]
}

if (nrow(scenarios) == 0L) {
  stop("No sensitivity estimated-weights scenarios selected.", call. = FALSE)
}

for (i in seq_len(nrow(scenarios))) {
  scenario_row <- scenarios[i, , drop = FALSE]
  message(
    "Running sensitivity estimated-weights scenario ",
    scenario_row$scenario_id[[1]],
    " with ",
    replicates,
    " replicates."
  )
  run_sensitivity_estweights_scenario(scenario_row, replicates)
}

message("Sensitivity estimated-weights run complete.")
