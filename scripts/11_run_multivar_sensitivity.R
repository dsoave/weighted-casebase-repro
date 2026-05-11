source("R/utils.R")
source("R/sensitivity_multivariable_config.R")
source("R/sensitivity_multivariable_validation.R")
source("R/sensitivity_multivariable_core.R")

check_required_packages(c("survival", "casebase", "casebaseweights"))

args <- commandArgs(trailingOnly = TRUE)
requested_scenarios <- if (length(args) > 0L) args else NULL

replicates <- as.integer(Sys.getenv("SENS_MULTIVAR_REPLICATES", "10"))
n_cores <- as.integer(Sys.getenv("SENS_MULTIVAR_CORES", "1"))

scenarios <- load_sensitivity_multivariable_scenarios()
if (!is.null(requested_scenarios)) {
  scenarios <- scenarios[scenarios$scenario_id %in% requested_scenarios, , drop = FALSE]
}

if (nrow(scenarios) == 0L) {
  stop("No sensitivity multivariable scenarios selected.", call. = FALSE)
}

for (i in seq_len(nrow(scenarios))) {
  scenario_row <- scenarios[i, , drop = FALSE]
  message(
    "Running sensitivity multivariable scenario ",
    scenario_row$scenario_id[[1]],
    " with ",
    replicates,
    " replicates."
  )
  run_sensitivity_multivariable_scenario(
    scenario_row = scenario_row,
    replicates = replicates,
    n_cores = n_cores
  )
}

message("Sensitivity multivariable run complete.")
