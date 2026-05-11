source("R/utils.R")
source("R/sensitivity_censor_config.R")
source("R/sensitivity_censor_validation.R")
source("R/sensitivity_censor_core.R")

check_required_packages(c("survival", "casebaseweights"))

args <- commandArgs(trailingOnly = TRUE)
requested_scenarios <- if (length(args) > 0L) args else NULL

replicates <- if (nzchar(Sys.getenv("SENS_CENSOR_REPLICATES", ""))) {
  as.integer(Sys.getenv("SENS_CENSOR_REPLICATES"))
} else {
  as.integer(Sys.getenv("PRIMARY_SIM_REPLICATES", "1000"))
}
n_cores <- as.integer(Sys.getenv("SENS_CENSOR_CORES", "1"))

scenarios <- load_sensitivity_censor_scenarios()
if (!is.null(requested_scenarios)) {
  scenarios <- scenarios[scenarios$scenario_id %in% requested_scenarios, , drop = FALSE]
}

if (nrow(scenarios) == 0L) {
  stop("No sensitivity censoring scenarios selected.", call. = FALSE)
}

for (i in seq_len(nrow(scenarios))) {
  scenario_row <- scenarios[i, , drop = FALSE]
  message(
    "Running sensitivity censoring scenario ",
    scenario_row$scenario_id[[1]],
    " with ",
    replicates,
    " replicates."
  )
  run_sensitivity_censor_scenario(
    scenario_row = scenario_row,
    replicates = replicates,
    n_cores = n_cores
  )
}

message("Sensitivity censoring run complete.")
