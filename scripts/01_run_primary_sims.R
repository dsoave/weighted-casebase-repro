source("R/utils.R")
source("R/primary_config.R")
source("R/primary_validation.R")
source("R/primary_simulation_core.R")

check_required_packages(c("survival", "casebase", "casebaseweights"))

args <- commandArgs(trailingOnly = TRUE)
requested_scenarios <- if (length(args) > 0L) args else NULL

replicates <- as.integer(Sys.getenv("PRIMARY_SIM_REPLICATES", "1000"))
n_cores <- as.integer(Sys.getenv("PRIMARY_SIM_CORES", "1"))

scenarios <- load_primary_scenarios()
if (!is.null(requested_scenarios)) {
  scenarios <- scenarios[scenarios$scenario_id %in% requested_scenarios, , drop = FALSE]
}

if (nrow(scenarios) == 0L) {
  stop("No scenarios selected.", call. = FALSE)
}

for (i in seq_len(nrow(scenarios))) {
  scenario_row <- scenarios[i, , drop = FALSE]
  scenario_id <- scenario_row$scenario_id[[1]]
  message("Running scenario ", scenario_id, " with ", replicates, " replicates.")
  run_primary_scenario(scenario_row, replicates = replicates, n_cores = n_cores)
}

message("Primary simulation run complete.")
