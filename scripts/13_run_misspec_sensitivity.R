source("R/utils.R")
source("R/sensitivity_misspec_config.R")
source("R/sensitivity_misspec_validation.R")
source("R/sensitivity_misspec_core.R")

check_required_packages(c("survival", "casebaseweights", "splines"))

args <- commandArgs(trailingOnly = TRUE)
requested_scenarios <- if (length(args) > 0L) args else NULL

replicates <- if (nzchar(Sys.getenv("SENS_MISSPEC_REPLICATES", ""))) {
  as.integer(Sys.getenv("SENS_MISSPEC_REPLICATES"))
} else {
  as.integer(Sys.getenv("PRIMARY_SIM_REPLICATES", "1000"))
}
n_cores <- as.integer(Sys.getenv("SENS_MISSPEC_CORES", "1"))

scenarios <- load_sensitivity_misspec_scenarios()
if (!is.null(requested_scenarios)) {
  scenarios <- scenarios[scenarios$scenario_id %in% requested_scenarios, , drop = FALSE]
}

if (nrow(scenarios) == 0L) {
  stop("No sensitivity misspecification scenarios selected.", call. = FALSE)
}

for (i in seq_len(nrow(scenarios))) {
  scenario_row <- scenarios[i, , drop = FALSE]
  message(
    "Running sensitivity misspecification scenario ",
    scenario_row$scenario_id[[1]],
    " with ",
    replicates,
    " replicates."
  )
  run_sensitivity_misspec_scenario(
    scenario_row = scenario_row,
    replicates = replicates,
    n_cores = n_cores
  )
}

message("Sensitivity misspecification run complete.")
