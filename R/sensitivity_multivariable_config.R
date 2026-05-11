load_sensitivity_multivariable_scenarios <- function() {
  utils::read.csv(
    project_path("config", "sensitivity_multivariable_scenarios.csv"),
    stringsAsFactors = FALSE
  )
}

get_sensitivity_multivariable_scenario <- function(scenario_id) {
  scenarios <- load_sensitivity_multivariable_scenarios()
  idx <- match(scenario_id, scenarios$scenario_id)
  if (is.na(idx)) {
    stop("Unknown sensitivity multivariable scenario_id: ", scenario_id, call. = FALSE)
  }
  scenarios[idx, , drop = FALSE]
}
