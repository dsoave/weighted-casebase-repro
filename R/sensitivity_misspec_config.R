load_sensitivity_misspec_scenarios <- function() {
  utils::read.csv(
    project_path("config", "sensitivity_misspec_scenarios.csv"),
    stringsAsFactors = FALSE
  )
}

get_sensitivity_misspec_scenario <- function(scenario_id) {
  scenarios <- load_sensitivity_misspec_scenarios()
  out <- scenarios[scenarios$scenario_id == scenario_id, , drop = FALSE]

  if (nrow(out) != 1L) {
    stop("Expected exactly one sensitivity misspecification scenario for id: ", scenario_id, call. = FALSE)
  }

  out
}
