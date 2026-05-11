load_primary_scenarios <- function() {
  scenarios <- utils::read.csv(
    project_path("config", "primary_scenarios.csv"),
    stringsAsFactors = FALSE
  )

  scenarios$ratios <- replicate(nrow(scenarios), c(100, 200, 500), simplify = FALSE)
  scenarios$x_seed <- 251L
  scenarios
}

get_primary_scenario <- function(scenario_id) {
  scenarios <- load_primary_scenarios()
  idx <- match(scenario_id, scenarios$scenario_id)
  if (is.na(idx)) {
    stop("Unknown scenario_id: ", scenario_id, call. = FALSE)
  }
  scenarios[idx, , drop = FALSE]
}
