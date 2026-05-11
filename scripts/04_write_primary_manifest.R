source("R/utils.R")
source("R/primary_config.R")

scenarios <- load_primary_scenarios()

manifest <- data.frame(
  scenario_id = scenarios$scenario_id,
  table_id = scenarios$table_id,
  distribution = scenarios$distribution,
  n = scenarios$n,
  beta = scenarios$beta,
  event_scale = scenarios$event_scale,
  event_shape = scenarios$event_shape,
  cases_n = scenarios$cases_n,
  controls_n = scenarios$controls_n,
  output_dir = file.path("results", "primary_sims", "runs", scenarios$scenario_id),
  summary_rds = file.path("results", "primary_sims", "aggregates", paste0(scenarios$scenario_id, "_summary.rds")),
  table_csv = file.path("results", "primary_sims", "tables", paste0(scenarios$scenario_id, "_table.csv")),
  stringsAsFactors = FALSE
)

utils::write.csv(
  manifest,
  project_path("paper", "primary_scenario_manifest.csv"),
  row.names = FALSE
)

print(manifest, row.names = FALSE)
message("Primary scenario manifest written.")

