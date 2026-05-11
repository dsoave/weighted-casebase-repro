source("R/utils.R")
source("R/sensitivity_misspec_config.R")
source("R/sensitivity_misspec_validation.R")
source("R/sensitivity_misspec_summary.R")
source("R/sensitivity_misspec_tables.R")

args <- commandArgs(trailingOnly = TRUE)
requested_scenarios <- if (length(args) > 0L) args else NULL

scenarios <- load_sensitivity_misspec_scenarios()
if (!is.null(requested_scenarios)) {
  scenarios <- scenarios[scenarios$scenario_id %in% requested_scenarios, , drop = FALSE]
}

if (nrow(scenarios) == 0L) {
  stop("No sensitivity misspecification scenarios selected for summarization.", call. = FALSE)
}

manifest <- vector("list", nrow(scenarios))

for (i in seq_len(nrow(scenarios))) {
  scenario_id <- scenarios$scenario_id[[i]]
  summary_obj <- summarize_sensitivity_misspec_scenario(scenario_id)
  write_sensitivity_misspec_summary_outputs(scenario_id, summary_obj)
  write_sensitivity_misspec_table_outputs(scenario_id, summary_obj)

  manifest[[i]] <- data.frame(
    scenario_id = scenario_id,
    N = scenarios$N[[i]],
    replicate_count = summary_obj$replicate_count,
    beta_summary_csv = file.path(
      "results", "sensitivity_sims", "misspecification", "tables",
      paste0(scenario_id, "_beta_summary_table.csv")
    ),
    risk_summary_csv = file.path(
      "results", "sensitivity_sims", "misspecification", "tables",
      paste0(scenario_id, "_risk_summary_table.csv")
    ),
    stringsAsFactors = FALSE
  )
}

utils::write.csv(
  do.call(rbind, manifest),
  project_path("results", "sensitivity_sims", "misspecification", "aggregates", "summary_manifest.csv"),
  row.names = FALSE
)

message("Sensitivity misspecification summaries written.")
