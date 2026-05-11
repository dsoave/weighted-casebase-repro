source("R/utils.R")
source("R/primary_config.R")
source("R/primary_validation.R")
source("R/primary_summary.R")

args <- commandArgs(trailingOnly = TRUE)
requested_scenarios <- if (length(args) > 0L) args else NULL

scenarios <- load_primary_scenarios()
if (!is.null(requested_scenarios)) {
  scenarios <- scenarios[scenarios$scenario_id %in% requested_scenarios, , drop = FALSE]
}

if (nrow(scenarios) == 0L) {
  stop("No scenarios selected for summarization.", call. = FALSE)
}

manifest <- vector("list", nrow(scenarios))

for (i in seq_len(nrow(scenarios))) {
  scenario_id <- scenarios$scenario_id[[i]]
  summary_obj <- summarize_primary_scenario(scenario_id)
  write_primary_summary_outputs(scenario_id, summary_obj)

  manifest[[i]] <- data.frame(
    scenario_id = scenario_id,
    table_id = scenarios$table_id[[i]],
    replicate_count = summary_obj$replicate_count,
    output_csv = file.path("results", "primary_sims", "tables", paste0(scenario_id, "_table.csv")),
    stringsAsFactors = FALSE
  )
}

manifest_df <- do.call(rbind, manifest)
utils::write.csv(
  manifest_df,
  project_path("results", "primary_sims", "aggregates", "summary_manifest.csv"),
  row.names = FALSE
)

message("Primary simulation summaries written.")
