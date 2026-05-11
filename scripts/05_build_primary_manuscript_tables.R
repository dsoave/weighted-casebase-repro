source("R/utils.R")
source("R/primary_config.R")
source("R/primary_validation.R")
source("R/primary_summary.R")
source("R/primary_tables.R")

args <- commandArgs(trailingOnly = TRUE)
requested_scenarios <- if (length(args) > 0L) args else NULL

scenarios <- load_primary_scenarios()
if (!is.null(requested_scenarios)) {
  scenarios <- scenarios[scenarios$scenario_id %in% requested_scenarios, , drop = FALSE]
}

if (nrow(scenarios) == 0L) {
  stop("No scenarios selected for manuscript-style table output.", call. = FALSE)
}

manifest <- vector("list", nrow(scenarios))

for (i in seq_len(nrow(scenarios))) {
  scenario_id <- scenarios$scenario_id[[i]]
  summary_obj <- summarize_primary_scenario(scenario_id)
  manuscript_table <- write_primary_manuscript_table(scenario_id, summary_obj)

  manifest[[i]] <- data.frame(
    scenario_id = scenario_id,
    table_id = scenarios$table_id[[i]],
    replicate_count = summary_obj$replicate_count,
    manuscript_table_csv = file.path(
      "results",
      "primary_sims",
      "tables",
      paste0(scenario_id, "_manuscript_ready.csv")
    ),
    row_count = nrow(manuscript_table),
    stringsAsFactors = FALSE
  )
}

manifest_df <- do.call(rbind, manifest)
utils::write.csv(
  manifest_df,
  project_path("results", "primary_sims", "tables", "manuscript_table_manifest.csv"),
  row.names = FALSE
)

message("Primary manuscript-style tables written.")
