source("R/utils.R")

setwd(project_root())

scripts_to_run <- c(
  "scripts/00_setup.R",
  "scripts/10_setup_sensitivity_sims.R",
  "scripts/01_run_primary_sims.R",
  "scripts/02_summarize_primary_sims.R",
  "scripts/04_write_primary_manifest.R",
  "scripts/05_build_primary_manuscript_tables.R",
  "scripts/11_run_multivar_sensitivity.R",
  "scripts/12_summarize_multivar_sensitivity.R",
  "scripts/13_run_misspec_sensitivity.R",
  "scripts/14_summarize_misspec_sensitivity.R",
  "scripts/15_run_censor_sensitivity.R",
  "scripts/16_summarize_censor_sensitivity.R",
  "scripts/21_run_estweights_sensitivity.R",
  "scripts/22_summarize_estweights_sensitivity.R"
)

for (script_path in scripts_to_run) {
  message("Running ", script_path)
  source(script_path, chdir = FALSE)
}

message("All main simulation and summary scripts completed.")
