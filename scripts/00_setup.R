source("R/utils.R")

check_required_packages(c("survival", "casebase", "casebaseweights"))

ensure_dir(project_path("results"))
ensure_dir(project_path("results", "primary_sims"))
ensure_dir(project_path("results", "primary_sims", "runs"))
ensure_dir(project_path("results", "primary_sims", "aggregates"))
ensure_dir(project_path("results", "primary_sims", "tables"))

message("Setup complete.")
message("Project root: ", project_root())

