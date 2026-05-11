source("R/utils.R")
source("R/primary_config.R")

table_labels <- c(
  "tab:bin5k", "tab:bin10k", "tab:bin50k", "tab:bin100k",
  "tab:norm5k", "tab:norm10k", "tab:norm50k", "tab:norm100k",
  "tab:lnorm5k", "tab:lnorm10k", "tab:lnorm50k", "tab:lnorm100k"
)

extract_table_block <- function(lines, table_id) {
  label_idx <- grep(paste0("\\\\label\\{", table_id, "\\}"), lines)
  if (length(label_idx) != 1L) {
    stop("Could not find unique table label: ", table_id, call. = FALSE)
  }

  start_idx <- max(which(seq_along(lines) < label_idx & grepl("^\\\\begin\\{table\\}", lines)))
  end_idx <- min(which(seq_along(lines) > label_idx & grepl("^\\\\end\\{table\\}", lines)))

  if (!is.finite(start_idx) || !is.finite(end_idx)) {
    stop("Could not locate table environment for: ", table_id, call. = FALSE)
  }

  lines[start_idx:end_idx]
}

format_weighted_cox_line <- function(row) {
  paste0(
    "Cox weighted & ",
    sprintf("%.2f", row$mean_coefficient),
    " & ",
    sprintf("% .2f", row$bias),
    " & ",
    sprintf("%.3f", row$mean_model_se),
    " & ",
    sprintf("%.3f", row$empirical_se),
    " & ",
    sprintf("%.2f", row$coverage),
    " (",
    sprintf("%.3f", row$coverage_se),
    ") \\\\ "
  )
}

ensure_dir(project_path("results", "primary_sims", "latex_tables"))

manuscript_lines <- readLines(project_path("..", "paper_drafts", "current_draft.tex"), warn = FALSE)
weighted_rows <- utils::read.csv(
  project_path("results", "primary_sims", "tables", "lognormal_weighted_cox_rows.csv"),
  stringsAsFactors = FALSE
)

manifest <- vector("list", length(table_labels))
all_blocks <- vector("list", length(table_labels))

for (i in seq_along(table_labels)) {
  table_id <- table_labels[[i]]
  block <- extract_table_block(manuscript_lines, table_id)

  if (grepl("^tab:lnorm", table_id)) {
    replacement_row <- weighted_rows[weighted_rows$table_id == table_id, , drop = FALSE]
    if (nrow(replacement_row) != 1L) {
      stop("Expected one weighted Cox replacement row for ", table_id, call. = FALSE)
    }

    cox_weighted_idx <- grep("^Cox weighted &", block)
    if (length(cox_weighted_idx) != 1L) {
      stop("Expected one Cox weighted row in table block for ", table_id, call. = FALSE)
    }

    block[[cox_weighted_idx]] <- format_weighted_cox_line(replacement_row[1, , drop = FALSE])
  }

  scenario_id <- sub("^tab:", "", table_id)
  output_path <- project_path("results", "primary_sims", "latex_tables", paste0(scenario_id, ".tex"))
  writeLines(block, output_path)

  manifest[[i]] <- data.frame(
    scenario_id = scenario_id,
    table_id = table_id,
    latex_table_path = file.path("results", "primary_sims", "latex_tables", paste0(scenario_id, ".tex")),
    stringsAsFactors = FALSE
  )
  all_blocks[[i]] <- c(block, "")
}

writeLines(
  unlist(all_blocks),
  project_path("results", "primary_sims", "latex_tables", "primary_tables_all.tex")
)

utils::write.csv(
  do.call(rbind, manifest),
  project_path("results", "primary_sims", "latex_tables", "latex_table_manifest.csv"),
  row.names = FALSE
)

message("Original-format manuscript-ready primary LaTeX tables exported.")
