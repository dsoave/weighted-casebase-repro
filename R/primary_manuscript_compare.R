parse_manuscript_primary_table <- function(table_id, manuscript_path) {
  lines <- readLines(manuscript_path, warn = FALSE)
  label_idx <- grep(paste0("\\\\label\\{", table_id, "\\}"), lines)

  if (length(label_idx) != 1L) {
    stop("Could not find unique manuscript table label: ", table_id, call. = FALSE)
  }

  table_start <- min(which(seq_along(lines) > label_idx & grepl("^\\\\begin\\{tabular\\}", lines)))
  table_end <- min(which(seq_along(lines) > table_start & grepl("^\\\\end\\{tabular\\}", lines)))

  if (!is.finite(table_start) || !is.finite(table_end)) {
    stop("Could not locate tabular block for: ", table_id, call. = FALSE)
  }

  table_lines <- lines[table_start:table_end]
  row_lines <- table_lines[
    grepl("&", table_lines) &
      grepl("\\\\\\\\", table_lines) &
      !grepl("\\\\(toprule|midrule|bottomrule|hline)", table_lines) &
      !grepl("^\\s*&", table_lines)
  ]

  parsed_rows <- lapply(row_lines, function(line) {
    cleaned <- trimws(gsub("\\\\\\\\", "", line))
    fields <- trimws(strsplit(cleaned, "&", fixed = TRUE)[[1]])

    if (length(fields) < 6L) {
      stop("Could not parse manuscript row into six fields: ", line, call. = FALSE)
    }

    coverage_match <- regexec("^([0-9.]+) \\(([0-9.]+)\\)$", fields[[6]])
    coverage_parts <- regmatches(fields[[6]], coverage_match)[[1]]
    if (length(coverage_parts) != 3L) {
      stop("Could not parse coverage field in manuscript line: ", line, call. = FALSE)
    }

    data.frame(
      row_label = fields[[1]],
      mean_coefficient = as.numeric(fields[[2]]),
      bias = as.numeric(fields[[3]]),
      mean_model_se = as.numeric(fields[[4]]),
      empirical_se = as.numeric(fields[[5]]),
      coverage = as.numeric(coverage_parts[[2]]),
      coverage_se = as.numeric(coverage_parts[[3]]),
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, parsed_rows)
  rownames(out) <- NULL
  out
}

compare_primary_table_to_manuscript <- function(scenario_id, manuscript_path) {
  scenario_row <- get_primary_scenario(scenario_id)
  table_id <- scenario_row$table_id[[1]]

  summary_obj <- summarize_primary_scenario(scenario_id)
  new_table <- build_primary_manuscript_table(summary_obj)
  manuscript_table <- parse_manuscript_primary_table(table_id, manuscript_path)

  if (!identical(new_table$row_label, manuscript_table$row_label)) {
    stop("Row labels do not match manuscript for scenario: ", scenario_id, call. = FALSE)
  }

  metric_names <- c(
    "mean_coefficient",
    "bias",
    "mean_model_se",
    "empirical_se",
    "coverage"
  )

  discrepancy_rows <- lapply(seq_len(nrow(new_table)), function(i) {
    new_row <- new_table[i, , drop = FALSE]
    manuscript_row <- manuscript_table[i, , drop = FALSE]

    diffs <- lapply(metric_names, function(metric_name) {
      abs(new_row[[metric_name]] - manuscript_row[[metric_name]])
    })
    names(diffs) <- paste0("abs_diff_", metric_names)

    data.frame(
      scenario_id = scenario_id,
      table_id = table_id,
      replicate_count = summary_obj$replicate_count,
      row_label = new_row$row_label,
      new_mean_coefficient = new_row$mean_coefficient,
      manuscript_mean_coefficient = manuscript_row$mean_coefficient,
      abs_diff_mean_coefficient = diffs$abs_diff_mean_coefficient,
      new_bias = new_row$bias,
      manuscript_bias = manuscript_row$bias,
      abs_diff_bias = diffs$abs_diff_bias,
      new_mean_model_se = new_row$mean_model_se,
      manuscript_mean_model_se = manuscript_row$mean_model_se,
      abs_diff_mean_model_se = diffs$abs_diff_mean_model_se,
      new_empirical_se = new_row$empirical_se,
      manuscript_empirical_se = manuscript_row$empirical_se,
      abs_diff_empirical_se = diffs$abs_diff_empirical_se,
      new_coverage = new_row$coverage,
      manuscript_coverage = manuscript_row$coverage,
      abs_diff_coverage = diffs$abs_diff_coverage,
      stringsAsFactors = FALSE
    )
  })

  discrepancy_df <- do.call(rbind, discrepancy_rows)
  discrepancy_df$material_flag <- with(
    discrepancy_df,
    abs_diff_mean_coefficient >= 0.02 |
      abs_diff_bias >= 0.02 |
      abs_diff_mean_model_se >= 0.01 |
      abs_diff_empirical_se >= 0.01 |
      abs_diff_coverage >= 0.03
  )

  discrepancy_df
}
