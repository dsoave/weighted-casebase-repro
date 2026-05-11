build_sensitivity_multivariable_latex_table <- function(summary_df, scenario_id) {
  scenario_row <- get_sensitivity_multivariable_scenario(scenario_id)
  n_value <- as.integer(scenario_row$N[[1]])

  formatted <- summary_df
  formatted$true_value <- sprintf("%.2f", formatted$true_value)
  formatted$mean_coef <- ifelse(is.na(formatted$mean_coef), "NA", sprintf("%.3f", formatted$mean_coef))
  formatted$bias <- ifelse(is.na(formatted$bias), "NA", sprintf("%.3f", formatted$bias))
  formatted$mean_se <- ifelse(is.na(formatted$mean_se), "NA", sprintf("%.3f", formatted$mean_se))
  formatted$emp_se <- ifelse(is.na(formatted$emp_se), "NA", sprintf("%.3f", formatted$emp_se))
  formatted$coverage <- ifelse(is.na(formatted$coverage), "NA", sprintf("%.3f", formatted$coverage))
  formatted$fail_rate <- sprintf("%.3f", formatted$fail_rate)

  formatted$method_label <- c(
    weighted_casebase = "Weighted casebase",
    weighted_cox = "Weighted Cox"
  )[formatted$method]

  lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    paste0(
      "\\caption{Scenario 1 multivariable sensitivity results, $N = ", format(n_value, big.mark = ","), 
      "$. Rows are reported separately by method and parameter. Coef: mean coefficient estimate. ",
      "EmpSE: empirical standard error. Mean SE: root mean squared estimated standard error. ",
      "Fail rate: estimator-specific failure proportion.}"
    ),
    paste0("\\label{tab:", scenario_id, "_sens}"),
    "\\begin{tabular}{l|l|c|c|c|c|c|c|c|c}",
    "\\toprule",
    "Method & Parameter & True & Mean coef & Bias & Mean SE & EmpSE & Coverage & $n_{\\text{succ}}$ & Fail rate\\\\",
    "\\midrule"
  )

  row_lines <- apply(formatted, 1, function(row) {
    paste0(
      row[["method_label"]], " & ",
      row[["parameter"]], " & ",
      row[["true_value"]], " & ",
      row[["mean_coef"]], " & ",
      row[["bias"]], " & ",
      row[["mean_se"]], " & ",
      row[["emp_se"]], " & ",
      row[["coverage"]], " & ",
      row[["n_success"]], " & ",
      row[["fail_rate"]], " \\\\"
    )
  })

  c(lines, row_lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
}

write_sensitivity_multivariable_table_outputs <- function(scenario_id, summary_obj) {
  ensure_dir(project_path("results", "sensitivity_sims", "multivariable", "tables"))
  latex_lines <- build_sensitivity_multivariable_latex_table(summary_obj$summary, scenario_id)

  writeLines(
    latex_lines,
    project_path(
      "results", "sensitivity_sims", "multivariable", "tables",
      paste0(scenario_id, "_summary_table.tex")
    )
  )
}
